// Provides pileup-based consensus building with homopolymer-aware deletion handling.

use std::collections::HashMap;
use std::io::Write;

use crate::align::{build_score_matrix, encode_seq, ksw_global};

// ---- constants ----

pub static ALLELES: [u8; 6] = [b'A', b'C', b'G', b'T', b'N', b'-'];

// ---- data structures ----

/// A single position in a reference pileup.
pub struct Locus {
    /// Reference allele at this position (ASCII uppercase).
    pub ref_al: u8,
    /// Allele counts: [A, C, G, T, N, Del].
    pub alt_counts: [u32; 6],
    /// Insertion strings observed immediately after this position, with counts.
    pub ins: HashMap<Vec<u8>, u32>,
    /// Cached deletion fraction (not always kept up to date; recomputed on demand).
    pub del_frac: f32,
    /// Homopolymer length context (reserved for future use).
    pub hp_length: u16,
}

impl Locus {
    fn new(ref_al: u8) -> Self {
        Locus {
            ref_al,
            alt_counts: [0; 6],
            ins: HashMap::new(),
            del_frac: 0.0,
            hp_length: 0,
        }
    }
}

/// A reference sequence with per-position pileup data.
pub struct Ref {
    /// Per-position loci.
    pub loci: Vec<Locus>,
    /// Reference sequence (ASCII uppercase).
    pub seq: Vec<u8>,
    /// Built consensus (populated by `build_consensus`).
    pub consensus: Vec<u8>,
    /// Number of reads piled up against this reference.
    pub n_reads: u32,
}

/// A collection of references.
pub struct RefSet {
    pub refs: Vec<Ref>,
}

// ---- helper functions ----

/// Population standard deviation.
///
/// When `exclude_zeros` is true, zero-valued entries are skipped in the
/// summation but the divisor is still the full length `n`
pub fn stdev(vec: &[f64], mean: f64, exclude_zeros: bool) -> f64 {
    let n = vec.len();
    if n == 0 {
        return 0.0;
    }
    let mut tot: f64 = 0.0;
    for &v in vec {
        if v == 0.0 && exclude_zeros {
            continue;
        }
        tot += (v - mean) * (v - mean);
    }
    (tot / n as f64).sqrt()
}

/// Deletion fraction at locus `i`.
pub fn del_frac(r: &Ref, i: usize) -> f32 {
    let counts = &r.loci[i].alt_counts;
    let total: u32 = counts.iter().sum();
    if total == 0 {
        return 0.0;
    }
    counts[5] as f32 / total as f32
}

/// Reverse-complement an ASCII nucleotide sequence.
pub fn rc(s: &[u8]) -> Vec<u8> {
    let mut r = Vec::with_capacity(s.len());
    for &b in s.iter().rev() {
        r.push(match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            _ => b'N',
        });
    }
    r
}

// ---- core functions ----

/// Initialize a `Ref` from a template sequence. The template is uppercased.
pub fn init_ref(template: &[u8]) -> Ref {
    let mut seq: Vec<u8> = template.to_vec();
    // uppercase
    for b in seq.iter_mut() {
        if *b >= b'a' && *b <= b'z' {
            *b -= 32;
        }
    }
    let loci: Vec<Locus> = seq.iter().map(|&b| Locus::new(b)).collect();
    Ref {
        loci,
        seq,
        consensus: Vec::new(),
        n_reads: 0,
    }
}

/// Initialize a `RefSet`.
pub fn init_refs() -> RefSet {
    RefSet { refs: Vec::new() }
}

/// Align `qseq` onto `r`, accumulating allele counts when `do_pileup`.
/// Returns the edit distance.
pub fn pileup_to_ref(
    r: &mut Ref,
    qseq: &[u8],
    sc_mch: i32,
    sc_mis: i32,
    gapo: i32,
    gape: i32,
    do_pileup: bool,
) -> i32 {
    let b = if sc_mis < 0 { sc_mis } else { -sc_mis };
    let mat = build_score_matrix(sc_mch as i8, b as i8);

    let ts = encode_seq(&r.seq);
    let qs = encode_seq(qseq);

    let w: i32 = 1000; // alignment band width

    let (_score, cigar) = ksw_global(&qs, &ts, 5, &mat, gapo, gape, w);

    let al_en = r.seq.len(); // exclusive end (global alignment spans full reference)
    let mut t: usize = 0; // position in reference
    let mut q: usize = 0; // position in query
    let mut diff: i32 = 0;

    if do_pileup {
        r.n_reads += 1;
    }

    for &cig in &cigar {
        let op = (cig & 0xf) as u32;
        let len = (cig >> 4) as usize;

        if do_pileup {
            if op == 1 {
                // insertion
                if t < al_en {
                    let ins_seq: Vec<u8> = qseq[q..q + len].to_vec();
                    let entry = r.loci[t].ins.entry(ins_seq).or_insert(0);
                    *entry += 1;
                }
                q += len;
                diff += len as i32;
            } else if op == 0 {
                // match/mismatch
                for _k in 0..len {
                    let a: usize = match qseq[q] {
                        b'A' | b'a' => 0,
                        b'C' | b'c' => 1,
                        b'G' | b'g' => 2,
                        b'T' | b't' => 3,
                        _ => 4,
                    };
                    r.loci[t].alt_counts[a] += 1;
                    // Direct byte compare, matching C behavior exactly:
                    // ref_al is uppercase (set at init_ref time); qseq is raw.
                    // A lowercase query base matching the ref will count as a diff.
                    if qseq[q] != r.loci[t].ref_al {
                        diff += 1;
                    }
                    q += 1;
                    t += 1;
                }
            } else {
                // op == 2: deletion
                for _k in 0..len {
                    r.loci[t].alt_counts[5] += 1;
                    t += 1;
                }
                diff += len as i32;
            }
        } else {
            // not piling up — just compute diff
            if op == 1 {
                q += len;
                diff += len as i32;
            } else if op == 0 {
                for _k in 0..len {
                    if qseq[q] != r.loci[t].ref_al {
                        diff += 1;
                    }
                    q += 1;
                    t += 1;
                }
            } else {
                t += len;
                diff += len as i32;
            }
        }
    }

    diff
}

/// Print reference pileup counts to stderr (diagnostic).
pub fn print_ref(name: &str, r: &Ref) {
    let stderr = std::io::stderr();
    let mut err = stderr.lock();
    let _ = writeln!(err, "\n\n-------------- {} ---------------", name);
    for (i, loc) in r.loci.iter().enumerate() {
        let _ = writeln!(
            err,
            "{} | {} {} {} {} {} {}",
            i,
            loc.alt_counts[0],
            loc.alt_counts[1],
            loc.alt_counts[2],
            loc.alt_counts[3],
            loc.alt_counts[4],
            loc.alt_counts[5],
        );
    }
}

/// Build a consensus sequence from the pileup in `r`.
///
/// # Arguments
/// * `r` - Mutable reference to a `Ref` whose loci have been populated via `pileup_to_ref`.
/// * `min_depth` - Minimum depth required; positions below this are masked with 'N'.
/// * `del_threshold` - Adjusted deletion-fraction threshold for accepting deletions.
/// * `conservative` - If true, mask positions where the dominant allele count is not
///   more than twice the second-highest allele count.
///
/// Returns the consensus as a `Vec<u8>`.
pub fn build_consensus(
    r: &mut Ref,
    min_depth: u32,
    del_threshold: f32,
    conservative: bool,
) -> Vec<u8> {
    let stderr = std::io::stderr();
    let mut err = stderr.lock();

    let ref_len = r.loci.len();
    let mut consensus: Vec<u8> = Vec::with_capacity(ref_len + ref_len / 10);

    // ---- Phase 1: Homopolymer analysis ----
    // Track runs of the same allele in both reference and consensus to compute
    // per-homopolymer-position deletion fraction statistics.
    let mut homopolymer_del_fracs: Vec<Vec<f64>> = (0..20).map(|_| Vec::new()).collect();

    let mut cur_al: u8 = b'N';
    let mut r_cur_al: u8 = b'M'; // impossible value to force initial mismatch
    let mut r_al_ct: usize = 0;
    let mut cur_al_ct: usize = 0;
    let mut hdf: [f64; 21] = [0.0; 21]; // ordered homopolymer deletion fractions, indexed 1..=20

    for i in 0..ref_len {
        let depth: u32 = r.loci[i].alt_counts.iter().sum();
        if depth < min_depth {
            continue;
        }

        // Process insertions for homopolymer tracking
        // Collect qualifying insertions first to avoid borrow issues.
        let qualifying_insertions: Vec<Vec<u8>> = r.loci[i]
            .ins
            .iter()
            .filter(|&(_k, &v)| v > depth / 2)
            .map(|(k, _v)| k.clone())
            .collect();

        for ins in &qualifying_insertions {
            for &b in ins.iter() {
                if b != cur_al {
                    // End of a run in the consensus allele
                    if cur_al == r_cur_al && cur_al_ct > 1 {
                        if r_al_ct < 10 && cur_al_ct < 10 {
                            // Record homopolymer deletion fractions
                            for k in (1..=r_al_ct).rev() {
                                if r_al_ct - k < 20 {
                                    homopolymer_del_fracs[r_al_ct - k].push(hdf[k]);
                                }
                                hdf[k] = 0.0;
                            }
                        } else {
                            let _ = writeln!(
                                err,
                                "    homopolymer at {}: r {} -> consensus {}",
                                i, r_al_ct, cur_al_ct
                            );
                        }
                    }
                    cur_al_ct = 0;
                    cur_al = b;
                }
                cur_al_ct += 1;
            }
        }

        // Dominant allele; 4 = N.
        let mut alt_max: usize = 4;
        for j in 0..6 {
            if r.loci[i].alt_counts[j] > r.loci[i].alt_counts[alt_max] {
                alt_max = j;
            }
        }

        if alt_max == 5 {
            // deletion is dominant
            if r.loci[i].ref_al != r_cur_al {
                if cur_al == r_cur_al && r_al_ct > 1 {
                    if r_al_ct < 10 && cur_al_ct < 10 {
                        for k in (1..=r_al_ct).rev() {
                            if r_al_ct - k < 20 {
                                homopolymer_del_fracs[r_al_ct - k].push(hdf[k]);
                            }
                            hdf[k] = 0.0;
                        }
                    } else {
                        let _ = writeln!(
                            err,
                            "    homopolymer at {}: r {} -> consensus {}",
                            i, r_al_ct, cur_al_ct
                        );
                    }
                }
                r_al_ct = 0;
                r_cur_al = r.loci[i].ref_al;
            }
            r_al_ct += 1;
        } else {
            // not a deletion
            if ALLELES[alt_max] != cur_al || r.loci[i].ref_al != r_cur_al {
                if cur_al == r_cur_al && cur_al_ct > 1 {
                    if r_al_ct < 10 && cur_al_ct < 10 {
                        for k in (1..=r_al_ct).rev() {
                            if r_al_ct - k < 20 {
                                homopolymer_del_fracs[r_al_ct - k].push(hdf[k]);
                            }
                            hdf[k] = 0.0;
                        }
                    } else {
                        let _ = writeln!(
                            err,
                            "    homopolymer at {}: r {} -> consensus {}",
                            i, r_al_ct, cur_al_ct
                        );
                    }
                }
                if ALLELES[alt_max] != cur_al {
                    cur_al_ct = 0;
                    cur_al = ALLELES[alt_max];
                }
                if r.loci[i].ref_al != r_cur_al {
                    r_al_ct = 0;
                    r_cur_al = r.loci[i].ref_al;
                }
            }
            cur_al_ct += 1;
            r_al_ct += 1;
        }

        if r_al_ct > 0 && r_al_ct <= 20 {
            hdf[r_al_ct] = del_frac(r, i) as f64;
        }
    }

    // Compute hp_adjustments: nonzero_mean + 2*nonzero_stdev for each hp position
    let mut hp_adjustments: [f64; 20] = [0.0; 20];
    for i in 0..20 {
        let fracs = &homopolymer_del_fracs[i];
        if fracs.is_empty() {
            continue;
        }
        let mut tot: f64 = 0.0;
        let mut nonzero: u32 = 0;
        for &v in fracs {
            tot += v;
            if v != 0.0 {
                nonzero += 1;
            }
        }
        if nonzero == 0 {
            continue;
        }
        let nonzero_avg = tot / nonzero as f64;
        let nonzero_stdev = stdev(fracs, nonzero_avg, true);
        hp_adjustments[i] = nonzero_avg + nonzero_stdev * 2.0;
    }

    // ---- Phase 2: Build consensus from allele/ins counts ----
    let mut masked: u32 = 0;
    let mut gap_start: i64 = -1;

    for i in 0..ref_len {
        let nondel_depth: u32 = r.loci[i].alt_counts[0]
            + r.loci[i].alt_counts[1]
            + r.loci[i].alt_counts[2]
            + r.loci[i].alt_counts[3]
            + r.loci[i].alt_counts[4];
        let depth: u32 = nondel_depth + r.loci[i].alt_counts[5];

        if depth < min_depth {
            consensus.push(b'N');
            if gap_start == -1 {
                gap_start = i as i64;
            }
            masked += 1;
            continue;
        } else if gap_start != -1 {
            let _ = writeln!(err, "    Gap: [{}, {})", gap_start, i);
            gap_start = -1;
        }

        // Process insertions: if any insertion has count > depth/2, insert it
        // Collect qualifying insertions to avoid borrow issues.
        let qualifying_insertions: Vec<(Vec<u8>, u32)> = r.loci[i]
            .ins
            .iter()
            .filter(|&(_k, &v)| v > depth / 2)
            .map(|(k, &v)| (k.clone(), v))
            .collect();

        for (ins_seq, _ct) in &qualifying_insertions {
            // Print context: up to 10 bases before, [+insertion], up to 10 bases after
            let start = if i < 10 { 0 } else { i - 10 };
            let _ = write!(err, "    {} (covg {}): ", i, depth);
            for j in start..i {
                let _ = write!(err, "{}", r.loci[j].ref_al as char);
            }
            let _ = write!(
                err,
                "[+{}]",
                std::str::from_utf8(ins_seq).unwrap_or("???")
            );
            let end = if i + 10 < ref_len { i + 10 } else { ref_len };
            for j in i..end {
                let _ = write!(err, "{}", r.loci[j].ref_al as char);
            }
            let _ = writeln!(err);
            consensus.extend_from_slice(ins_seq);
        }

        // Determine dominant allele, second highest (excluding deletions for non_del_max)
        let mut alt_max: usize = 4;
        let mut next_highest: usize = 4;
        let mut non_del_max: usize = 4;
        for j in 0..6 {
            if r.loci[i].alt_counts[j] > r.loci[i].alt_counts[alt_max] {
                alt_max = j;
                if j != 5 {
                    next_highest = non_del_max;
                    non_del_max = j;
                }
            } else if r.loci[i].alt_counts[j] > r.loci[i].alt_counts[next_highest] && j != 5 {
                next_highest = j;
            }
        }

        if alt_max == 5 {
            // Deletion is dominant allele
            // Count non-deleted homopolymers adjacent to and including the target site
            let mut hp: i32 = 0;

            // Determine the allele to track for the homopolymer
            let al: u8 = if i == 0 || i == ref_len - 1 {
                r.loci[i].ref_al
            } else if r.loci[i].ref_al == r.loci[i - 1].ref_al
                || r.loci[i].ref_al == r.loci[i + 1].ref_al
            {
                r.loci[i].ref_al
            } else {
                r.loci[i + 1].ref_al
            };

            let df = del_frac(r, i);
            let mut max_df: f32 = df;
            if r.loci[i].ref_al == al || max_df > 0.5 {
                hp += 1;
            }

            // Scan left
            if i > 0 {
                let mut s = i - 1;
                loop {
                    let sdf = del_frac(r, s);
                    if !(sdf > 0.5 || r.loci[s].ref_al == al) {
                        break;
                    }
                    if sdf < 0.5 {
                        hp += 1;
                    }
                    if sdf > max_df {
                        max_df = sdf;
                    }
                    if s == 0 {
                        break;
                    }
                    s -= 1;
                }
            }

            // Scan right
            for s in (i + 1)..ref_len {
                let sdf = del_frac(r, s);
                if !(sdf > 0.5 || r.loci[s].ref_al == al) {
                    break;
                }
                if sdf < 0.5 {
                    hp += 1;
                }
                if sdf > max_df {
                    max_df = sdf;
                }
            }

            // Adjust max_df based on homopolymer context
            if hp < 6 && hp >= 1 {
                max_df -= hp_adjustments[(hp - 1) as usize] as f32;
            }

            if max_df < del_threshold {
                // Ignore the deletion — use non_del_max allele instead
                consensus.push(ALLELES[non_del_max]);
                let _ = write!(
                    err,
                    "    {}: als ({}X): [IGNORED]  {}, {}, {}, {}, {}, {} (del %: {:.2}, max_df: {:.2}), homopolymers: {} -- ",
                    i,
                    depth,
                    r.loci[i].alt_counts[0],
                    r.loci[i].alt_counts[1],
                    r.loci[i].alt_counts[2],
                    r.loci[i].alt_counts[3],
                    r.loci[i].alt_counts[4],
                    r.loci[i].alt_counts[5],
                    r.loci[i].alt_counts[5] as f32 / depth as f32 * 100.0,
                    max_df,
                    hp,
                );
                let start = if i < 10 { 0 } else { i - 10 };
                for j in start..i {
                    let _ = write!(err, "{}", r.loci[j].ref_al as char);
                }
                let _ = write!(err, "[-{}]", r.loci[i].ref_al as char);
                let end = if i + 10 < ref_len { i + 10 } else { ref_len };
                for j in (i + 1)..end {
                    let _ = write!(err, "{}", r.loci[j].ref_al as char);
                }
                let _ = writeln!(err);
            } else {
                // True deletion — do not emit base
                let _ = write!(
                    err,
                    "    {}: als ({}X): {}, {}, {}, {}, {}, {} (del %: {:.2}, max_df: {:.2}), homopolymers: {} -- ",
                    i,
                    depth,
                    r.loci[i].alt_counts[0],
                    r.loci[i].alt_counts[1],
                    r.loci[i].alt_counts[2],
                    r.loci[i].alt_counts[3],
                    r.loci[i].alt_counts[4],
                    r.loci[i].alt_counts[5],
                    r.loci[i].alt_counts[5] as f32 / depth as f32 * 100.0,
                    max_df,
                    hp,
                );
                let start = if i < 10 { 0 } else { i - 10 };
                for j in start..i {
                    let _ = write!(err, "{}", r.loci[j].ref_al as char);
                }
                let _ = write!(err, "[-{}]", r.loci[i].ref_al as char);
                let end = if i + 10 < ref_len { i + 10 } else { ref_len };
                for j in (i + 1)..end {
                    let _ = write!(err, "{}", r.loci[j].ref_al as char);
                }
                let _ = writeln!(err);
            }
        } else {
            // Non-deletion allele is dominant
            if !conservative
                || r.loci[i].alt_counts[alt_max]
                    > r.loci[i].alt_counts[next_highest] * 2
            {
                consensus.push(ALLELES[alt_max]);
            } else {
                consensus.push(b'N');
                masked += 1;
                let _ = writeln!(
                    err,
                    "    {}\t{}\tindeterminate (N)",
                    i, r.loci[i].ref_al as char
                );
            }

            // Report substitutions
            if ALLELES[alt_max] != r.loci[i].ref_al {
                let _ = writeln!(
                    err,
                    "    {}: als ({}X): {}, {}, {}, {}, {}, {} (del %: {:.2})",
                    i,
                    depth,
                    r.loci[i].alt_counts[0],
                    r.loci[i].alt_counts[1],
                    r.loci[i].alt_counts[2],
                    r.loci[i].alt_counts[3],
                    r.loci[i].alt_counts[4],
                    r.loci[i].alt_counts[5],
                    r.loci[i].alt_counts[5] as f32 / depth as f32 * 100.0,
                );
                let _ = write!(
                    err,
                    "    {}\t{}\t{}",
                    i,
                    r.loci[i].ref_al as char,
                    ALLELES[alt_max] as char,
                );

                // Detect APOBEC3 deamination patterns
                // TC->TT or GA->AA (APOBEC3)
                if (i > 0
                    && r.loci[i].ref_al == b'C'
                    && r.loci[i - 1].ref_al == b'T'
                    && ALLELES[alt_max] == b'T')
                    || (i < ref_len
                        && r.loci[i].ref_al == b'G'
                        && i + 1 < ref_len
                        && r.loci[i + 1].ref_al == b'A'
                        && ALLELES[alt_max] == b'A')
                {
                    let _ = write!(err, " [APOBEC3 deamination-like]");
                } else if (i > 0
                    && r.loci[i].ref_al == b'C'
                    && r.loci[i - 1].ref_al == b'C'
                    && ALLELES[alt_max] == b'T')
                    || (i < ref_len
                        && r.loci[i].ref_al == b'G'
                        && i + 1 < ref_len
                        && r.loci[i + 1].ref_al == b'G'
                        && ALLELES[alt_max] == b'A')
                {
                    let _ = write!(err, " [APOBEC3G deamination-like]");
                }
                let _ = writeln!(err);
            }
        }
    }

    let _ = writeln!(
        err,
        "    {} sites masked (Ns) - {:.2}% of {} loci",
        masked,
        masked as f32 * 100.0 / ref_len as f32,
        ref_len,
    );

    r.consensus = consensus.clone();
    consensus
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_stdev_basic() {
        let vals = [1.0, 2.0, 3.0, 4.0, 5.0];
        let mean = 3.0;
        let sd = stdev(&vals, mean, false);
        // population stdev of [1,2,3,4,5] = sqrt(2) ~ 1.4142
        assert!((sd - std::f64::consts::SQRT_2).abs() < 1e-10);
    }

    #[test]
    fn test_stdev_exclude_zeros() {
        // With exclude_zeros, zeros are skipped in summation but n is still full length
        let vals = [0.0, 2.0, 0.0, 4.0];
        let mean = 3.0; // nonzero mean
        let sd = stdev(&vals, mean, true);
        // sum of (v - mean)^2 for nonzero: (2-3)^2 + (4-3)^2 = 1 + 1 = 2
        // divided by n=4 -> 0.5, sqrt -> ~0.7071
        let expected = (2.0_f64 / 4.0).sqrt();
        assert!((sd - expected).abs() < 1e-10);
    }

    #[test]
    fn test_del_frac_zero_depth() {
        let r = init_ref(b"ACGT");
        assert_eq!(del_frac(&r, 0), 0.0);
    }

    #[test]
    fn test_init_ref_uppercase() {
        let r = init_ref(b"acgt");
        assert_eq!(r.seq, b"ACGT");
        assert_eq!(r.loci[0].ref_al, b'A');
        assert_eq!(r.loci[3].ref_al, b'T');
        assert_eq!(r.n_reads, 0);
    }

    #[test]
    fn test_rc() {
        assert_eq!(rc(b"ACGT"), b"ACGT");
        assert_eq!(rc(b"AAAA"), b"TTTT");
        assert_eq!(rc(b""), b"");
    }
}
