//! `clone`: high-fraction clone calling from amplicon reads.


use crate::amplicon::extract_amplicon;
use crate::consensus::{build_consensus, init_ref, init_refs, pileup_to_ref, Ref, RefSet};
use crate::detect::merges;
use crate::fasta;
use crate::seq::Sequences;
use crate::vdj::{aln_cigar, assign_vdj};

pub fn cmd_clone(
    read_fasta: &str,
    primer_fasta: Option<&str>,
    barcode_fasta: Option<&str>,
    ref_fasta: Option<&str>,
    _demux_prefix: Option<&str>,
    n_threads: usize,
    careful: bool,
    max_reads: i32,
    format: &str,
    merge_identity: f64,
    merge_coverage: f64,
    assign_max_err: f32,
    consolidate_min_depth: u32,
    freeze_after: i32,
    _verbose: bool,
) -> i32 {
    let json_out = match format {
        "json" => true,
        "fasta" => false,
        other => {
            eprintln!("ERROR: unknown --format '{}' (want json or fasta)", other);
            return 1;
        }
    };
    let primer_fasta = match primer_fasta {
        Some(p) => p,
        None => {
            if barcode_fasta.is_none() {
                eprintln!("-p primers OR -b barcodes is required");
                return 1;
            }
            // This shouldn't happen in normal flow but handle gracefully
            eprintln!("-p primers is required for clone command");
            return 1;
        }
    };

    let pr = Sequences::from_fasta(primer_fasta, true);
    eprintln!("{} primers found in '{}'", pr.len(), primer_fasta);
    if !crate::amplicon::validate_primer_names(&pr, primer_fasta) {
        return 1;
    }

    let bc = barcode_fasta.map(|path| {
        let b = Sequences::from_fasta(path, true);
        eprintln!("{} barcodes found in '{}'", b.len(), path);
        b
    });

    let n_bc = bc.as_ref().map_or(1, |b| b.len());

    let igh = match ref_fasta {
        Some(path) => {
            let i = Sequences::from_fasta(path, false);
            eprintln!("{} refs found in '{}'", i.len(), path);
            if !crate::vdj::validate_igh_reference(&i, path) {
                return 1;
            }
            Some(i)
        }
        None => None,
    };

    // Read all sequences into memory
    let mut all_seqs: Vec<(Vec<u8>, String)> = Vec::new();
    {
        let mut reader = fasta::open(read_fasta).expect("Cannot open reads file");
        while let Ok(Some(rec)) = reader.read_next() {
            let seq = rec.sequence().to_vec();
            let name = rec.name().to_string();
            all_seqs.push((seq, name));
            if max_reads > 0 && all_seqs.len() >= max_reads as usize {
                break;
            }
        }
    }
    let total = all_seqs.len() as i32;
    eprintln!("Read {} sequences, processing with {} threads", total, n_threads);

    // ---- Phase 1: Extract amplicons in parallel (embarrassingly parallel) ----
    let pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build().unwrap();

    let amplicons: Vec<(Option<Vec<u8>>, i32)> = pool.install(|| {
        use rayon::prelude::*;
        all_seqs.par_iter().enumerate().map(|(idx, (seq, _name))| {
            if idx % 10000 == 0 {
                eprintln!("{} reads", idx);
            }
            let l = seq.len();
            if l == 0 {
                return (None, 0i32);
            }
            let amp = extract_amplicon(seq, l, bc.as_ref(), &pr, 25, 25, 50);
            (amp.seq, amp.barcode)
        }).collect()
    });

    // ---- Phase 2: Sequential clustering (requires mutable state) ----
    let mut refs: Vec<RefSet> = (0..n_bc).map(|_| init_refs()).collect();
    let mut bc_counts = vec![0i32; n_bc];
    let mut make_new_clusters = vec![true; n_bc];
    let mut has_primers = 0i32;
    let mut has_barcodes = 0i32;
    let mut has_both = 0i32;

    for (_idx, (amp_seq_opt, barcode)) in amplicons.iter().enumerate() {
        if amp_seq_opt.is_some() {
            has_primers += 1;
        }
        if *barcode >= 0 {
            has_barcodes += 1;
        }

        let amp_seq = match amp_seq_opt {
            Some(s) => s,
            None => continue,
        };

        let bc_idx = if bc.is_some() {
            if *barcode < 0 { continue; }
            *barcode as usize
        } else {
            0
        };

        has_both += 1;
        bc_counts[bc_idx] += 1;

        // After 1000 reads for a barcode, stop seeding clusters and prune to
        // the top 10. Consolidate first: pruning raw clusters fills the ten
        // slots with fragments of whatever clone is most abundant
        if make_new_clusters[bc_idx] && bc_counts[bc_idx] == freeze_after {
            eprintln!("... Found enough of barcode {}", bc_idx);
            make_new_clusters[bc_idx] = false;
            let (before, after) =
                consolidate_clusters(&mut refs[bc_idx], merge_identity, merge_coverage,
                                     consolidate_min_depth, careful);
            if before != after {
                eprintln!("    consolidated {} cluster(s) into {} distinct clone(s) before pruning",
                          before, after);
            }
            if refs[bc_idx].refs.len() > 10 {
                for i in 0..10 {
                    let mut highest = i;
                    for j in (i + 1)..refs[bc_idx].refs.len() {
                        if refs[bc_idx].refs[j].n_reads > refs[bc_idx].refs[highest].n_reads {
                            highest = j;
                        }
                    }
                    refs[bc_idx].refs.swap(i, highest);
                }
                eprintln!("    pruning {} clone(s) to the top 10", refs[bc_idx].refs.len());
                refs[bc_idx].refs.truncate(10);
            }
        }

        // Find best matching cluster
        let mut min_diff = i32::MAX;
        let mut best = -1i32;
        for i in 0..refs[bc_idx].refs.len() {
            let diff = pileup_to_ref(&mut refs[bc_idx].refs[i], amp_seq, 2, -4, 4, 1, false);
            if diff < min_diff {
                best = i as i32;
                min_diff = diff;
            }
        }

        let err = min_diff as f32 / amp_seq.len() as f32;
        if best != -1 && err < 0.03 {
            pileup_to_ref(&mut refs[bc_idx].refs[best as usize], amp_seq, 2, -4, 4, 1, true);
        } else if make_new_clusters[bc_idx] {
            let mut r = init_ref(amp_seq);
            pileup_to_ref(&mut r, amp_seq, 2, -4, 4, 1, true);
            refs[bc_idx].refs.push(r);
        }
    }

    eprintln!("{}/{} reads had good primers ({:.2} %)", has_primers, total, has_primers as f32 / total.max(1) as f32 * 100.0);
    eprintln!("{}/{} reads had dual barcodes ({:.2} %)", has_barcodes, total, has_barcodes as f32 / total.max(1) as f32 * 100.0);
    eprintln!("{}/{} reads had both ({:.2} %)", has_both, total, has_both as f32 / total.max(1) as f32 * 100.0);

    eprintln!("Building consensus sequences...");

    // Clustering seeds each cluster from a single raw read, so one clone
    // fragments across many clusters: two ONT reads of the same molecule differ
    // by more than the 3% assignment threshold. Fragments are reunited here, in
    // consensus space
    let mut records: Vec<CloneRecord> = Vec::new();
    let mut assigned_total = 0usize;
    let mut unassigned_total = 0usize;

    for b in 0..n_bc {
        let bc_name = if n_bc > 1 {
            if let Some(ref bc_seqs) = bc { bc_seqs.names[b].clone() } else { "nobc".to_string() }
        } else {
            "nobc".to_string()
        };
        if n_bc == 1 {
            eprintln!("(No barcoding), {} reads", bc_counts[b]);
        } else {
            eprintln!("Barcode '{}', {} reads", bc_name, bc_counts[b]);
        }

        // ---- Stage 1: one consensus per seed cluster ----
        let mut seeds: Vec<(usize, u32, Vec<u8>)> = Vec::new();
        for i in 0..refs[b].refs.len() {
            // n_reads rather than pileup depth at locus 0: consolidation
            // re-seeds a merged cluster, so its pileup holds only the reads
            // that arrived afterwards while n_reads carries the full support.
            let depth: u32 = refs[b].refs[i].n_reads;
            eprintln!("  cluster {}... {} X", i, depth);
            if depth >= 50 {
                let cons = build_consensus(&mut refs[b].refs[i], 20, 0.8, careful);
                if !cons.is_empty() {
                    seeds.push((i, depth, cons));
                }
            }
        }

        // ---- Stage 2: merge the fragments ----
        // Deepest first, so the representative is the best-supported consensus.
        // Candidates are compared against representatives rather than chained
        // transitively, which would let a chain of near-misses link two clones
        // that do not match each other.
        seeds.sort_by(|x, y| y.1.cmp(&x.1));
        let mut reps: Vec<Vec<u8>> = Vec::new();
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for (idx, _depth, cons) in &seeds {
            let mut joined = None;
            for (ri, rep) in reps.iter().enumerate() {
                if merges(cons, rep, merge_identity, merge_coverage).is_some() {
                    joined = Some(ri);
                    break;
                }
            }
            match joined {
                Some(ri) => groups[ri].push(*idx),
                None => {
                    reps.push(cons.clone());
                    groups.push(vec![*idx]);
                }
            }
        }
        eprintln!("  {} cluster consensus(es) -> {} distinct clone(s)", seeds.len(), reps.len());
        for (ri, g) in groups.iter().enumerate() {
            if g.len() > 1 {
                let mut sorted = g.clone();
                sorted.sort_unstable();
                eprintln!("    clone {} unites seed clusters {:?}", ri, sorted);
            }
        }
        if reps.is_empty() {
            continue;
        }

        // ---- Stage 3: reassign every extracted read to its best clone ----
        // Reads now meet a denoised consensus rather than a single raw seed, so
        // the noise floor is one read's error instead of two reads'. Assignment
        // is best-match first and threshold second: a divergent clone keeps its
        // own reads because it matches them better, not because of the cutoff.
        let mut finals: Vec<Ref> = reps.iter().map(|c| init_ref(c)).collect();
        let mut counts = vec![0u32; reps.len()];
        let mut unassigned = 0usize;
        for (amp_seq_opt, barcode) in amplicons.iter() {
            let amp = match amp_seq_opt {
                Some(s) => s,
                None => continue,
            };
            if bc.is_some() && (*barcode < 0 || *barcode as usize != b) {
                continue;
            }
            let mut best = -1i32;
            let mut min_diff = i32::MAX;
            for (i, r) in finals.iter_mut().enumerate() {
                let d = pileup_to_ref(r, amp, 2, -4, 4, 1, false);
                if d < min_diff {
                    min_diff = d;
                    best = i as i32;
                }
            }
            let err = if amp.is_empty() { 1.0 } else { min_diff as f32 / amp.len() as f32 };
            if best >= 0 && err < assign_max_err {
                pileup_to_ref(&mut finals[best as usize], amp, 2, -4, 4, 1, true);
                counts[best as usize] += 1;
            } else {
                unassigned += 1;
            }
        }
        let assigned: usize = counts.iter().map(|c| *c as usize).sum();
        assigned_total += assigned;
        unassigned_total += unassigned;
        eprintln!("  reassigned {} read(s); {} matched no clone within {:.0}% error",
                  assigned, unassigned, assign_max_err * 100.0);

        // ---- Stage 4: rebuild each consensus from every read it now owns ----
        let igh = match igh {
            Some(ref g) => g,
            None => {
                eprintln!("  no reference given, so no V(D)J assignment");
                continue;
            }
        };
        for ri in 0..reps.len() {
            let cons = build_consensus(&mut finals[ri], 20, 0.8, careful);
            if cons.is_empty() {
                continue;
            }
            let clone = assign_vdj(&cons, cons.len(), igh);
            if clone.v >= 0 && clone.d >= 0 && clone.j >= 0 {
                let v_acc = aln_cigar(&cons, clone.v_aln.qb as usize, clone.v_aln.qe as usize, &igh.seqs[clone.v as usize], clone.v_aln.tb as usize, clone.v_aln.te as usize, false);
                let d_acc = aln_cigar(&cons, clone.d_aln.qb as usize, clone.d_aln.qe as usize, &igh.seqs[clone.d as usize], clone.d_aln.tb as usize, clone.d_aln.te as usize, false);
                let j_acc = aln_cigar(&cons, clone.j_aln.qb as usize, clone.j_aln.qe as usize, &igh.seqs[clone.j as usize], clone.j_aln.tb as usize, clone.j_aln.te as usize, false);
                // A gene index can be valid while its alignment coordinates are
                // not, which leaves nothing measurable to report.
                if v_acc.a == 0 || d_acc.a == 0 || j_acc.a == 0 {
                    eprintln!("    clone {} ({}X) has a V(D)J call with no usable alignment, not reported",
                              ri, counts[ri]);
                    continue;
                }
                let mut seed_clusters = groups[ri].clone();
                seed_clusters.sort_unstable();
                records.push(CloneRecord {
                    name: format!("{}_clone_{:04}", bc_name, ri),
                    barcode: bc_name.clone(),
                    cluster: seed_clusters.first().copied().unwrap_or(ri),
                    seed_clusters,
                    n_reads: counts[ri],
                    v: GeneHit::new(igh.names[clone.v as usize].clone(), v_acc.m as i64, v_acc.a as i64),
                    d: GeneHit::new(igh.names[clone.d as usize].clone(), d_acc.m as i64, d_acc.a as i64),
                    j: GeneHit::new(igh.names[clone.j as usize].clone(), j_acc.m as i64, j_acc.a as i64),
                    sequence: std::str::from_utf8(&cons).unwrap_or("").to_string(),
                });
            } else {
                eprintln!(
                    "    clone {} ({}X) has no complete V(D)J assignment (V:{} D:{} J:{}), not reported",
                    ri, counts[ri],
                    if clone.v >= 0 { "ok" } else { "none" },
                    if clone.d >= 0 { "ok" } else { "none" },
                    if clone.j >= 0 { "ok" } else { "none" },
                );
            }
        }
    }

    // Human-readable form of every reported clone, kept on stderr so stdout
    // carries only the machine-readable output.
    for r in &records {
        eprintln!("{}", r.summary_line());
    }
    eprintln!("{} consensus clone(s) reported", records.len());

    if json_out {
        emit_json(&records, total, has_primers, has_barcodes, has_both,
                  assigned_total, unassigned_total);
    } else {
        for r in &records {
            println!(">{}", r.summary_line());
            println!("{}", r.sequence);
        }
    }

    0
}

/// One reference gene hit on a consensus: which gene, and how well it aligned.
struct GeneHit {
    name: String,
    matches: i64,
    aligned: i64,
}

impl GeneHit {
    fn new(name: String, matches: i64, aligned: i64) -> Self {
        GeneHit { name, matches, aligned }
    }
    fn identity(&self) -> f64 {
        if self.aligned > 0 { self.matches as f64 / self.aligned as f64 } else { 0.0 }
    }
}

/// A consensus clone: one cluster that cleared the depth gate and assigned a
/// complete V-D-J.
struct CloneRecord {
    name: String,
    barcode: String,
    cluster: usize,
    /// Seed clusters united into this clone. More than one means the clustering
    /// pass fragmented a single clone across several raw-read seeds.
    seed_clusters: Vec<usize>,
    n_reads: u32,
    v: GeneHit,
    d: GeneHit,
    j: GeneHit,
    sequence: String,
}

impl CloneRecord {
    /// The original FASTA header text, minus the leading '>'.
    fn summary_line(&self) -> String {
        format!(
            "{} {}X {} {}/{} {:.4} {} {}/{} {:.4} {} {}/{} {:.4}",
            self.name, self.n_reads,
            self.v.name, self.v.matches, self.v.aligned, self.v.identity(),
            self.d.name, self.d.matches, self.d.aligned, self.d.identity(),
            self.j.name, self.j.matches, self.j.aligned, self.j.identity(),
        )
    }
}

/// Escape a string for inclusion in a JSON string literal. Gene names come from
/// FASTA headers, which are not guaranteed to be JSON-safe.
fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

/// Emit the consensus clones as JSON on stdout, under the same `IGH_clones`
/// envelope `detect` uses so downstream readers do not need a second parser.
fn emit_json(records: &[CloneRecord], total: i32, has_primers: i32, has_barcodes: i32,
             has_both: i32, assigned: usize, unassigned: usize) {
    println!("{{");
    println!("  \"IGH_clones\": [");
    for (i, r) in records.iter().enumerate() {
        if i > 0 {
            println!(",");
        }
        print!(
            concat!(
                "    {{\n",
                "      \"clone_id\": {},\n",
                "      \"name\": \"{}\",\n",
                "      \"barcode\": \"{}\",\n",
                "      \"cluster\": {},\n",
                "      \"seed_clusters\": [{}],\n",
                "      \"n_reads\": {},\n",
                "      \"V\": \"{}\",\n",
                "      \"D\": \"{}\",\n",
                "      \"J\": \"{}\",\n",
                "      \"V_matches\": {}, \"V_aligned\": {}, \"V_identity\": {:.4},\n",
                "      \"D_matches\": {}, \"D_aligned\": {}, \"D_identity\": {:.4},\n",
                "      \"J_matches\": {}, \"J_aligned\": {}, \"J_identity\": {:.4},\n",
                "      \"sequence\": \"{}\"\n",
                "    }}"
            ),
            i,
            esc(&r.name),
            esc(&r.barcode),
            r.cluster,
            r.seed_clusters.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(", "),
            r.n_reads,
            esc(&r.v.name),
            esc(&r.d.name),
            esc(&r.j.name),
            r.v.matches, r.v.aligned, r.v.identity(),
            r.d.matches, r.d.aligned, r.d.identity(),
            r.j.matches, r.j.aligned, r.j.identity(),
            esc(&r.sequence),
        );
    }
    if !records.is_empty() {
        println!();
    }
    println!("  ],");
    println!("  \"summary\": {{");
    println!("    \"n_clones\": {},", records.len());
    println!("    \"reads_read\": {},", total);
    println!("    \"reads_with_primers\": {},", has_primers);
    println!("    \"reads_with_barcodes\": {},", has_barcodes);
    println!("    \"reads_with_both\": {},", has_both);
    println!("    \"reads_assigned_to_clones\": {},", assigned);
    println!("    \"reads_unassigned\": {}", unassigned);
    println!("  }}");
    println!("}}");
}

/// Collapse cluster fragments into one cluster per distinct clone.
/// Returns (clusters before, clusters after).
fn consolidate_clusters(set: &mut RefSet, merge_identity: f64, merge_coverage: f64,
                        min_merge_depth: u32, careful: bool) -> (usize, usize) {
    let before = set.refs.len();
    let mut slots: Vec<Option<Ref>> = std::mem::take(&mut set.refs).into_iter().map(Some).collect();

    // Deepest first, so each representative is the best-supported consensus.
    let mut order: Vec<usize> = (0..slots.len()).collect();
    order.sort_by(|&a, &b| {
        let na = slots[b].as_ref().map_or(0, |r| r.n_reads);
        let nb = slots[a].as_ref().map_or(0, |r| r.n_reads);
        na.cmp(&nb)
    });

    // Per group: the representative consensus, its members, and their total reads.
    let mut reps: Vec<(Vec<u8>, Vec<Ref>, u32)> = Vec::new();
    let mut kept: Vec<Ref> = Vec::new();
    for &i in &order {
        let mut r = match slots[i].take() {
            Some(r) => r,
            None => continue,
        };
        if r.n_reads < min_merge_depth {
            kept.push(r);
            continue;
        }
        let cons = build_consensus(&mut r, 20, 0.8, careful);
        if cons.is_empty() {
            kept.push(r);
            continue;
        }
        let mut joined = None;
        for (ri, (rep, _, _)) in reps.iter().enumerate() {
            if merges(&cons, rep, merge_identity, merge_coverage).is_some() {
                joined = Some(ri);
                break;
            }
        }
        match joined {
            Some(ri) => {
                reps[ri].2 += r.n_reads;
                reps[ri].1.push(r);
            }
            None => {
                let n = r.n_reads;
                reps.push((cons, vec![r], n));
            }
        }
    }

    let mut out: Vec<Ref> = Vec::with_capacity(reps.len() + kept.len());
    for (cons, mut members, summed) in reps {
        if members.len() == 1 {
            // Absorbed nothing: keep the original pileup untouched.
            out.push(members.pop().expect("one member"));
        } else {
            let mut r = init_ref(&cons);
            r.n_reads = summed;
            out.push(r);
        }
    }
    out.extend(kept);
    let after = out.len();
    set.refs = out;
    (before, after)
}
