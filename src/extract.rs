//! Primer-anchored clone detection: the `extract` phase.

use std::collections::HashMap;
use std::io::Write;

use crate::align::{encode_seq, AlnResult, QueryProfile};
use crate::amplicon::{MIN_FW_PRIMER_ALN_ACC, MIN_FW_PRIMER_ALN_LEN, MIN_RV_PRIMER_ALN_ACC, MIN_RV_PRIMER_ALN_LEN};
use crate::consensus::{build_consensus, init_ref, pileup_to_ref, Ref};
use crate::detect::{Candidate, CloneClass};
use crate::reads::ReadSupport;
use crate::seq::{reverse_complement, Sequences};
use crate::vdj::{aln_cigar, assign_vdj_best, chunk_multialign, gene_name, AlignContext, AlnAcc, Vdj};

/// Primer-anchored detection.
pub fn detect_extract(read_seqs: &[(String, Vec<u8>)], ref_fasta: &str, primer_fasta: &str, fasta_output: Option<&str>, merge_diff_threshold: f32, verbose: bool) -> Vec<Candidate> {
    let igh = Sequences::from_fasta(ref_fasta, false);
    eprintln!("{} refs found in '{}'", igh.len(), ref_fasta);

    // Pre-encode references once for repeated alignment.
    let ctx = AlignContext::new(2, -4, 4, 1);
    let igh_encoded: Vec<Vec<u8>> = igh.seqs.iter().map(|s| encode_seq(s)).collect();
    // Pre-classify IGH refs as V/D/J
    let mut v_indices: Vec<usize> = Vec::new();
    let mut d_indices: Vec<usize> = Vec::new();
    let mut j_indices: Vec<usize> = Vec::new();
    for k in 0..igh.len() {
        if igh.names[k].len() > 3 {
            match igh.names[k].as_bytes()[3] {
                b'V' => v_indices.push(k),
                b'D' => d_indices.push(k),
                b'J' => j_indices.push(k),
                _ => {}
            }
        }
    }

    let pr = Sequences::from_fasta(primer_fasta, true);
    eprintln!("{} primers found in '{}'", pr.len(), primer_fasta);
    if !crate::amplicon::validate_primer_names(&pr, primer_fasta) {
        return Vec::new();
    }

    let mut clones_vec: Vec<Vdj> = Vec::new();

    let mut fo: Option<std::fs::File> = fasta_output.map(|path| {
        std::fs::File::create(path).unwrap_or_else(|e| panic!("ERROR: failed to open '{}': {}", path, e))
    });

    for (n_reads_idx, (read_name, seq)) in read_seqs.iter().enumerate() {
        let n_reads = n_reads_idx + 1;
        if verbose {
            eprintln!("\n\n ------- read #: {} -------", n_reads);
        }

        let sl = seq.len();

        let mut fw_alns: Vec<AlnAcc> = Vec::new();
        let mut rv_alns: Vec<AlnAcc> = Vec::new();

        for j in 0..pr.len() {
            // Forward primer
            let alns = chunk_multialign(seq, sl, &pr.seqs[j], pr.lengths[j], 2, -4, 4, 1, 200);
            for aln in &alns {
                if aln.qe >= 0 && aln.te >= 0 {
                    let a = aln_cigar(seq, aln.qb as usize, aln.qe as usize, &pr.seqs[j], aln.tb as usize, aln.te as usize, false);
                    if pr.names[j].starts_with('F') {
                        fw_alns.push(a);
                    } else if pr.names[j].starts_with('R') {
                        rv_alns.push(a);
                    }
                }
            }
            // RC primer
            let alns = chunk_multialign(seq, sl, &pr.rc_seqs[j], pr.lengths[j], 2, -4, 4, 1, 200);
            for aln in &alns {
                if aln.qe >= 0 && aln.te >= 0 {
                    let mut b = aln_cigar(seq, aln.qb as usize, aln.qe as usize, &pr.rc_seqs[j], aln.tb as usize, aln.te as usize, false);
                    b.rv = true;
                    if pr.names[j].starts_with('F') {
                        fw_alns.push(b);
                    } else if pr.names[j].starts_with('R') {
                        rv_alns.push(b);
                    }
                }
            }
        }

        let mut best_vdj = Vdj {
            support: None,
            v: -1, d: -1, j: -1,
            v_aln: AlnResult::default(), d_aln: AlnResult::default(), j_aln: AlnResult::default(),
            amp_seq: Vec::new(),
        };

        // Collect valid (amp_start, amp_len, is_rv) tuples, deduplicate by coordinates
        let mut seen_amps: HashMap<(usize, usize, bool), Vdj> = HashMap::new();

        for fw in &fw_alns {
            if fw.a == 0 || (fw.m as f32 / fw.a as f32) < MIN_FW_PRIMER_ALN_ACC || fw.qe - fw.qs + 1 < MIN_FW_PRIMER_ALN_LEN {
                continue;
            }
            for rv in &rv_alns {
                if rv.a == 0 || (rv.m as f32 / rv.a as f32) < MIN_RV_PRIMER_ALN_ACC || rv.qe - rv.qs + 1 < MIN_RV_PRIMER_ALN_LEN {
                    continue;
                }
                if !(fw.rv ^ rv.rv) { continue; }
                if (fw.qs < rv.qs) != rv.rv { continue; }

                let amp_len = if fw.qe < rv.qe { rv.qe - fw.qs + 1 } else { fw.qe - rv.qs + 1 } as usize;
                if amp_len < 100 || amp_len > 600 { continue; }

                let amp_start = fw.qs.min(rv.qs) as usize;
                let key = (amp_start, amp_len, fw.rv);

                // Skip if we already computed VDJ for this exact amplicon
                if let Some(cached) = seen_amps.get(&key) {
                    let total_score = cached.v_aln.score + cached.d_aln.score + cached.j_aln.score;
                    if best_vdj.v == -1 || total_score > best_vdj.v_aln.score + best_vdj.d_aln.score + best_vdj.j_aln.score {
                        best_vdj = cached.clone();
                    }
                    continue;
                }

                let mut amp_seq = seq[amp_start..amp_start + amp_len].to_vec();
                if fw.rv {
                    amp_seq = reverse_complement(&amp_seq);
                }

                // Profile the amplicon once and reuse it across every
                // reference; recover coordinates for the three winners only.
                let amp_enc = encode_seq(&amp_seq);
                let mut prof = QueryProfile::new(&amp_enc, &ctx.mat);

                let mut best_v = -1i32;
                let mut best_v_sc = i32::MIN;
                for &k in &v_indices {
                    let s = prof.score(&igh_encoded[k], ctx.gapo, ctx.gape);
                    if best_v == -1 || s > best_v_sc { best_v = k as i32; best_v_sc = s; }
                }
                let mut best_d = -1i32;
                let mut best_d_sc = i32::MIN;
                for &k in &d_indices {
                    let s = prof.score(&igh_encoded[k], ctx.gapo, ctx.gape);
                    if best_d == -1 || s > best_d_sc { best_d = k as i32; best_d_sc = s; }
                }
                let mut best_j = -1i32;
                let mut best_j_sc = i32::MIN;
                for &k in &j_indices {
                    let s = prof.score(&igh_encoded[k], ctx.gapo, ctx.gape);
                    if best_j == -1 || s > best_j_sc { best_j = k as i32; best_j_sc = s; }
                }

                let no_aln = AlnResult { score: -1000000, ..AlnResult::default() };
                let best_v_aln = if best_v >= 0 { ctx.align_encoded(&amp_enc, &igh_encoded[best_v as usize]) } else { no_aln };
                let best_d_aln = if best_d >= 0 { ctx.align_encoded(&amp_enc, &igh_encoded[best_d as usize]) } else { no_aln };
                let best_j_aln = if best_j >= 0 { ctx.align_encoded(&amp_enc, &igh_encoded[best_j as usize]) } else { no_aln };

                let vdj_result = Vdj {
                    support: Some(ReadSupport::new(
                        read_name.clone(), amp_start, amp_start + amp_len, fw.rv)),
                    v: best_v, d: best_d, j: best_j,
                    v_aln: best_v_aln, d_aln: best_d_aln, j_aln: best_j_aln,
                    amp_seq,
                };
                seen_amps.insert(key, vdj_result.clone());

                // Check VDJ order
                if best_v_aln.qb < best_j_aln.qb {
                    if best_d_aln.qb > best_j_aln.qb || best_d_aln.qb < best_v_aln.qb { continue; }
                } else {
                    if best_d_aln.qb < best_j_aln.qb || best_d_aln.qb > best_v_aln.qb { continue; }
                }

                let total_score = best_v_aln.score + best_d_aln.score + best_j_aln.score;
                if best_vdj.v == -1 || total_score > best_vdj.v_aln.score + best_vdj.d_aln.score + best_vdj.j_aln.score {
                    best_vdj = vdj_result;
                }
            }
        }

        if best_vdj.v != -1 && best_vdj.v_aln.qe < best_vdj.j_aln.qb && best_vdj.v_aln.score > 300 && best_vdj.j_aln.score > 50 {
            if let Some(ref mut f) = fo {
                let _ = write!(f, ">{}", read_name);
                let _ = write!(f, " {}: {}", igh.names[best_vdj.v as usize], best_vdj.v_aln.score);
                let _ = write!(f, " {}: {}", igh.names[best_vdj.d as usize], best_vdj.d_aln.score);
                let _ = writeln!(f, " {}: {}", igh.names[best_vdj.j as usize], best_vdj.j_aln.score);
                let _ = writeln!(f, "{}", std::str::from_utf8(&best_vdj.amp_seq).unwrap_or(""));
            }
            clones_vec.push(best_vdj);
        }
    }

    // Cluster by VDJ
    let mut clusters: Vec<Vec<Vdj>> = Vec::new();
    for clone in &clones_vec {
        let mut found = false;
        for cluster in clusters.iter_mut() {
            if clone.v == cluster[0].v && clone.d == cluster[0].d && clone.j == cluster[0].j {
                cluster.push(clone.clone());
                found = true;
                break;
            }
        }
        if !found {
            clusters.push(vec![clone.clone()]);
        }
    }

    // Sort clusters by size (descending)
    clusters.sort_by(|a, b| b.len().cmp(&a.len()));

    // Build consensus for each cluster, merge similar ones.
    // Track which cluster indices have been merged into each consensus
    // so we can re-pileup all reads after a merge.
    let mut consensi: Vec<Ref> = Vec::new();
    let mut consensi_cluster_indices: Vec<Vec<usize>> = Vec::new();

    for c in 0..clusters.len() {
        // Pick template with highest total VDJ score
        let mut template_idx = 0;
        let mut template_score = 0;
        for (i, clone) in clusters[c].iter().enumerate() {
            let total = clone.v_aln.score + clone.d_aln.score + clone.j_aln.score;
            if total > template_score || i == 0 {
                template_idx = i;
                template_score = total;
            }
        }

        let template = &clusters[c][template_idx];
        let mut r = init_ref(&template.amp_seq);
        for clone in &clusters[c] {
            pileup_to_ref(&mut r, &clone.amp_seq, 2, -4, 4, 1, true);
        }
        let cons = build_consensus(&mut r, 1, 0.8, false);

        // Second round consensus
        let mut r2 = init_ref(&cons);
        for clone in &clusters[c] {
            pileup_to_ref(&mut r2, &clone.amp_seq, 2, -4, 4, 1, true);
        }
        let cons2 = build_consensus(&mut r2, 1, 0.8, false);

        // Try to merge with existing consensus
        let mut merged = false;
        for o in 0..consensi.len() {
            let diff = pileup_to_ref(&mut consensi[o], &cons2, 2, -4, 4, 1, false);
            eprintln!("comparing cluster {} to other {}, diff: {} / {}", c, o, diff, consensi[o].seq.len());
            if diff <= (consensi[o].seq.len() as f32 * merge_diff_threshold) as i32 {
                eprintln!("  merging...");
                // Merge: rebuild consensus from ALL reads (existing + new cluster)
                consensi_cluster_indices[o].push(c);
                let all_indices = consensi_cluster_indices[o].clone();
                // First round: pileup all reads from all merged clusters
                for clone in &clusters[c] {
                    pileup_to_ref(&mut consensi[o], &clone.amp_seq, 2, -4, 4, 1, true);
                }
                let merged_cons = build_consensus(&mut consensi[o], 1, 0.8, false);
                // Second round: re-pileup ALL reads onto the merged consensus
                let mut r3 = init_ref(&merged_cons);
                for &ci in &all_indices {
                    for clone in &clusters[ci] {
                        pileup_to_ref(&mut r3, &clone.amp_seq, 2, -4, 4, 1, true);
                    }
                }
                build_consensus(&mut r3, 1, 0.8, false);
                consensi[o] = r3;
                merged = true;
                break;
            }
        }
        if !merged {
            consensi_cluster_indices.push(vec![c]);
            consensi.push(r2);
        }
    }

    // Reads come from the clusters that fed each consensus.
    let mut out = Vec::new();
    for (o, cons) in consensi.iter().enumerate() {
        let clone = assign_vdj_best(&cons.consensus, cons.consensus.len(), &igh);
        let mut reads = Vec::new();
        for &ci in &consensi_cluster_indices[o] {
            for member in &clusters[ci] {
                if let Some(sup) = &member.support { reads.push(sup.clone()); }
            }
        }
        out.push(Candidate {
            class: CloneClass::Vj,
            consensus: clone.amp_seq.clone(),
            raw_consensus: cons.consensus.clone(),
            v: gene_name(clone.v, &igh),
            d: gene_name(clone.d, &igh),
            j: gene_name(clone.j, &igh),
            v_score: clone.v_aln.score,
            d_score: clone.d_aln.score,
            j_score: clone.j_aln.score,
            n_reads: cons.n_reads,
            reads,
            extra: Vec::new(),
        });
    }
    out
}
