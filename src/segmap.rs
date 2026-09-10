//! Paralogy-agnostic clone detection by mapping reads onto germline segments.
//!
//! Unlike the other phases this consults no genomic coordinate: `extract` needs
//! a primer-flanked amplicon within one read and `junctions` needs the aligner
//! to have placed the read correctly, while a read matching the IGHV3-74
//! segment is recognised here regardless of which paralogous locus it came
//! from. It also works on reads aligned to any reference, or none.
//!
//! Mapping alone does not suffice. J segments are ~50 bp, too short for a
//! minimizer-based mapper to seed reliably, and "best J anywhere in the read"
//! tends to lock onto an unrelated germline J elsewhere in a multi-kb genomic
//! read. So the mapper places the long V segment, and the J is found by full DP
//! in a bounded window beside that V hit -- which also excludes distant
//! germline J segments by construction.

use rammap::{Aligner, Preset, Strand};

use crate::align::{build_score_matrix, encode_seq, sw_align, QueryProfile};
use crate::bam;
use crate::consensus::{build_consensus, init_ref, pileup_to_ref};
use crate::detect::{Candidate, CloneClass};
use crate::fasta;
use crate::reads::ReadSupport;
use crate::seq::reverse_complement;

/// Strip an IMGT allele suffix: `IGHV3-11*02` -> `IGHV3-11`.
fn gene_of(name: &str) -> &str {
    match name.find('*') { Some(i) => &name[..i], None => name }
}

/// IMGT marks non-functional J segments with a trailing `P` (`IGHJ1P*02`).
/// A rearrangement onto one is not productive, and admitting them yields false
/// clones.
fn is_pseudo_j(name: &str) -> bool {
    gene_of(name).ends_with('P')
}

/// A read judged to span a V-J junction.
struct Junction {
    /// Which read and sub-range produced this junction.
    support: ReadSupport,
    v_name: String,
    j_name: String,
    v_matches: usize,
    j_score: i32,
    gap: usize,
    seq: Vec<u8>,
}

/// Detect clones by mapping reads onto germline V/D/J segments.
pub fn detect_segmap(
    bam_path: Option<&str>,
    reads_path: Option<&str>,
    region: &str,
    ref_fasta: &str,
    min_v_match: usize,
    min_j_score: i32,
    max_gap: usize,
    min_reads: usize,
    allow_pseudo_j: bool,
    verbose: bool,
) -> Vec<Candidate> {
    // Read the reference once, splitting it into the V segments the mapper will
    // index and the J segments the DP pass will scan.
    let mut v_segs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut j_refs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut reader = match fasta::open(ref_fasta) {
        Ok(r) => r,
        Err(e) => { eprintln!("ERROR: cannot open '{ref_fasta}': {e}"); return Vec::new(); }
    };
    while let Ok(Some(rec)) = reader.read_next() {
        let name = rec.name().to_string();
        if name.len() <= 3 { continue; }
        match name.as_bytes()[3] {
            // Drop non-functional V pseudogenes, as cmd_junctions does — they
            // otherwise absorb junction-spanning reads.
            b'V' if !name.contains('(') => v_segs.push((name, rec.sequence().to_vec())),
            b'J' if allow_pseudo_j || !is_pseudo_j(&name) => j_refs.push((name, rec.sequence().to_vec())),
            _ => {}
        }
    }
    eprintln!("{} functional V segments indexed; {} J segments for DP{}",
        v_segs.len(), j_refs.len(),
        if allow_pseudo_j { " (incl. pseudogenes)" } else { " (functional only)" });
    if v_segs.is_empty() || j_refs.is_empty() {
        eprintln!("ERROR: reference yielded no V or no J segments");
        return Vec::new();
    }
    let aligner = Aligner::from_seqs(v_segs, Preset::MapOnt);
    let j_encoded: Vec<Vec<u8>> = j_refs.iter().map(|(_, s)| encode_seq(s)).collect();
    let mat = build_score_matrix(2, -4);

    // Reads from a BAM IGH region, or straight from FASTA/Q.
    let read_seqs: Vec<(String, Vec<u8>)> = match (bam_path, reads_path) {
        (Some(b), None) => match bam::extract_reads_from_bam(b, region) {
            Ok(rs) => rs.into_iter().map(|r| (r.name, r.sequence)).collect(),
            Err(e) => { eprintln!("ERROR reading BAM: {e}"); return Vec::new(); }
        },
        (None, Some(p)) => {
            let mut v = Vec::new();
            let mut rd = match fasta::open(p) {
                Ok(r) => r,
                Err(e) => { eprintln!("ERROR: cannot open '{p}': {e}"); return Vec::new(); }
            };
            while let Ok(Some(rec)) = rd.read_next() {
                v.push((rec.name().to_string(), rec.sequence().to_vec()));
            }
            v
        }
        _ => { eprintln!("ERROR: segmap requires exactly one of --bam or -q"); return Vec::new(); }
    };
    eprintln!("{} reads to scan", read_seqs.len());

    // Margin beyond max_gap so the J segment itself fits inside the window.
    const J_MARGIN: usize = 120;

    let mut junctions: Vec<Junction> = Vec::new();
    let (mut with_v, mut with_j) = (0usize, 0usize);

    for (name, seq) in &read_seqs {
        // 1. Mapper places the long V segment.
        let result = aligner.map_seq(name, seq);
        let best_v = result.mappings.iter()
            .filter(|m| m.matches >= min_v_match)
            .max_by_key(|m| m.matches);
        let Some(v) = best_v else { continue };
        with_v += 1;

        // 2. DP-scan for a J in a bounded window on each side of the V hit. The
        //    rearranged J lies 3' of V, but which read direction that is depends
        //    on the read's strand, so both sides are tried and the better taken.
        //    A window is only ever max_gap+J_MARGIN long, so a distant germline
        //    J can never become a candidate.
        let span = max_gap + J_MARGIN;
        let mut windows: Vec<(usize, usize)> = Vec::new();
        windows.push((v.query_end, (v.query_end + span).min(seq.len())));   // downstream
        windows.push((v.query_start.saturating_sub(span), v.query_start));  // upstream

        let mut best: Option<(i32, String, usize)> = None; // (score, j name, gap)
        for (ws, we) in windows {
            if we <= ws + 20 { continue; }
            let win = &seq[ws..we];
            for oriented in [win.to_vec(), reverse_complement(win)] {
                let enc = encode_seq(&oriented);
                let mut prof = QueryProfile::new(&enc, &mat);
                // Cheap batched forward pass picks the winner, then one full
                // alignment recovers coordinates — same pattern as the V/D/J
                // sweep in extract.
                let mut top = (i32::MIN, 0usize);
                for (k, jenc) in j_encoded.iter().enumerate() {
                    let s = prof.score(jenc, 4, 1);
                    if s > top.0 { top = (s, k); }
                }
                if top.0 <= min_j_score { continue; }
                let aln = sw_align(&enc, &j_encoded[top.1], 5, &mat, 4, 1);
                if aln.qb < 0 { continue; }
                // Gap = bases between the V hit and the J hit inside the window.
                let gap = aln.qb as usize;
                if gap > max_gap { continue; }
                if best.as_ref().map_or(true, |b| aln.score > b.0) {
                    best = Some((aln.score, j_refs[top.1].0.clone(), gap));
                }
            }
        }
        let Some((j_score, j_name, gap)) = best else { continue };
        with_j += 1;

        // Junction sequence: the V hit plus the window that produced the J.
        let lo = v.query_start.saturating_sub(if matches!(v.strand, Strand::Reverse) { span } else { 0 });
        let hi = (v.query_end + span).min(seq.len());
        if hi <= lo + 50 { continue; }
        if verbose {
            eprintln!("  {name}  V={} ({}) J={} ({}) gap={gap}",
                v.target_name, v.matches, j_name, j_score);
        }
        junctions.push(Junction {
            support: ReadSupport::new(name.clone(), lo, hi, false),
            v_name: v.target_name.to_string(),
            j_name,
            v_matches: v.matches,
            j_score,
            gap,
            seq: seq[lo..hi].to_vec(),
        });
    }
    eprintln!("{with_v} reads with a V hit (>= {min_v_match} matches); {with_j} with a J within {max_gap}bp (score > {min_j_score})");

    // Cluster by (V gene, J gene) — allele-insensitive, no genomic coordinates.
    let mut clusters: Vec<(String, String, Vec<Junction>)> = Vec::new();
    for jn in junctions {
        let (vg, jg) = (gene_of(&jn.v_name).to_string(), gene_of(&jn.j_name).to_string());
        match clusters.iter_mut().find(|(cv, cj, _)| *cv == vg && *cj == jg) {
            Some((_, _, v)) => v.push(jn),
            None => clusters.push((vg, jg, vec![jn])),
        }
    }
    clusters.sort_by(|a, b| b.2.len().cmp(&a.2.len()));

    let mut out: Vec<Candidate> = Vec::new();
    for (vg, jg, members) in &clusters {
        if members.len() < min_reads { continue; }
        let best = members.iter().max_by_key(|m| m.v_matches).unwrap();
        let template = members.iter().max_by_key(|m| m.seq.len()).unwrap();
        let mut r = init_ref(&template.seq);
        for m in members {
            pileup_to_ref(&mut r, &m.seq, 2, -4, 4, 1, true);
        }
        let cons = build_consensus(&mut r, 1, 0.8, false);
        let median_gap = {
            let mut g: Vec<usize> = members.iter().map(|m| m.gap).collect();
            g.sort_unstable();
            g[g.len() / 2]
        };

        eprintln!("------ clone: {} reads, {vg} / {jg} (best {} / {}) ------",
            members.len(), best.v_name, best.j_name);

        out.push(Candidate {
            class: CloneClass::Vj,
            consensus: cons.clone(),
            raw_consensus: cons.clone(),
            v: vg.clone(),
            d: String::new(),
            j: jg.clone(),
            v_score: 0,
            d_score: 0,
            j_score: best.j_score,
            n_reads: members.len() as u32,
            reads: members.iter().map(|m| m.support.clone()).collect(),
            extra: vec![
                ("V_allele".into(), format!("\"{}\"", best.v_name)),
                ("V_matches".into(), best.v_matches.to_string()),
                ("J_allele".into(), format!("\"{}\"", best.j_name)),
                ("median_gap".into(), median_gap.to_string()),
            ],
        });
    }
    out
}

