//! Split-read junction detection: the `junctions` (V-J) and `dj` phases.

use crate::bam;
use crate::consensus::{build_consensus, init_ref, pileup_to_ref};
use crate::detect::{Candidate, CloneClass};
use crate::reads::ReadSupport;
use crate::seq::Sequences;
use crate::vdj::{assign_vdj_best, Vdj};

pub fn detect_junctions(bam_path: &str, ref_fasta: &str, region: &str, mode: &str, min_clip: usize, window: usize, min_reads: usize, blacklist: &[usize], gene_map: &[(usize, usize, String, char)], rss_tol: usize, verbose: bool) -> Vec<Candidate> {
    let igh_all = Sequences::from_fasta(ref_fasta, false);
    eprintln!("{} refs found in '{}'", igh_all.len(), ref_fasta);

    // Drop non-functional V pseudogenes (IMGT IGHV(II)-/IGHV(III)- families,
    // parenthesised names). They sit near common breakpoints and draw spurious
    // window assignments. D and J refs are kept in full.
    let igh = {
        let mut seqs = Vec::new();
        let mut rc_seqs = Vec::new();
        let mut names = Vec::new();
        let mut lengths = Vec::new();
        for i in 0..igh_all.len() {
            let n = &igh_all.names[i];
            let is_pseudo_v = n.len() > 3 && n.as_bytes()[3] == b'V' && n.contains('(');
            if is_pseudo_v { continue; }
            seqs.push(igh_all.seqs[i].clone());
            rc_seqs.push(igh_all.rc_seqs.get(i).cloned().unwrap_or_default());
            names.push(n.clone());
            lengths.push(igh_all.lengths[i]);
        }
        eprintln!("{} refs after dropping non-functional V pseudogenes", names.len());
        Sequences { seqs, rc_seqs, names, lengths }
    };

    let windows = match bam::extract_junction_windows(bam_path, region, min_clip, window) {
        Ok(w) => w,
        Err(e) => { eprintln!("ERROR reading BAM: {}", e); return Vec::new(); }
    };
    eprintln!("{} junction windows from split reads (min_clip={}, window={})", windows.len(), min_clip, window);

    let dj_mode = mode == "dj";

    // dj-mode topology bounds: the padded J cluster, and the D region as the
    // gap between the 3' J end and the proximal-most functional V (D genes are
    // too short to map individually).
    let j_lo = gene_map.iter().filter(|(_, _, _, c)| *c == 'J').map(|(s, _, _, _)| *s).min();
    let j_hi = gene_map.iter().filter(|(_, _, _, c)| *c == 'J').map(|(_, e, _, _)| *e).max();
    let v_lo = gene_map.iter().filter(|(_, _, n, c)| *c == 'V' && !n.contains('(')).map(|(s, _, _, _)| *s).min();
    let j_cluster: Option<(usize, usize)> = match (j_lo, j_hi) { (Some(a), Some(b)) => Some((a.saturating_sub(2000), b + 2000)), _ => None };
    let d_region: Option<(usize, usize)> = match (j_hi, v_lo) { (Some(a), Some(b)) if b > a => Some((a, b)), _ => None };
    let in_j = |c: usize| j_cluster.map_or(false, |(lo, hi)| c >= lo && c <= hi);
    let in_d = |c: usize| d_region.map_or(false, |(lo, hi)| c >= lo && c <= hi);

    // Assign V/D/J per window and keep productive junctions, carrying the
    // clustering breakpoint:
    //   vj: complete V(D)J -- strong V and J; cluster on the breakpoint.
    //   dj: incomplete D-J -- strong J, no strong V, and the read must connect
    //       the J cluster to the D region (via SA partners, so it works
    //       whichever side mapped primary); cluster on the D-side coordinate.
    let mut candidates: Vec<(Vdj, usize)> = Vec::new();
    for w in &windows {
        let mut c = assign_vdj_best(&w.sequence, w.sequence.len(), &igh);
        // `sequence` stays in read orientation; assign_vdj_best tries both
        // strands without altering it.
        c.support = Some(ReadSupport::new(w.read_name.clone(), w.span.0, w.span.1, false));
        let key: Option<usize> = if dj_mode {
            if !(c.j >= 0 && c.j_aln.score > 50 && c.v_aln.score < 300) {
                None
            } else {
                // Coordinates of both junction ends: this read's breakpoint + SA partners.
                let coords: Vec<usize> = std::iter::once(w.breakpoint).chain(w.partners.iter().copied()).collect();
                let has_j = coords.iter().any(|&x| in_j(x));
                let d_side = coords.iter().copied().find(|&x| in_d(x));
                match (has_j, d_side) { (true, Some(d)) => Some(d), _ => None }
            }
        } else if c.v >= 0 && c.j >= 0 && c.v_aln.score > 300 && c.j_aln.score > 50 {
            Some(w.breakpoint)
        } else {
            None
        };
        if let Some(k) = key {
            if verbose {
                eprintln!("  {}  key={}  V={} ({}) D={} J={} ({})",
                    w.name, k,
                    if c.v >= 0 { &igh.names[c.v as usize] } else { "?" }, c.v_aln.score,
                    if c.d >= 0 { &igh.names[c.d as usize] } else { "?" },
                    if c.j >= 0 { &igh.names[c.j as usize] } else { "?" }, c.j_aln.score);
            }
            candidates.push((c, k));
        }
    }
    eprintln!("{} candidate junction windows ({})", candidates.len(),
        if dj_mode { "D-J: J>50, no-V, J-cluster<->D-region" } else { "V>300 & J>50" });

    // Cluster on the genomic breakpoint (binned to ±BP_TOL): a clone's junction
    // is a single fixed breakpoint, shared by its reads despite clip jitter, and
    // comparable across samples.
    const BP_TOL: usize = 100;
    let mut clusters: Vec<Vec<(Vdj, usize)>> = Vec::new();
    for (c, bp) in &candidates {
        let mut found = false;
        for cl in clusters.iter_mut() {
            let cl_bp = cl[0].1;
            if bp.abs_diff(cl_bp) <= BP_TOL {
                cl.push((c.clone(), *bp));
                found = true;
                break;
            }
        }
        if !found { clusters.push(vec![(c.clone(), *bp)]); }
    }
    clusters.sort_by(|a, b| b.len().cmp(&a.len()));

    let name_or = |idx: i32| -> &str { if idx >= 0 { &igh.names[idx as usize] } else { "?" } };
    let is_blacklisted = |bp: usize| -> bool { blacklist.iter().any(|&b| bp.abs_diff(b) <= BP_TOL) };

    // Anchor a breakpoint to a functional V region.
    //
    // IGH V genes sit in reverse orientation on chr14, so a V segment's 3' RSS --
    // the end that recombines with D/J -- is at the interval start, and a real
    // V(D)J breakpoint lands within a few bp of it.
    //
    // alleles of a gene share a locus and tie exactly, so it is
    // taken from the window consensus assignment instead.
    //
    // at duplicated loci: many V starts carry more than one gene
    // name within 50 bp (IGHV3-23/3-23D, IGHV2-5/2-70, IGHV3-30/3-NL1).
    // These are near-identical paralogs, so every gene at the locus is listed rather than arbitrarily picking one.
    let topo = !gene_map.is_empty();
    /// Strip an IMGT allele suffix: `IGHV3-11*02` -> `IGHV3-11`.
    fn gene_of(name: &str) -> &str {
        match name.find('*') { Some(i) => &name[..i], None => name }
    }
    // -> (distinct gene names at the locus, offset from the nearest V RSS)
    let functional_v_at = |bp: usize| -> Option<(Vec<&str>, usize)> {
        let mut best: Option<usize> = None;
        for (s, _e, name, class) in gene_map.iter() {
            if *class != 'V' || name.contains('(') { continue; }
            let d = bp.abs_diff(*s);
            if d <= rss_tol && best.map_or(true, |b| d < b) { best = Some(d); }
        }
        let off = best?;
        let mut genes: Vec<&str> = gene_map.iter()
            .filter(|(s, _e, name, class)| *class == 'V' && !name.contains('(') && bp.abs_diff(*s) <= rss_tol)
            .map(|(_, _, name, _)| gene_of(name))
            .collect();
        genes.sort_unstable();
        genes.dedup();
        Some((genes, off))
    };
    if dj_mode {
        match d_region {
            Some((lo, hi)) => eprintln!("D-J mode: D region = {}..{}", lo, hi),
            None => eprintln!("WARNING: dj mode needs --gene-map with V and J coords to define the D region"),
        }
    }

    let mut out: Vec<Candidate> = Vec::new();
    for cl in &clusters {
        if cl.len() < min_reads { continue; }
        // Members are within BP_TOL, so any one represents the cluster.
        let rep_bp = cl[0].1;
        let blacklisted = is_blacklisted(rep_bp);

        // Consensus from the window sequences, templated on the longest.
        let template = cl.iter().max_by_key(|(c, _)| c.amp_seq.len()).unwrap();
        let mut r = init_ref(&template.0.amp_seq);
        for (c, _) in cl {
            pileup_to_ref(&mut r, &c.amp_seq, 2, -4, 4, 1, true);
        }
        let cons = build_consensus(&mut r, 1, 0.8, false);
        let clone = assign_vdj_best(&cons, cons.len(), &igh);

        // vj mode splits the V call by source: the genome anchors the
        // breakpoint to an RSS and names the gene, the sequence supplies the
        // allele. A `v_concordant` mismatch is the paralog signature.
        let anchor = if dj_mode { None } else { functional_v_at(rep_bp) };
        let seq_call = name_or(clone.v);           // sequence-derived, with allele
        let seq_gene = gene_of(seq_call);
        let (accept, v_display, label): (bool, String, &str) = if dj_mode {
            let ok = in_d(rep_bp) && clone.j_aln.score > 50 && clone.v_aln.score < 300;
            (ok, "(D-J)".to_string(), if ok { "DJ-ok" } else { "has-V/weak-J: SKIP" })
        } else {
            match (&anchor, topo) {
                (Some((genes, _)), _) => (true, genes.join("/"), "VDJ-ok"),
                (None, false) => (true, seq_gene.to_string(), "no-genemap"),
                (None, true) => (false, seq_gene.to_string(), "no-V-RSS: SKIP"),
            }
        };
        let v_concordant = anchor.as_ref().map(|(genes, _)| genes.iter().any(|g| *g == seq_gene));

        eprintln!("------ clone: {} reads, bp={}, {} / {}  [{}]{}{} ------",
            cl.len(), rep_bp, v_display, name_or(clone.j), label,
            match &anchor { Some((_, off)) => format!(" rss+{}", off), None => String::new() },
            if blacklisted { " [blacklisted]" } else { "" });

        if blacklisted || !accept { continue; }

        let genes_json = match &anchor {
            Some((genes, _)) => genes.iter().map(|g| format!("\"{}\"", g)).collect::<Vec<_>>().join(", "),
            None => String::new(),
        };
        let rss_json = match &anchor { Some((_, off)) => off.to_string(), None => "null".to_string() };
        let conc_json = match v_concordant { Some(b) => b.to_string(), None => "null".to_string() };

        let mut reads = Vec::new();
        for (c, _) in cl {
            if let Some(sup) = &c.support { reads.push(sup.clone()); }
        }

        out.push(Candidate {
            class: if dj_mode { CloneClass::Dj } else { CloneClass::Vj },
            consensus: cons.clone(),
            raw_consensus: cons.clone(),
            v: v_display,
            d: name_or(clone.d).to_string(),
            j: name_or(clone.j).to_string(),
            v_score: clone.v_aln.score,
            d_score: clone.d_aln.score,
            j_score: clone.j_aln.score,
            n_reads: cl.len() as u32,
            reads,
            extra: vec![
                ("breakpoint".into(), rep_bp.to_string()),
                ("V_locus_genes".into(), format!("[{}]", genes_json)),
                ("V_rss_offset".into(), rss_json),
                ("V_allele".into(), format!("\"{}\"", seq_call)),
                ("V_concordant".into(), conc_json),
                ("V_window_assign".into(), format!("\"{}\"", seq_call)),
            ],
        });
    }
    out
}

/// Parse the gene coordinate TSV into (start, end, name, class) per IGH gene.
pub fn load_gene_map(path: &str) -> Vec<(usize, usize, String, char)> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 4 { return None; }
            let s = f[1].parse::<usize>().ok()?;
            let e = f[2].parse::<usize>().ok()?;
            let c = f[3].chars().next().unwrap_or('?');
            Some((s, e, f[0].to_string(), c))
        })
        .collect()
}
