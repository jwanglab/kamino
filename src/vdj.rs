//! V/D/J segment assignment against the IGH germline reference.

use std::io::Write;

use crate::align::{build_score_matrix, encode_seq, sw_align, AlnResult, QueryProfile};
use crate::reads::ReadSupport;
use crate::seq::{reverse_complement, Sequences};

#[derive(Clone)]
pub struct Vdj {
    /// Which read and sub-range produced this call; `None` when derived from a
    /// consensus rather than a read.
    pub support: Option<ReadSupport>,
    pub v: i32,
    pub d: i32,
    pub j: i32,
    pub v_aln: AlnResult,
    pub d_aln: AlnResult,
    pub j_aln: AlnResult,
    pub amp_seq: Vec<u8>,
}

#[derive(Clone)]
pub struct AlnAcc {
    pub qs: u32,
    pub qe: u32,
    #[allow(dead_code)]
    pub ql: u32,
    #[allow(dead_code)]
    pub ts: u32,
    #[allow(dead_code)]
    pub te: u32,
    pub m: u32,
    pub a: u32,
    pub rv: bool,
}

/// Pre-encoded sequences + scoring matrix for repeated alignment calls.
pub struct AlignContext {
    pub mat: [i8; 25],
    pub gapo: i32,
    pub gape: i32,
}

impl AlignContext {
    pub fn new(sc_mch: i32, sc_mis: i32, gapo: i32, gape: i32) -> Self {
        Self { mat: build_score_matrix(sc_mch as i8, sc_mis as i8), gapo, gape }
    }
    /// Align pre-encoded sequences (avoids re-encoding).
    pub fn align_encoded(&self, q: &[u8], t: &[u8]) -> AlnResult {
        sw_align(q, t, 5, &self.mat, self.gapo, self.gape)
    }
}

pub fn do_align(qseq: &[u8], ql: usize, tseq: &[u8], tl: usize, sc_mch: i32, sc_mis: i32, gapo: i32, gape: i32) -> AlnResult {
    let mat = build_score_matrix(sc_mch as i8, sc_mis as i8);
    let q = encode_seq(&qseq[..ql]);
    let t = encode_seq(&tseq[..tl]);
    sw_align(&q, &t, 5, &mat, gapo, gape)
}

pub fn aln_cigar(qseq: &[u8], qstart: usize, qend: usize, tseq: &[u8], tstart: usize, tend: usize, _print: bool) -> AlnAcc {
    // A failed alignment leaves its coordinates at -1, and every caller passes
    // them through as `aln.qb as usize`, which arrives here as usize::MAX. The
    // gene-index checks callers make (`v >= 0`) say nothing about whether the
    // coordinates are usable, so guard here instead of at four call sites.
    if qstart > qend || tstart > tend || qend >= qseq.len() || tend >= tseq.len() {
        return AlnAcc { qs: 0, qe: 0, ql: 0, ts: 0, te: 0, m: 0, a: 0, rv: false };
    }
    let q = &qseq[qstart..=qend];
    let t = &tseq[tstart..=tend];

    let mat = build_score_matrix(4, -4);
    let qe = encode_seq(q);
    let te = encode_seq(t);
    let (_score, cigar) = crate::align::ksw_global(&qe, &te, 5, &mat, 4, 1, 1000);

    let mut aln_length: u32 = 0;
    for &c in &cigar {
        aln_length += c >> 4;
    }

    let mut diff: u32 = 0;
    let mut qpos: usize = 0;
    let mut tpos: usize = 0;
    for &c in &cigar {
        let op = c & 0xf;
        let len = (c >> 4) as usize;
        if op == 0 {
            for _ in 0..len {
                if q[qpos] != t[tpos] {
                    diff += 1;
                }
                qpos += 1;
                tpos += 1;
            }
        } else if op == 1 {
            qpos += len;
            diff += len as u32;
        } else {
            tpos += len;
            diff += len as u32;
        }
    }

    AlnAcc {
        qs: qstart as u32,
        qe: qend as u32,
        ql: qseq.len() as u32,
        ts: tstart as u32,
        te: tend as u32,
        m: aln_length - diff,
        a: aln_length,
        rv: false,
    }
}

/// Top-scoring V, D and J for an already-oriented sequence. No strand handling;
/// callers use [`assign_vdj_best`].
pub fn assign_vdj_oriented(seq: &[u8], igh: &Sequences) -> Vdj {
    let l = seq.len();
    let mat = build_score_matrix(2, -4);

    // Profile the query once, forward-score every reference, then recover full
    // coordinates for the three winners only.
    let q_enc = encode_seq(seq);
    let mut prof = QueryProfile::new(&q_enc, &mat);

    let (mut bv, mut bvs) = (-1i32, i32::MIN);
    let (mut bd, mut bds) = (-1i32, i32::MIN);
    let (mut bj, mut bjs) = (-1i32, i32::MIN);
    for j in 0..igh.len() {
        let name = &igh.names[j];
        if name.len() <= 3 { continue; }
        let t_enc = encode_seq(&igh.seqs[j]);
        let s = prof.score(&t_enc, 4, 1);
        match name.as_bytes()[3] {
            b'V' => if bv == -1 || s > bvs { bv = j as i32; bvs = s; },
            b'D' => if bd == -1 || s > bds { bd = j as i32; bds = s; },
            b'J' => if bj == -1 || s > bjs { bj = j as i32; bjs = s; },
            _ => {}
        }
    }

    let mut best = Vdj {
        support: None,
        v: bv, d: bd, j: bj,
        v_aln: AlnResult::default(),
        d_aln: AlnResult::default(),
        j_aln: AlnResult::default(),
        amp_seq: seq.to_vec(),
    };
    if bv >= 0 { best.v_aln = do_align(seq, l, &igh.seqs[bv as usize], igh.lengths[bv as usize], 2, -4, 4, 1); }
    if bd >= 0 { best.d_aln = do_align(seq, l, &igh.seqs[bd as usize], igh.lengths[bd as usize], 2, -4, 4, 1); }
    if bj >= 0 { best.j_aln = do_align(seq, l, &igh.seqs[bj as usize], igh.lengths[bj as usize], 2, -4, 4, 1); }

    best
}

/// Assign V/D/J on both strands, keeping the higher combined V+D+J score (ties
/// to forward). A rearrangement lies on one strand but may be sequenced on
/// either, and a forward-only alignment scores the reverse as noise. `amp_seq`
/// comes back in the winning orientation.
pub fn assign_vdj_best(s: &[u8], l: usize, igh: &Sequences) -> Vdj {
    let fwd = assign_vdj_oriented(&s[..l], igh);
    let rc = reverse_complement(&s[..l]);
    let rev = assign_vdj_oriented(&rc, igh);
    let fwd_total = fwd.v_aln.score + fwd.d_aln.score + fwd.j_aln.score;
    let rev_total = rev.v_aln.score + rev.d_aln.score + rev.j_aln.score;
    if rev_total > fwd_total { rev } else { fwd }
}

/// Check that an IGH reference names its genes so the class is readable, and
/// explain it if not.
///
/// [`assign_vdj_oriented`] takes a reference's gene class from the fourth
/// character of its name, which assumes the `IGHV3-74*01` form. An IMGT genedb
/// FASTA leads with an accession (`J00220|IGHV3-74*01|Homo sapiens|F|...`), so
/// every reference falls through the match, V/D/J stay -1, and callers that
/// require all three report nothing -- with no indication why.
///
/// Returns `true` when at least one V, one D and one J gene are classifiable.
pub fn validate_igh_reference(igh: &Sequences, path: &str) -> bool {
    let (mut v, mut d, mut j) = (0usize, 0usize, 0usize);
    for name in &igh.names {
        if name.len() <= 3 {
            continue;
        }
        match name.as_bytes()[3] {
            b'V' => v += 1,
            b'D' => d += 1,
            b'J' => j += 1,
            _ => {}
        }
    }
    if v > 0 && d > 0 && j > 0 {
        return true;
    }

    eprintln!("ERROR: '{}' is not usable as an IGH reference.", path);
    eprintln!(
        "  Gene class is read from the fourth character of each name, so names must look like \
         IGHV3-74*01. Found {} V, {} D and {} J gene(s) among {} sequence(s).",
        v,
        d,
        j,
        igh.len()
    );
    if let Some(example) = igh.names.iter().find(|n| n.len() > 3) {
        eprintln!("  First name is '{}'.", example);
        if example.contains('|') {
            eprintln!(
                "  That looks like an IMGT genedb header, which leads with the accession. \
                 Use assets/igh_ref.fa, or strip the header down to the gene name."
            );
        }
    }
    false
}

pub fn assign_vdj(s: &[u8], l: usize, igh: &Sequences) -> Vdj {
    let best = assign_vdj_best(s, l, igh);

    let stderr = std::io::stderr();
    let mut err = stderr.lock();
    if best.v >= 0 && best.d >= 0 && best.j >= 0 {
        let _ = writeln!(err, "V: {} (score: {})", igh.names[best.v as usize], best.v_aln.score);
        let _ = writeln!(err, "D: {} (score: {})", igh.names[best.d as usize], best.d_aln.score);
        let _ = writeln!(err, "J: {} (score: {})", igh.names[best.j as usize], best.j_aln.score);
    }

    best
}

pub fn chunk_multialign(qseq: &[u8], ql: usize, tseq: &[u8], tl: usize, sc_mch: i32, sc_mis: i32, gapo: i32, gape: i32, delta: usize) -> Vec<AlnResult> {
    let mut alns = Vec::new();
    let step = if delta > tl { delta - tl } else { 1 };
    let mut i = 0;
    while i < ql {
        let chunk_len = if i + delta < ql { delta } else { ql - i };
        let mut a = do_align(&qseq[i..], chunk_len, tseq, tl, sc_mch, sc_mis, gapo, gape);
        a.qb += i as i32;
        a.qe += i as i32;
        alns.push(a);
        i += step;
    }
    alns
}

pub fn gene_name(idx: i32, igh: &Sequences) -> String {
    if idx >= 0 { igh.names[idx as usize].clone() } else { "?".to_string() }
}
