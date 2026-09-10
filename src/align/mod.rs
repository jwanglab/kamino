//! Pairwise alignment: a thin adapter over the SIMD DP kernels in
//! `rammap-core` (imported as `rammap`), plus [`QueryProfile`] for batching one
//! query against many references.
//!
//! ## Conventions
//! - Sequences are nt4-encoded (A=0, C=1, G=2, T=3, N=4); see [`encode_seq`].
//! - [`AlnResult`] coordinates are 0-based and **inclusive** (`qb..=qe`).
//! - CIGAR from [`ksw_global`] is packed `len<<4 | op` (op 0=M, 1=I, 2=D).

use rammap::align::dp;
use rammap::align::dp::{DpResult, EXTENSION_ONLY, REV_CIGAR};

/// Result of a Smith-Waterman local alignment.
///
/// Coordinates are 0-based and **inclusive** on both ends (`qb..=qe`, `tb..=te`)
/// A "no alignment" result is the [`Default`] (`score = 0`, all coords `-1`).
#[derive(Debug, Clone, Copy)]
pub struct AlnResult {
    pub score: i32,
    pub qb: i32,
    pub qe: i32,
    pub tb: i32,
    pub te: i32,
}

impl Default for AlnResult {
    fn default() -> Self {
        AlnResult { score: 0, qb: -1, qe: -1, tb: -1, te: -1 }
    }
}

/// Encode an ASCII DNA sequence to nt4 (A/a=0, C/c=1, G/g=2, T/t=3, else=4).
#[inline]
pub fn encode_seq(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&b| encode_nt4_byte(b)).collect()
}

#[inline]
fn encode_nt4_byte(b: u8) -> u8 {
    match b { b'A' | b'a' => 0, b'C' | b'c' => 1, b'G' | b'g' => 2, b'T' | b't' => 3, _ => 4 }
}

/// Build a flat 5x5 (ACGTN) scoring matrix, kamino's historical signature.
///
/// Diagonal = `sc_match`, off-diagonal = `-|sc_mismatch|`, N row/column = 0.
/// Retained because call sites construct this and pass it to [`sw_align`] /
/// [`ksw_global`]; those adapters read `mat[0]`/`mat[1]` back out via
/// [`scoring_matrix_from`] (which rebuilds with rammap's N=-1 semantics so DP
/// scores match the engine exactly).
pub fn build_score_matrix(sc_match: i8, sc_mismatch: i8) -> [i8; 25] {
    let a = sc_match;
    let b = if sc_mismatch < 0 { sc_mismatch } else { -sc_mismatch };
    [
        a, b, b, b, 0,
        b, a, b, b, 0,
        b, b, a, b, 0,
        b, b, b, a, 0,
        0, 0, 0, 0, 0,
    ]
}

/// Build the 5x5 nt4 scoring matrix the DP kernels expect (as in
/// rammap). `match` on the diagonal, `-mismatch` off-diagonal, and `-1` for any
/// pairing involving N (ambiguity penalty).
fn build_scoring_matrix(a: i32, b: i32) -> [i8; 25] {
    let mut mat = [0i8; 25];
    let ambi = -1i8;
    for i in 0..4 {
        for j in 0..4 {
            mat[i * 5 + j] = if i == j { a as i8 } else { -(b as i8) };
        }
        mat[i * 5 + 4] = ambi;
    }
    for j in 0..5 {
        mat[4 * 5 + j] = ambi;
    }
    mat
}

/// Rebuild the engine's scoring matrix from a kamino `[i8;25]` (reads `mat[0]`
/// as match, `mat[1]` as the negative mismatch). Ensures DP scoring is
/// identical regardless of how the caller built `mat`.
#[inline]
fn scoring_matrix_from(mat: &[i8]) -> [i8; 25] {
    build_scoring_matrix(mat[0] as i32, -(mat[1] as i32))
}

/// Walk a packed CIGAR, returning (query_len_consumed, target_len_consumed).
fn cigar_consumed(cigar: &[u32]) -> (usize, usize) {
    let mut q = 0usize;
    let mut t = 0usize;
    for &c in cigar {
        let len = (c >> 4) as usize;
        match c & 0xf {
            0 => { q += len; t += len; } // M
            1 => { q += len; }            // I
            2 => { t += len; }            // D
            _ => {}
        }
    }
    (q, t)
}

/// Smith-Waterman local alignment (best-scoring local region).
///
/// Two-phase, mirroring rammap's `dp_local`:
/// 1. Forward striped SIMD pass → score + end positions (`qe`, `te`).
/// 2. Reverse extension on the reversed prefixes → start positions (`qb`, `tb`).
///
/// `m` (alphabet size) is accepted for signature compatibility but ignored
/// (the engine uses nt4, m=5). A non-positive score returns [`AlnResult::default`].
pub fn sw_align(query: &[u8], target: &[u8], _m: usize, mat: &[i8], gapo: i32, gape: i32) -> AlnResult {
    if query.is_empty() || target.is_empty() {
        return AlnResult::default();
    }
    let sm = scoring_matrix_from(mat);

    // Phase 1: forward Smith-Waterman → score, query end, target end.
    let mut qp = dp::lightweight_profile_init(query.len() as i32, query, 5, &sm);
    let (score, q_end, t_end) = dp::lightweight_align_i16(&mut qp, target.len() as i32, target, gapo, gape);
    if score <= 0 || q_end < 0 || t_end < 0 {
        return AlnResult::default();
    }
    let qe = q_end as usize + 1; // exclusive
    let te = t_end as usize + 1; // exclusive

    // Phase 2: reverse extension on reversed prefixes → start coordinates.
    let q_rev: Vec<u8> = query[..qe].iter().rev().copied().collect();
    let t_rev: Vec<u8> = target[..te].iter().rev().copied().collect();
    let mut ez = DpResult::default();
    dp::extend_single_affine(
        &q_rev, &t_rev, 5, &sm,
        gapo as i8, gape as i8,
        -1, score, 0,
        EXTENSION_ONLY | REV_CIGAR,
        &mut ez,
    );
    let (cig_qlen, cig_tlen) = cigar_consumed(&ez.cigar);

    AlnResult {
        score,
        qb: (qe - cig_qlen) as i32,
        qe: qe as i32 - 1,
        tb: (te - cig_tlen) as i32,
        te: te as i32 - 1,
    }
}

/// Append a CIGAR operation, merging with the last entry if the op matches.
/// CIGAR encoding: `len << 4 | op` (op: 0=M, 1=I, 2=D).
#[allow(dead_code)]
pub fn push_cigar(cigar: &mut Vec<u32>, op: u32, len: u32) {
    if let Some(last) = cigar.last_mut() {
        if (*last & 0xf) == op {
            *last += len << 4;
            return;
        }
    }
    cigar.push((len << 4) | op);
}

/// Banded global (Needleman-Wunsch) alignment with affine gaps and CIGAR
/// traceback. Returns `(score, cigar)` with `cigar` packed `len<<4 | op`.
/// `m` is ignored (nt4); `w` is the band width (`-1` = full matrix).
pub fn ksw_global(
    query: &[u8],
    target: &[u8],
    _m: usize,
    mat: &[i8],
    gapo: i32,
    gape: i32,
    w: i32,
) -> (i32, Vec<u32>) {
    if query.is_empty() && target.is_empty() {
        return (0, Vec::new());
    }
    let sm = scoring_matrix_from(mat);
    let mut ez = DpResult::default();
    dp::global_align(query, target, 5, &sm, gapo, gape, w, &mut ez);
    (ez.score, ez.cigar) // already packed len<<4 | op
}

/// Score-only banded global alignment (CIGAR discarded).
pub fn ksw_global_score_only(
    query: &[u8],
    target: &[u8],
    _m: usize,
    mat: &[i8],
    gapo: i32,
    gape: i32,
    w: i32,
) -> i32 {
    if query.is_empty() && target.is_empty() {
        return 0;
    }
    let sm = scoring_matrix_from(mat);
    let mut ez = DpResult::default();
    dp::global_align(query, target, 5, &sm, gapo, gape, w, &mut ez);
    ez.score
}

// ---------------------------------------------------------------------------
// Batched local-alignment scoring (hot-path specialization)
// ---------------------------------------------------------------------------

/// A query whose striped SIMD profile is built once and reused across many
/// targets — for the per-amplicon V/D/J sweep, where one amplicon (query) is
/// scored against every IGH reference (targets). Reusing the profile and its
/// working buffers removes per-reference profile init/allocation, the dominant
/// cost of the sweep.
///
/// Use [`QueryProfile::score`] to get score + end positions for each reference
/// (a cheap forward-only pass), then call [`sw_align`] only for the few winning
/// references to recover full start/end coordinates — the forward score is
/// identical to [`sw_align`]'s, so winner selection is unchanged.
pub struct QueryProfile {
    qp: dp::LightweightProfile,
    sm: [i8; 25],
}

impl QueryProfile {
    /// Build a reusable profile for `query` under the scoring implied by `mat`.
    pub fn new(query: &[u8], mat: &[i8]) -> Self {
        let sm = scoring_matrix_from(mat);
        let qp = dp::lightweight_profile_init(query.len() as i32, query, 5, &sm);
        QueryProfile { qp, sm }
    }

    /// Forward Smith-Waterman score of the profiled query against `target`.
    /// Returns the alignment score only (end positions are computed internally
    /// but not needed for winner selection).
    #[inline]
    pub fn score(&mut self, target: &[u8], gapo: i32, gape: i32) -> i32 {
        if target.is_empty() {
            return 0;
        }
        let (score, _qe, _te) = dp::lightweight_align_i16(&mut self.qp, target.len() as i32, target, gapo, gape);
        score
    }

    /// The scoring matrix this profile was built with (for a follow-up
    /// [`sw_align`] on the winning reference).
    #[inline]
    pub fn matrix(&self) -> &[i8; 25] {
        &self.sm
    }
}
