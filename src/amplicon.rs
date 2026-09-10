//! Primer-anchored amplicon extraction, shared by the extract phase and `clone`.

use crate::align::AlnResult;
use crate::seq::{reverse_complement, Sequences};
use crate::vdj::do_align;

pub const MIN_FW_PRIMER_ALN_ACC: f32 = 0.9;
pub const MIN_FW_PRIMER_ALN_LEN: u32 = 15;
pub const MIN_RV_PRIMER_ALN_ACC: f32 = 0.9;
pub const MIN_RV_PRIMER_ALN_LEN: u32 = 10;

pub struct Amplicon {
    pub seq: Option<Vec<u8>>,
    pub barcode: i32, // -1 = barcode required but not found, 0+ = barcode index
}

/// Check that primer names encode their orientation, and explain it if not.
///
/// [`extract_amplicon`] reads a primer's orientation off the first character of
/// its name: `F...` is forward, `R...` is reverse, everything else is ignored.
///
/// Returns `true` when at least one primer of each orientation is usable.
pub fn validate_primer_names(pr: &Sequences, path: &str) -> bool {
    let fw = pr.names.iter().filter(|n| n.starts_with('F')).count();
    let rv = pr.names.iter().filter(|n| n.starts_with('R')).count();
    let unusable: Vec<&str> = pr
        .names
        .iter()
        .filter(|n| !n.starts_with('F') && !n.starts_with('R'))
        .map(|n| n.as_str())
        .collect();

    if fw > 0 && rv > 0 {
        if !unusable.is_empty() {
            eprintln!(
                "WARNING: {} primer(s) in '{}' have no F/R orientation prefix and will be \
                 ignored: {}",
                unusable.len(),
                path,
                unusable.join(", ")
            );
        }
        return true;
    }

    eprintln!("ERROR: no usable primer pair in '{}'.", path);
    eprintln!(
        "  Orientation comes from the first character of each primer name: a name starting \
         with 'F' is a forward primer, 'R' is reverse. Found {} forward and {} reverse.",
        fw, rv
    );
    if !unusable.is_empty() {
        let shown: Vec<&str> = unusable.iter().copied().take(3).collect();
        eprintln!(
            "  {} primer(s) match neither, e.g. {}{}",
            unusable.len(),
            shown.join(", "),
            if unusable.len() > shown.len() { ", ..." } else { "" }
        );
        eprintln!("  Prefix the V primers with 'F_' and the J primers with 'R_' (see kamino/primers.fa).");
    }
    false
}

pub fn extract_amplicon(s: &[u8], l: usize, bc: Option<&Sequences>, pr: &Sequences, min_fw_score: i32, min_rv_score: i32, min_bc_score: i32) -> Amplicon {
    let mut amp = Amplicon { seq: None, barcode: 0 };

    if let Some(bc) = bc {
        let bc_margin = 80usize;
        if l < bc_margin * 2 {
            return amp;
        }
        let mut best_fwbc = -1i32;
        let mut best_fwbc_score = 0i32;
        let mut best_rvbc = -1i32;
        let mut best_rvbc_score = 0i32;

        for i in 0..bc.len() {
            let bc_aln = do_align(&bc.seqs[i], bc.lengths[i], s, bc_margin, 2, -4, 4, 1);
            if bc_aln.score >= min_bc_score {
                if bc_aln.score > best_fwbc_score {
                    best_fwbc_score = bc_aln.score;
                    best_fwbc = i as i32;
                }
                let rv_aln = do_align(&bc.rc_seqs[i], bc.lengths[i], &s[l - bc_margin..], bc_margin, 2, -4, 4, 1);
                if rv_aln.score >= min_bc_score && rv_aln.score > best_rvbc_score {
                    best_rvbc_score = rv_aln.score;
                    best_rvbc = i as i32;
                }
            }
        }

        if best_fwbc == best_rvbc && best_fwbc_score >= min_bc_score && best_rvbc_score >= min_bc_score {
            amp.barcode = best_fwbc;
        } else {
            amp.barcode = -1;
        }
    }

    let mut best_fw = -1i32;
    let mut best_fw_score = 0i32;
    let mut best_fw_aln = AlnResult::default();
    let mut best_rv = -1i32;
    let mut best_rv_score = 0i32;
    let mut best_rv_aln = AlnResult::default();

    for orientation in 0..=1 {
        for i in 0..pr.len() {
            let name = &pr.names[i];
            if name.starts_with('F') {
                let prseq = if orientation == 1 { &pr.seqs[i] } else { &pr.rc_seqs[i] };
                let fw_aln = do_align(prseq, pr.lengths[i], s, l, 2, -4, 4, 1);
                if best_fw == -1
                    || (fw_aln.score > best_fw_score && best_fw_score < min_fw_score)
                    || (fw_aln.score >= min_fw_score
                        && ((orientation == 1 && fw_aln.tb < best_fw_aln.tb)
                            || (orientation == 0 && fw_aln.te > best_fw_aln.te)))
                {
                    best_fw_score = fw_aln.score;
                    best_fw = i as i32;
                    best_fw_aln = fw_aln;
                }
            } else if name.starts_with('R') {
                let prseq = if orientation == 0 { &pr.seqs[i] } else { &pr.rc_seqs[i] };
                let rv_aln = do_align(prseq, pr.lengths[i], s, l, 2, -4, 4, 1);
                if best_rv == -1
                    || (rv_aln.score > best_rv_score && best_rv_score < min_rv_score)
                    || (rv_aln.score >= min_rv_score
                        && ((orientation == 1 && rv_aln.te > best_rv_aln.te)
                            || (orientation == 0 && rv_aln.tb > best_rv_aln.tb)))
                {
                    best_rv_score = rv_aln.score;
                    best_rv = i as i32;
                    best_rv_aln = rv_aln;
                }
            }
        }
    }

    if best_fw_score >= min_fw_score && best_rv_score >= min_rv_score {
        let start = best_fw_aln.tb.min(best_rv_aln.tb) as usize;
        let end = best_fw_aln.te.max(best_rv_aln.te) as usize;
        let template_len = end - start + 1;

        if template_len > 0 && start + template_len <= l {
            let mut read_template = s[start..start + template_len].to_vec();
            if best_rv_aln.tb < best_fw_aln.tb {
                read_template = reverse_complement(&read_template);
            }
            amp.seq = Some(read_template);
        }
    }
    amp
}
