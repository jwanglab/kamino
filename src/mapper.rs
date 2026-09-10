//! Bridge from rammap's `Mapping` to kamino's `PafRecord`.
//!
//! `find` bins per-read identity by walking a `cs` string against each clone's
//! V/D/J breakpoints. That logic is format-agnostic and already correct, so
//! rather than reimplement it against structured CIGARs we hand rammap's
//! alignments over in exactly the shape `process_paf_record` already expects.
//! The only requirement is that `cs` was requested — see [`map_opts_with_cs`].

use rammap::{MapOpts, Mapping, Strand};

use crate::paf::PafRecord;

/// Per-call options requesting a `cs` tag, which `find` requires.
pub fn map_opts_with_cs() -> MapOpts {
    MapOpts { cs: Some(true), md: None }
}

/// Convert one rammap [`Mapping`] into the [`PafRecord`] shape
/// `process_paf_record` consumes.
///
/// `cs` must have been requested via [`map_opts_with_cs`]; without it the record
/// is skipped downstream exactly as a `--cs`-less PAF line would be.
pub fn mapping_to_paf(m: &Mapping, query_name: &str, query_len: usize) -> PafRecord {
    PafRecord {
        qn: query_name.to_string(),
        ql: query_len as u32,
        qs: m.query_start as u32,
        qe: m.query_end as u32,
        rev: matches!(m.strand, Strand::Reverse),
        tn: m.target_name.to_string(),
        tl: m.target_len as u32,
        ts: m.target_start as u32,
        te: m.target_end as u32,
        ml: m.matches as u32,
        bl: m.block_len as u32,
        mq: m.mapq.clamp(0, 255) as u8,
        cigar: m.cigar.clone(),
        cs: m.cs.clone(),
    }
}
