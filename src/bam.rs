//! BAM region extraction using noodles.

use std::io;
use noodles::bam;
use noodles::core::Region;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};

/// A read extracted from a BAM file.
pub struct BamRead {
    pub name: String,
    pub sequence: Vec<u8>,
}

use crate::assembly::{self, Assembly, CHR14_ALIASES};

/// Chromosome 14 contigs in a BAM header as `(name, length)`, in header order.
fn chr14_candidates(header: &noodles::sam::Header) -> Vec<(String, u64)> {
    header
        .reference_sequences()
        .iter()
        .map(|(k, v)| (k.to_string(), v.length().get() as u64))
        .collect()
}

/// Identify the assembly a BAM is aligned to from its chr14 contig length.
///
/// Returns `Ok(None)` when `region_str` is not `"auto"`: the user chose the
/// window themselves, so no assembly is inferred.
pub fn resolve_assembly(bam_path: &str, region_str: &str) -> io::Result<Option<Assembly>> {
    if region_str != "auto" {
        return Ok(None);
    }
    let mut reader = bam::io::indexed_reader::Builder::default().build_from_path(bam_path)?;
    let header = reader.read_header()?;
    let contigs = chr14_candidates(&header);
    assembly::resolve_igh(contigs.iter().map(|(n, l)| (n.as_str(), *l)))
        .map(|(_, asm)| Some(asm))
        .map_err(|e| io::Error::new(io::ErrorKind::NotFound, e))
}

/// Resolve the IGH region for a BAM file.
///
/// If `region_str` is `"auto"`, finds chromosome 14 in the BAM header,
/// identifies the assembly (T2T-CHM13v2.0 or GRCh38) from its length, and
/// returns that assembly's IGH window. Otherwise parses `region_str` directly.
fn resolve_region(header: &noodles::sam::Header, region_str: &str) -> io::Result<Region> {
    if region_str == "auto" {
        let contigs = chr14_candidates(header);
        let (contig, asm) = assembly::resolve_igh(contigs.iter().map(|(n, l)| (n.as_str(), *l)))
            .map_err(|e| io::Error::new(io::ErrorKind::NotFound, e))?;
        let (lo, hi) = asm.igh_window();
        let region_auto = format!("{}:{}-{}", contig, lo, hi);
        eprintln!("Detected {} from the BAM header; IGH region: {}", asm.name(), region_auto);
        region_auto.parse().map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("Failed to parse region: {}", e))
        })
    } else {
        region_str.parse().map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("Invalid region '{}': {}", region_str, e))
        })
    }
}

/// Extract all primary reads overlapping a region from an indexed BAM file.
///
/// If `region_str` is `"auto"`, the IGH locus is detected automatically from
/// the BAM header: chromosome 14 is found by name and the assembly by its length.
///
/// Requires a `.bai` index alongside the BAM.
/// Deduplicates by read name (a read may have multiple primary records).
pub fn extract_reads_from_bam(bam_path: &str, region_str: &str) -> io::Result<Vec<BamRead>> {
    let mut reader = bam::io::indexed_reader::Builder::default()
        .build_from_path(bam_path)?;

    let header = reader.read_header()?;
    let region = resolve_region(&header, region_str)?;

    let mut reads = Vec::new();
    let mut seen = std::collections::HashSet::new();

    let query = reader.query(&header, &region)?;
    for result in query.records() {
        let record = result?;

        let flags = record.flags();
        // Skip secondary (0x100) and supplementary (0x800)
        if (flags.bits() & 0x900) != 0 {
            continue;
        }

        let sequence: Vec<u8> = record.sequence().iter().collect();
        if sequence.len() < 100 {
            continue;
        }

        let name = record
            .name()
            .map(|n| n.to_string())
            .unwrap_or_else(|| "unnamed".to_string());

        if !seen.insert(name.clone()) {
            continue; // deduplicate
        }

        reads.push(BamRead { name, sequence });
    }

    Ok(reads)
}

/// A window of read sequence straddling a candidate rearrangement breakpoint.
pub struct JunctionWindow {
    /// `<read name>:<breakpoint read-position>`
    pub name: String,
    /// Read bases spanning the breakpoint (`window` bp on each side). For a
    /// V(D)J junction read this holds V-end ... N/D ... J-start adjacently —
    /// the clonal signature — regardless of strand.
    pub sequence: Vec<u8>,
    /// Genomic coordinate (0-based) of the clip boundary on the reference — the
    /// breakpoint on this read's mapped side. A true clone's breakpoint is
    /// sample-specific; recurrent breakpoints across samples are artifacts.
    pub breakpoint: usize,
    /// Read name without the `:breakpoint` suffix carried by `name`, so a read
    /// contributing two windows is still counted as one read.
    pub read_name: String,
    /// Half-open `[start, end)` range of the read that `sequence` was taken
    /// from. Retained so a later consensus rebuild can recover the exact bases
    /// this window contributed.
    pub span: (usize, usize),
    /// Genomic start coordinates (0-based) of this read's supplementary (SA)
    /// segments on chr14 — the *other* side(s) of the junction. Lets the caller
    /// see both ends (e.g. J cluster + D region for an incomplete D-J read) even
    /// when the primary maps the long side.
    pub partners: Vec<usize>,
}

/// Parse chr14 supplementary-segment start coordinates (0-based) from an `SA`
/// tag value. SA format: `rname,pos,strand,CIGAR,mapQ,NM;...` (one entry per
/// supplementary alignment). Only entries on a chr14 alias are kept.
fn parse_sa_partners(sa: &str) -> Vec<usize> {
    let mut out = Vec::new();
    for entry in sa.split(';') {
        let mut it = entry.split(',');
        let rname = match it.next() { Some(r) if !r.is_empty() => r, _ => continue };
        if !CHR14_ALIASES.contains(&rname) { continue; }
        if let Some(Ok(pos)) = it.next().map(|p| p.parse::<usize>()) {
            if pos > 0 { out.push(pos - 1); }
        }
    }
    out
}

/// Extract junction-spanning windows from split (soft-clipped) reads.
///
/// A V(D)J rearrangement joins a distal V to J across a large genomic deletion,
/// so a read crossing it aligns in pieces: one segment maps, the other is
/// soft-clipped. That boundary is the junction in *read* coordinates, so a
/// window of `window` bp either side of it captures the rearrangement -- the
/// clipped side supplying one gene, the mapped side the other. Strand does not
/// matter; V/D/J assignment tries both orientations.
///
/// Only primary alignments are used (their `SEQ` is the full read, soft clips
/// included). Hard-clipped supplementary records are skipped.
pub fn extract_junction_windows(
    bam_path: &str,
    region_str: &str,
    min_clip: usize,
    window: usize,
) -> io::Result<Vec<JunctionWindow>> {
    let mut reader = bam::io::indexed_reader::Builder::default().build_from_path(bam_path)?;
    let header = reader.read_header()?;
    let region = resolve_region(&header, region_str)?;

    let mut out = Vec::new();
    let query = reader.query(&header, &region)?;
    for result in query.records() {
        let record = result?;
        // Primary only (skip secondary 0x100 + supplementary 0x800): primary SEQ
        // is the full read with soft clips retained.
        if (record.flags().bits() & 0x900) != 0 {
            continue;
        }
        let seq: Vec<u8> = record.sequence().iter().collect();
        if seq.len() < 200 {
            continue;
        }

        // Parse CIGAR: leading/trailing soft clips and query-consumed span.
        let mut ops: Vec<(Kind, usize)> = Vec::new();
        for op in record.cigar().iter() {
            let op = op?;
            ops.push((op.kind(), op.len()));
        }
        if ops.is_empty() {
            continue;
        }
        let lead = match ops.first() {
            Some((Kind::SoftClip, l)) => *l,
            _ => 0,
        };
        let trail = match ops.last() {
            Some((Kind::SoftClip, l)) => *l,
            _ => 0,
        };
        // Query-consuming ops between the clips (read length the mapping covers).
        let qspan: usize = ops
            .iter()
            .filter(|(k, _)| matches!(k, Kind::Match | Kind::Insertion | Kind::SequenceMatch | Kind::SequenceMismatch))
            .map(|(_, l)| *l)
            .sum();
        // Reference-consumed length → genomic span of the mapped region.
        let ref_span: usize = ops
            .iter()
            .filter(|(k, _)| matches!(k, Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch))
            .map(|(_, l)| *l)
            .sum();
        // 0-based genomic start of the mapped region.
        let gstart = match record.alignment_start() {
            Some(Ok(p)) => p.get() - 1,
            _ => continue,
        };
        let gend = gstart + ref_span; // 0-based exclusive end

        let name = record.name().map(|n| n.to_string()).unwrap_or_else(|| "unnamed".to_string());

        // Supplementary-segment coordinates (the other side(s) of the junction).
        let partners = match record.data().get(&Tag::OTHER_ALIGNMENTS) {
            Some(Ok(Value::String(s))) => parse_sa_partners(&String::from_utf8_lossy(s.as_ref())),
            _ => Vec::new(),
        };

        // Breakpoint read-coordinates: the mapped region spans [lead, lead+qspan).
        // A large clip on either side marks a junction at that boundary. The
        // matching genomic coordinate is the mapped region's start (leading clip)
        // or end (trailing clip).
        let mut breakpoints: Vec<(usize, usize)> = Vec::new(); // (read_pos, genomic_pos)
        if lead >= min_clip {
            breakpoints.push((lead, gstart));
        }
        if trail >= min_clip {
            breakpoints.push((lead + qspan, gend));
        }
        for (bp, gbp) in breakpoints {
            let s = bp.saturating_sub(window);
            let e = (bp + window).min(seq.len());
            if e > s + 100 {
                out.push(JunctionWindow {
                    name: format!("{}:{}", name, bp),
                    read_name: name.clone(),
                    span: (s, e),
                    sequence: seq[s..e].to_vec(),
                    breakpoint: gbp,
                    partners: partners.clone(),
                });
            }
        }
    }

    Ok(out)
}
