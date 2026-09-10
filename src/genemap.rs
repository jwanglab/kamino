//! Generate the IGH gene coordinate map used by `detect --gene-map`.
//!
//! Maps each germline segment in the IGH reference onto a genome assembly and
//! emits `gene <TAB> start <TAB> end <TAB> class`.
//!
//! Only the IGH window of one contig is indexed, not the whole assembly: the
//! genome FASTA is streamed, the target contig sliced to `[start, end)`, and
//! that ~1.4 Mb window handed to the aligner. Hit coordinates are then shifted
//! back into genome space. This keeps the run to seconds and a few hundred MB
//! rather than indexing 3.1 Gb.
//!
//! D segments (~20 bp) are below the seeding threshold of any preset and will
//! not map. That is expected and matches the historical file, which contains
//! only V and J entries — `junctions --mode dj` derives the D region as the gap
//! between the 3' J end and the proximal-most functional V, so their absence is
//! by design rather than a defect.

use std::io::Write;

use rammap::{Aligner, Preset};

use crate::assembly::{self, Assembly};
use crate::fasta;

/// Resolve a preset name to a rammap [`Preset`].
///
/// `sr` is the default: germline segments are 20–300 bp, i.e. short-read sized.
/// `asm5` is the fallback if short-segment recall is poor.
fn resolve_preset(name: &str) -> Option<Preset> {
    match name {
        "sr" => Some(Preset::Sr),
        "map-ont" => Some(Preset::MapOnt),
        "asm5" => Some(Preset::Asm5),
        "asm10" => Some(Preset::Asm10),
        "asm20" => Some(Preset::Asm20),
        _ => None,
    }
}

/// Pick the window to index on a chr14 contig of `contig_len` bp.
///
/// Both flags given: use them. Neither: the IGH window of the assembly the
/// contig length identifies. Anything else is an error.
pub fn window_for(
    contig_len: usize,
    win_start: Option<usize>,
    win_end: Option<usize>,
) -> Result<(usize, usize), String> {
    match (win_start, win_end) {
        (Some(s), Some(e)) => Ok((s, e)),
        (None, None) => match Assembly::from_chr14_length(contig_len as u64) {
            Some(asm) => {
                let (lo, hi) = asm.igh_window();
                Ok((lo as usize, hi as usize))
            }
            None => Err(format!(
                "contig is {contig_len} bp, which is neither T2T-CHM13v2.0 ({} bp) nor GRCh38 ({} bp); \
                 give the IGH window explicitly with --win-start and --win-end",
                Assembly::T2T_CHR14_LEN, Assembly::GRCH38_CHR14_LEN
            )),
        },
        _ => Err("--win-start and --win-end must be given together".to_string()),
    }
}

/// Stream `genome` and return the chr14 window to index.
///
/// `contig` names the contig to use; `None` takes the first chromosome 14
/// alias found (see [`assembly::CHR14_ALIASES`]). The window comes from
/// [`window_for`]; its end is clamped to the contig length. Returns the
/// contig name, the sequence slice, and the offset that must be added to
/// local coordinates to recover genome coordinates.
fn load_window(
    genome: &str,
    contig: Option<&str>,
    win_start: Option<usize>,
    win_end: Option<usize>,
) -> Result<(String, Vec<u8>, usize), String> {
    let mut reader = fasta::open(genome).map_err(|e| format!("cannot open '{genome}': {e}"))?;
    while let Ok(Some(rec)) = reader.read_next() {
        let name = rec.name();
        let wanted = match contig {
            Some(c) => name == c,
            None => assembly::CHR14_ALIASES.contains(&name),
        };
        if !wanted {
            continue;
        }
        let seq = rec.sequence();
        let (start, end) = window_for(seq.len(), win_start, win_end)
            .map_err(|e| format!("'{name}': {e}"))?;
        if let Some(asm) = Assembly::from_chr14_length(seq.len() as u64) {
            eprintln!("'{name}' is {} bp: {}", seq.len(), asm.name());
        }
        if start >= seq.len() {
            return Err(format!(
                "window start {start} is past the end of '{name}' ({} bp)",
                seq.len()
            ));
        }
        let hi = end.min(seq.len());
        return Ok((name.to_string(), seq[start..hi].to_vec(), start));
    }
    Err(match contig {
        Some(c) => format!("contig '{c}' not found in '{genome}'"),
        None => format!(
            "no chromosome 14 contig found in '{genome}' (tried {}); use --contig",
            assembly::CHR14_ALIASES.join(", ")
        ),
    })
}

/// Emit a gene coordinate TSV for `ref_fasta` against `genome`.
///
/// Segments are mapped against the IGH window of `contig` (see [`load_window`]);
/// reported coordinates are absolute genome coordinates. `min_cov` is the
/// minimum fraction of the segment that must align for a hit to be trusted.
pub fn cmd_genemap(
    ref_fasta: &str,
    genome: &str,
    contig: Option<&str>,
    win_start: Option<usize>,
    win_end: Option<usize>,
    preset_name: &str,
    min_cov: f64,
    out: Option<&str>,
) -> i32 {
    let preset = match resolve_preset(preset_name) {
        Some(p) => p,
        None => {
            eprintln!("ERROR: unknown preset '{preset_name}' (sr, map-ont, asm5, asm10, asm20)");
            return 1;
        }
    };

    let (contig, window, offset) = match load_window(genome, contig, win_start, win_end) {
        Ok(w) => w,
        Err(e) => {
            eprintln!("ERROR: {e}");
            return 1;
        }
    };
    eprintln!(
        "{contig}:{offset}-{} loaded ({} bp); indexing with preset '{preset_name}'",
        offset + window.len(), window.len()
    );
    let aligner = Aligner::from_seqs(vec![(contig.clone(), window)], preset);

    let mut reader = match fasta::open(ref_fasta) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("ERROR: cannot open '{ref_fasta}': {e}");
            return 1;
        }
    };

    let mut rows: Vec<(usize, usize, String, char)> = Vec::new();
    let (mut total, mut unmapped) = (0usize, 0usize);
    let mut unmapped_by_class = [0usize; 3]; // V, D, J

    while let Ok(Some(rec)) = reader.read_next() {
        let name = rec.name().to_string();
        let seq = rec.sequence().to_vec();

        // Class is the 4th byte of an IMGT name: IGH[VDJ]...
        let class = if name.len() > 3 { name.as_bytes()[3] as char } else { '?' };
        if !matches!(class, 'V' | 'D' | 'J') {
            continue;
        }
        total += 1;

        let result = aligner.map_seq(&name, &seq);
        let best = result
            .mappings
            .iter()
            .filter(|m| (m.query_end - m.query_start) as f64 / seq.len().max(1) as f64 >= min_cov)
            .max_by_key(|m| m.matches);

        match best {
            Some(m) => rows.push((m.target_start + offset, m.target_end + offset, name, class)),
            None => {
                unmapped += 1;
                match class {
                    'V' => unmapped_by_class[0] += 1,
                    'D' => unmapped_by_class[1] += 1,
                    _ => unmapped_by_class[2] += 1,
                }
            }
        }
    }

    rows.sort_by_key(|(s, ..)| *s);

    let mut w: Box<dyn Write> = match out {
        Some(p) => match std::fs::File::create(p) {
            Ok(f) => Box::new(std::io::BufWriter::new(f)),
            Err(e) => {
                eprintln!("ERROR: cannot create '{p}': {e}");
                return 1;
            }
        },
        None => Box::new(std::io::stdout()),
    };

    let _ = writeln!(w, "#gene\tgenomic_start\tgenomic_end\tclass");
    for (s, e, name, class) in &rows {
        let _ = writeln!(w, "{name}\t{s}\t{e}\t{class}");
    }
    let _ = w.flush();

    let mapped_v = rows.iter().filter(|(_, _, _, c)| *c == 'V').count();
    let mapped_j = rows.iter().filter(|(_, _, _, c)| *c == 'J').count();
    let mapped_d = rows.iter().filter(|(_, _, _, c)| *c == 'D').count();
    eprintln!(
        "{total} segments read; mapped {} (V {mapped_v}, D {mapped_d}, J {mapped_j})",
        rows.len()
    );
    eprintln!(
        "{unmapped} unmapped (V {}, D {}, J {}) — unmapped D is expected, they are too short to seed",
        unmapped_by_class[0], unmapped_by_class[1], unmapped_by_class[2]
    );
    0
}
