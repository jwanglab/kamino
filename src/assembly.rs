//! Which reference assembly a BAM (or genome FASTA) is on, and where IGH sits.
//!
//! Assemblies are told apart by the LENGTH of their chr14 contig, not by name.
//!
//! Windows are the NCBI Gene IGH (3492) annotation padded by 50 kb each side,
//! 1-based inclusive.

/// A supported reference assembly.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Assembly {
    T2tChm13,
    Grch38,
}

/// Padding added to each side of the NCBI-annotated locus.
const PAD: u64 = 50_000;

impl Assembly {
    /// Length of chromosome 14 in each assembly.
    pub const T2T_CHR14_LEN: u64 = 101_161_492;
    pub const GRCH38_CHR14_LEN: u64 = 107_043_718;

    /// Identify the assembly from its chr14 length. `None` for anything else
    pub fn from_chr14_length(len: u64) -> Option<Assembly> {
        match len {
            Self::T2T_CHR14_LEN => Some(Assembly::T2tChm13),
            Self::GRCH38_CHR14_LEN => Some(Assembly::Grch38),
            _ => None,
        }
    }

    /// IGH query window on chr14, 1-based inclusive.
    pub fn igh_window(&self) -> (u64, u64) {
        // NCBI Gene 3492 genomic ranges, RS_2025_08 annotation.
        let (lo, hi) = match self {
            Assembly::T2tChm13 => (99_839_469, 101_155_136),
            Assembly::Grch38 => (105_586_437, 106_879_844),
        };
        (lo - PAD, hi + PAD)
    }

    pub fn name(&self) -> &'static str {
        match self {
            Assembly::T2tChm13 => "T2T-CHM13v2.0",
            Assembly::Grch38 => "GRCh38",
        }
    }
}

/// Contig names chromosome 14 goes by in the supported assemblies. The first
/// one present in a header or FASTA is used.
pub const CHR14_ALIASES: &[&str] = &[
    "chr14",        // UCSC-style, both assemblies
    "NC_060938.1",  // T2T-CHM13v2.0 RefSeq accession
    "14",           // Ensembl / NCBI numeric, GRCh38
    "NC_000014.9",  // GRCh38 RefSeq accession
];

/// Find chromosome 14 among `(name, length)` contigs and identify its assembly.
///
/// Returns the contig name as it appears in the input, so callers can build a
/// region string the BAM index will recognize.
pub fn resolve_igh<'a, I>(contigs: I) -> Result<(String, Assembly), String>
where
    I: Iterator<Item = (&'a str, u64)>,
{
    let contigs: Vec<(&str, u64)> = contigs.collect();
    for &alias in CHR14_ALIASES {
        if let Some(&(name, len)) = contigs.iter().find(|(n, _)| *n == alias) {
            return match Assembly::from_chr14_length(len) {
                Some(asm) => Ok((name.to_string(), asm)),
                None => Err(format!(
                    "'{name}' is {len} bp, which is neither T2T-CHM13v2.0 ({} bp) nor GRCh38 ({} bp). \
                     Only those two assemblies are supported; use --region to specify the IGH window manually.",
                    Assembly::T2T_CHR14_LEN, Assembly::GRCH38_CHR14_LEN
                )),
            };
        }
    }
    Err(format!(
        "Could not find chromosome 14. Tried: {}. Use --region to specify the IGH window manually.",
        CHR14_ALIASES.join(", ")
    ))
}

pub fn check_gene_map(gene_map: &[(usize, usize, String, char)], asm: Assembly) -> Result<(), String> {
    let (lo, hi) = asm.igh_window();
    let (lo, hi) = (lo as usize, hi as usize);
    let stray: Vec<&(usize, usize, String, char)> =
        gene_map.iter().filter(|(s, e, _, _)| *s < lo || *e > hi).collect();
    if stray.is_empty() {
        return Ok(());
    }
    let (s, e, name, _) = stray[0];
    Err(format!(
        "gene map does not match the {} BAM: {} of {} genes lie outside the IGH window {}-{} \
         (e.g. {name} at {s}-{e}). Rebuild it with `kamino genemap` against the same assembly.",
        asm.name(), stray.len(), gene_map.len(), lo, hi
    ))
}
