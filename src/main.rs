//! Command-line entry point. Argument definitions and dispatch only.

use clap::{Parser, Subcommand};

use kamino::cmds;
use kamino::detect;
use kamino::genemap;

#[derive(Parser)]
#[command(name = "kamino", version = "0.2", about = "IGH clone analysis")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Detect IGH clones from a WGS BAM
    Detect {
        #[arg(long = "bam", help = "Indexed BAM file")]
        bam_file: String,
        #[arg(long = "region", default_value = "auto", help = "Genomic region (auto: find chr14, pick the T2T-CHM13 or GRCh38 IGH window by its length)")]
        region: String,
        #[arg(short = 'r', help = "IGH reference FASTA")]
        reference: String,
        #[arg(short = 'p', help = "Primer FASTA (required for the extract phase)")]
        primers: Option<String>,
        #[arg(long = "gene-map", help = "Gene coordinate TSV (required for the junctions and dj phases)")]
        gene_map: Option<String>,
        #[arg(long = "phases", default_value = "extract,junctions,segmap,dj",
              help = "Ordered phase list; earlier phases claim reads first")]
        phases: String,
        #[arg(long = "merge-identity", default_value_t = detect::DEFAULT_MERGE_IDENTITY,
              help = "Min alignment identity for two calls to merge")]
        merge_identity: f64,
        #[arg(long = "merge-coverage", default_value_t = detect::DEFAULT_MERGE_COVERAGE,
              help = "Min coverage of the shorter consensus for two calls to merge")]
        merge_coverage: f64,
        #[arg(long = "min-reads", default_value = "2", help = "Min supporting reads to report a clone")]
        min_reads: usize,
        #[arg(long = "min-methods", default_value = "2",
              help = "A clone below --min-reads is still reported if at least this many detection \
                      methods found it; raise above the phase count to disable")]
        min_methods: usize,
        #[arg(short = 'l', default_value_t = detect::DEFAULT_MERGE_DIFF,
              help = "Extract-phase cluster merge diff threshold")]
        merge_diff: f32,
        #[arg(long = "read-map", help = "Write clone-to-read assignments to this TSV")]
        read_map: Option<String>,
        #[arg(short = 'v', help = "Verbose")]
        verbose: bool,
    },
    /// Build the IGH gene coordinate map that `detect --gene-map` consumes
    Genemap {
        #[arg(short = 'r', help = "IGH reference FASTA")]
        reference: String,
        #[arg(short = 'g', help = "Genome assembly FASTA to map segments onto")]
        genome: String,
        #[arg(long = "contig", help = "Contig holding the IGH locus (default: first chr14 alias found)")]
        contig: Option<String>,
        // Default: the IGH window of the assembly the contig length identifies
        // (T2T-CHM13v2.0 or GRCh38), the same one `detect --region auto` uses.
        #[arg(long = "win-start", help = "IGH window start on the contig (default: by assembly)")]
        win_start: Option<usize>,
        #[arg(long = "win-end", help = "IGH window end on the contig (default: by assembly)")]
        win_end: Option<usize>,
        #[arg(long = "preset", default_value = "sr", help = "Mapping preset: sr, map-ont, asm5, asm10, asm20")]
        preset: String,
        #[arg(long = "min-cov", default_value = "0.9", help = "Min fraction of the segment that must align")]
        min_cov: f64,
        #[arg(short = 'o', help = "Output TSV (default: stdout)")]
        out: Option<String>,
    },
    /// Identify high-fraction clones from amplicon reads
    Clone {
        #[arg(short = 'q', help = "FASTA/Q[.gz] file with reads")]
        reads: String,
        #[arg(short = 'p', help = "Primer FASTA")]
        primers: Option<String>,
        #[arg(short = 'b', help = "Barcode FASTA")]
        barcodes: Option<String>,
        #[arg(short = 'r', help = "IGH reference FASTA")]
        reference: Option<String>,
        #[arg(short = 'd', help = "Demultiplexed reads output prefix")]
        demux_prefix: Option<String>,
        #[arg(short = 't', default_value = "1", help = "Threads")]
        threads: usize,
        #[arg(short = 'c', help = "Careful mode")]
        careful: bool,
        #[arg(short = 'm', default_value = "0", help = "Max reads (0=all)")]
        max_reads: i32,
        #[arg(long = "format", default_value = "json", help = "Clone output on stdout: json or fasta")]
        format: String,
        #[arg(long = "merge-identity", default_value_t = detect::DEFAULT_MERGE_IDENTITY,
              help = "Min identity to unite two cluster consensuses into one clone")]
        merge_identity: f64,
        #[arg(long = "merge-coverage", default_value_t = detect::DEFAULT_MERGE_COVERAGE,
              help = "Min coverage of the shorter consensus to unite two clusters")]
        merge_coverage: f64,
        #[arg(long = "assign-max-err", default_value = "0.10",
              help = "Max per-read error against a clone consensus for the read to be assigned")]
        assign_max_err: f32,
        #[arg(long = "consolidate-min-depth", default_value = "10",
              help = "Min cluster reads before its consensus is trusted for freeze-time merging")]
        consolidate_min_depth: u32,
        #[arg(long = "freeze-after", default_value = "1000",
              help = "Reads per barcode after which clusters are consolidated, pruned to 10, and no longer seeded")]
        freeze_after: i32,
        #[arg(short = 'v', help = "Verbose")]
        verbose: bool,
    },
    /// Assign clone or read sequences to IGH reference V(D)J types
    Assign {
        #[arg(short = 'q', help = "FASTA/Q[.gz] file with reads")]
        reads: String,
        #[arg(short = 'r', help = "IGH reference FASTA")]
        reference: String,
        #[arg(short = 'v', help = "Verbose")]
        verbose: bool,
    },
    /// Search for known clones in surveillance specimens
    Find {
        #[arg(short = 'q', help = "Clones FASTA")]
        clones: String,
        #[arg(short = 'r', help = "IGH reference FASTA")]
        reference: String,
        #[arg(short = 'a', help = "PAF alignment file (from `minimap2 -cx map-ont --cs`)")]
        paf_file: Option<String>,
        #[arg(long = "reads", help = "Reads FASTA/Q[.gz] to align internally, instead of supplying -a")]
        reads: Option<String>,
        #[arg(long = "preset", default_value = "map-ont", help = "Preset for internal alignment: map-ont, map-hifi, sr, lr-hq")]
        preset: String,
        #[arg(short = 'v', help = "Verbose")]
        verbose: bool,
    },
}

fn main() {
    let cli = Cli::parse();
    let exit_code = match cli.command {
        Commands::Detect { bam_file, region, reference, primers, gene_map, phases,
                           merge_identity, merge_coverage, min_reads, min_methods, merge_diff, read_map, verbose } => {
            detect::run(&bam_file, &region, &reference, primers.as_deref(), gene_map.as_deref(),
                        &phases, merge_identity, merge_coverage, min_reads, min_methods,
                        merge_diff, read_map.as_deref(), verbose)
        }
        Commands::Genemap { reference, genome, contig, win_start, win_end, preset, min_cov, out } => {
            genemap::cmd_genemap(&reference, &genome, contig.as_deref(), win_start, win_end, &preset, min_cov, out.as_deref())
        }
        Commands::Clone { reads, primers, barcodes, reference, demux_prefix, threads, careful,
                          max_reads, format, merge_identity, merge_coverage, assign_max_err,
                          consolidate_min_depth, freeze_after, verbose } => {
            cmds::clone::cmd_clone(&reads, primers.as_deref(), barcodes.as_deref(), reference.as_deref(),
                                   demux_prefix.as_deref(), threads, careful, max_reads, &format,
                                   merge_identity, merge_coverage, assign_max_err,
                                   consolidate_min_depth, freeze_after, verbose)
        }
        Commands::Assign { reads, reference, verbose: _ } => {
            cmds::assign::cmd_assign(&reads, &reference)
        }
        Commands::Find { clones, reference, paf_file, reads, preset, verbose: _ } => {
            cmds::find::cmd_find(&clones, &reference, paf_file.as_deref(), reads.as_deref(), &preset)
        }
    };
    std::process::exit(exit_code);
}
