//! Multi-phase clone detection.
//!
//! Each phase produces [`Candidate`]s; the orchestrator merges them into one
//! clone set with every read assigned to exactly one clone.

use crate::reads::ReadSupport;

/// A D-J is an incomplete rearrangement with no V, not another view of a V-J
/// clone, so the two never merge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CloneClass {
    Vj,
    Dj,
}

/// One clone as proposed by a single detector, before cross-phase merging.
#[derive(Clone, Debug)]
pub struct Candidate {
    pub class: CloneClass,
    pub consensus: Vec<u8>,
    pub v: String,
    pub d: String,
    pub j: String,
    pub v_score: i32,
    pub d_score: i32,
    pub j_score: i32,
    /// Pileup depth against the consensus, which may exceed the number of reads
    /// the phase can name.
    pub n_reads: u32,
    /// The consensus before `assign_vdj` re-orients it.
    pub raw_consensus: Vec<u8>,
    /// Reads backing this candidate, in detection order. May contain repeats;
    /// callers deduplicate by name.
    pub reads: Vec<ReadSupport>,
    /// Detector-specific JSON fields as (key, already-encoded value) pairs —
    /// `breakpoint`, `V_locus_genes`, `V_rss_offset`, `V_matches`, `median_gap`.
    pub extra: Vec<(String, String)>,
}

impl Candidate {
    /// Distinct supporting reads, by name.
    pub fn n_distinct_reads(&self) -> usize {
        let mut names: Vec<&str> = self.reads.iter().map(|r| r.name.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        names.len()
    }

    /// Supporting reads deduplicated by name, keeping the first occurrence.
    pub fn distinct_reads(&self) -> Vec<ReadSupport> {
        let mut out: Vec<ReadSupport> = Vec::new();
        for r in &self.reads {
            if !out.iter().any(|x| x.name == r.name) {
                out.push(r.clone());
            }
        }
        out
    }
}

use crate::align::{build_score_matrix, encode_seq, sw_align};
use crate::seq::reverse_complement;
use std::collections::{BTreeMap, HashMap};

/// Deliberately permissive: distinct V gene names can be 100% identical
/// (IGHV3-29 vs IGHV3-30-42), so identity cannot separate clones. Two phases
/// building a consensus for one clone by different routes agree to only ~0.95.
pub const DEFAULT_MERGE_IDENTITY: f64 = 0.90;

/// Coverage of the shorter consensus, the gate that actually separates clones.
pub const DEFAULT_MERGE_COVERAGE: f64 = 0.90;

/// Min soft-clip length treated as a junction breakpoint.
const JUNCTION_MIN_CLIP: usize = 150;
/// Half-width of the window taken either side of a breakpoint.
const JUNCTION_WINDOW: usize = 300;
/// Max distance from a functional V RSS for a vj breakpoint to be accepted.
const JUNCTION_RSS_TOL: usize = 100;
/// Min matching bases for a segmap V hit.
const SEGMAP_MIN_V_MATCH: usize = 150;
/// Min DP score for a segmap J hit.
const SEGMAP_MIN_J_SCORE: i32 = 50;
/// Max read-coordinate V-J gap. A real junction spans only N1-D-N2 (10-60bp);
/// spurious downstream J matches sit around 400bp.
const SEGMAP_MAX_GAP: usize = 150;
/// Phases report every cluster; the pooled count is filtered by `--min-reads`.
const PHASE_MIN_READS: usize = 1;

/// Default `-l`: the extract phase's cluster merge threshold.
pub const DEFAULT_MERGE_DIFF: f32 = 0.1;

/// Alignment identity if `a` and `b` are the same clone, else `None`.
///
/// Coverage of the shorter sequence is the discriminating test: two clones
/// sharing a V gene align at high identity over the germline stretch alone, so
/// only a same-clone pair embeds the shorter sequence entirely, junction
/// included.
pub fn merges(a: &[u8], b: &[u8], min_identity: f64, min_coverage: f64) -> Option<f64> {
    let (identity, coverage) = align_stats(a, b);
    if identity >= min_identity && coverage >= min_coverage {
        Some(identity)
    } else {
        None
    }
}

/// Best (identity, coverage-of-shorter) over both orientations. Strand varies
/// because a phase's consensus follows however its reads mapped.
///
/// Identity is derived from the score rather than a traceback: with match +2 /
/// mismatch -4 over `alen` columns, `matches = (score + 4*alen) / 6`. Gap
/// columns are unmodelled, so it runs slightly optimistic on indel-heavy pairs.
pub fn align_stats(a: &[u8], b: &[u8]) -> (f64, f64) {
    if a.is_empty() || b.is_empty() {
        return (0.0, 0.0);
    }
    let mat = build_score_matrix(2, -4);
    let ea = encode_seq(a);
    let mut best = (0.0f64, 0.0f64);
    for cand in [b.to_vec(), reverse_complement(b)] {
        let eb = encode_seq(&cand);
        let r = sw_align(&ea, &eb, 5, &mat, 4, 1);
        if r.qb < 0 || r.tb < 0 || r.score <= 0 {
            continue;
        }
        let qlen = (r.qe - r.qb + 1).max(1) as f64;
        let tlen = (r.te - r.tb + 1).max(1) as f64;
        let alen = qlen.max(tlen);
        let matches = ((r.score as f64) + 4.0 * alen) / 6.0;
        let identity = (matches / alen).clamp(0.0, 1.0);
        let cov_short = if a.len() <= cand.len() {
            qlen / a.len() as f64
        } else {
            tlen / cand.len() as f64
        };
        if identity * cov_short > best.0 * best.1 {
            best = (identity, cov_short);
        }
    }
    best
}

/// Precedence is position in the `--phases` list, not declaration order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Method {
    Extract,
    JunctionsVj,
    Segmap,
    Dj,
}

impl Method {
    pub fn as_str(&self) -> &'static str {
        match self {
            Method::Extract => "extract",
            Method::JunctionsVj => "junctions",
            Method::Segmap => "segmap",
            Method::Dj => "dj",
        }
    }
    pub fn parse(s: &str) -> Option<Method> {
        match s {
            "extract" => Some(Method::Extract),
            "junctions" => Some(Method::JunctionsVj),
            "segmap" => Some(Method::Segmap),
            "dj" => Some(Method::Dj),
            _ => None,
        }
    }
}

/// One clone after merging across phases.
pub struct UnifiedClone {
    pub id: usize,
    pub class: CloneClass,
    /// From the earliest contributing phase.
    pub consensus: Vec<u8>,
    pub v: String,
    pub d: String,
    pub j: String,
    pub v_score: i32,
    pub j_score: i32,
    pub methods: Vec<Method>,
    /// Reads each method claimed first; disjoint across methods, so the counts
    /// sum to the clone's total.
    pub claimed: BTreeMap<Method, Vec<ReadSupport>>,
    /// Reads each method found, including ones another method already owned.
    /// `seen > 0` with `claimed == 0` means the method corroborated the clone.
    pub seen: BTreeMap<Method, usize>,
    pub extra: BTreeMap<Method, Vec<(String, String)>>,
}

impl UnifiedClone {
    /// Total distinct supporting reads.
    pub fn n_reads(&self) -> usize {
        self.claimed.values().map(|v| v.len()).sum()
    }
}

/// Merge one phase's candidates into the running clone set. Read ownership is
/// first-come by phase order.
pub fn absorb(
    clones: &mut Vec<UnifiedClone>,
    candidates: Vec<Candidate>,
    method: Method,
    claimed_reads: &mut HashMap<String, usize>,
    min_identity: f64,
    min_coverage: f64,
) {
    // Score all pairs, then match best-first with each side used at most once.
    // One-to-one assignment keeps a biclonal sample from collapsing to one clone.
    let mut scored: Vec<(f64, usize, usize)> = Vec::new();
    for (ci, cand) in candidates.iter().enumerate() {
        for (ui, u) in clones.iter().enumerate() {
            if u.class != cand.class || u.methods.contains(&method) {
                continue;
            }
            let (identity, coverage) = align_stats(&cand.consensus, &u.consensus);
            if identity >= min_identity && coverage >= min_coverage {
                scored.push((identity, ci, ui));
            } else if coverage >= min_coverage {
                // Contained but too divergent to merge; logged so the identity
                // threshold can be re-derived from data.
                eprintln!(
                    "  near-miss: {} candidate vs clone {} -- identity {:.4} (< {:.2}), coverage {:.4}",
                    method.as_str(), u.id, identity, min_identity, coverage
                );
            }
        }
    }
    scored.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));

    let mut cand_to_clone: HashMap<usize, usize> = HashMap::new();
    let mut used_clone: Vec<usize> = Vec::new();
    for (_, ci, ui) in scored {
        if cand_to_clone.contains_key(&ci) || used_clone.contains(&ui) {
            continue;
        }
        cand_to_clone.insert(ci, ui);
        used_clone.push(ui);
    }

    for (ci, cand) in candidates.into_iter().enumerate() {
        let target = match cand_to_clone.get(&ci) {
            Some(&ui) => ui,
            None => {
                let id = clones.len();
                clones.push(UnifiedClone {
                    id,
                    class: cand.class,
                    consensus: cand.consensus.clone(),
                    v: cand.v.clone(),
                    d: cand.d.clone(),
                    j: cand.j.clone(),
                    v_score: cand.v_score,
                    j_score: cand.j_score,
                    methods: Vec::new(),
                    claimed: BTreeMap::new(),
                    seen: BTreeMap::new(),
                    extra: BTreeMap::new(),
                });
                id
            }
        };

        let distinct = cand.distinct_reads();
        let mut mine = Vec::new();
        for r in &distinct {
            if !claimed_reads.contains_key(&r.name) {
                claimed_reads.insert(r.name.clone(), target);
                mine.push(r.clone());
            }
        }

        let u = &mut clones[target];
        if !u.methods.contains(&method) {
            u.methods.push(method);
        }
        u.seen.insert(method, distinct.len());
        u.claimed.insert(method, mine);
        u.extra.insert(method, cand.extra);
    }
}

/// Emit the clone set as JSON on stdout.
pub fn emit_json(clones: &[UnifiedClone]) {
    println!("{{ \"IGH_clones\": [");
    for (i, c) in clones.iter().enumerate() {
        if i > 0 {
            println!(",");
        }
        let methods: Vec<String> = c.methods.iter().map(|m| format!("\"{}\"", m.as_str())).collect();
        let claimed: Vec<String> = c
            .claimed
            .iter()
            .map(|(m, v)| format!("\"{}\": {}", m.as_str(), v.len()))
            .collect();
        let seen: Vec<String> = c
            .seen
            .iter()
            .map(|(m, n)| format!("\"{}\": {}", m.as_str(), n))
            .collect();
        // Prefixed by method so two phases reporting a `breakpoint` do not collide.
        let mut extra: Vec<String> = Vec::new();
        for (m, kvs) in &c.extra {
            for (k, v) in kvs {
                extra.push(format!("    \"{}_{}\": {}", m.as_str(), k, v));
            }
        }
        print!(
            concat!(
                "  {{\n",
                "    \"clone_id\": {},\n",
                "    \"class\": \"{}\",\n",
                "    \"n_reads\": {},\n",
                "    \"methods\": [{}],\n",
                "    \"reads_claimed_by_method\": {{{}}},\n",
                "    \"reads_seen_by_method\": {{{}}},\n",
                "    \"V\": \"{}\",\n",
                "    \"D\": \"{}\",\n",
                "    \"J\": \"{}\",\n",
                "    \"V_score\": {},\n",
                "    \"J_score\": {},\n",
                "    \"sequence\": \"{}\"{}{}\n",
                "  }}"
            ),
            c.id,
            if c.class == CloneClass::Vj { "VJ" } else { "DJ" },
            c.n_reads(),
            methods.join(", "),
            claimed.join(", "),
            seen.join(", "),
            c.v,
            c.d,
            c.j,
            c.v_score,
            c.j_score,
            String::from_utf8_lossy(&c.consensus),
            if extra.is_empty() { "" } else { ",\n" },
            extra.join(",\n")
        );
    }
    println!("\n] }}");
}

/// Write clone-to-read assignments, one row per claimed read. Every read name
/// appears exactly once in the file.
pub fn write_read_map(clones: &[UnifiedClone], path: &str) {
    use std::io::Write;
    let mut f = match std::fs::File::create(path) {
        Ok(f) => f,
        Err(e) => {
            eprintln!("ERROR: cannot write '{}': {}", path, e);
            return;
        }
    };
    let _ = writeln!(f, "clone_id\tmethod\tread_name\tspan_start\tspan_end\tstrand");
    for c in clones {
        for (m, reads) in &c.claimed {
            for r in reads {
                let _ = writeln!(
                    f,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    c.id,
                    m.as_str(),
                    r.name,
                    r.span.0,
                    r.span.1,
                    if r.rc { '-' } else { '+' }
                );
            }
        }
    }
}

pub fn run(bam: &str, region: &str, ref_fa: &str, primers: Option<&str>,
              gene_map_path: Option<&str>, phases: &str,
              merge_identity: f64, merge_coverage: f64, min_reads: usize,
              min_methods: usize,
              merge_diff: f32, read_map: Option<&str>, verbose: bool) -> i32 {
    
    let order: Vec<Method> = phases.split(',').filter_map(|s| Method::parse(s.trim())).collect();
    if order.is_empty() {
        eprintln!("ERROR: no valid phases in '{}' (want extract, junctions, segmap, dj)", phases);
        return 1;
    }

    let gmap = gene_map_path.map(crate::junctions::load_gene_map).unwrap_or_default();
    // A gene map built on the other assembly would make every topology call
    // silently wrong, so refuse it outright.
    match crate::bam::resolve_assembly(bam, region) {
        Ok(Some(asm)) => if let Err(e) = crate::assembly::check_gene_map(&gmap, asm) {
            eprintln!("ERROR: {}", e);
            return 1;
        },
        Ok(None) => {}
        Err(e) => { eprintln!("ERROR reading BAM: {}", e); return 1; }
    }

    // For the extract phase; junctions and segmap open the BAM themselves,
    // needing alignment records rather than sequences.
    let read_seqs: Vec<(String, Vec<u8>)> = match crate::bam::extract_reads_from_bam(bam, region) {
        Ok(r) => r.into_iter().map(|x| (x.name, x.sequence)).collect(),
        Err(e) => { eprintln!("ERROR reading BAM: {}", e); return 1; }
    };
    eprintln!("{} reads in the IGH region", read_seqs.len());

    let mut clones: Vec<UnifiedClone> = Vec::new();
    let mut claimed: std::collections::HashMap<String, usize> = std::collections::HashMap::new();

    for m in &order {
        // A phase whose inputs are missing is skipped, not fatal.
        let cands = match m {
            Method::Extract => match primers {
                Some(p) => crate::extract::detect_extract(&read_seqs, ref_fa, p, None, merge_diff, verbose),
                None => { eprintln!("skipping extract: no -p primer FASTA given"); continue; }
            },
            Method::JunctionsVj | Method::Dj => {
                if gmap.is_empty() {
                    eprintln!("skipping {}: no --gene-map given", m.as_str());
                    continue;
                }
                let mode = if *m == Method::Dj { "dj" } else { "vj" };
                // Per-phase min_reads is 1; the pooled count is filtered below.
                crate::junctions::detect_junctions(
                    bam, ref_fa, region, mode, JUNCTION_MIN_CLIP, JUNCTION_WINDOW,
                    PHASE_MIN_READS, &[], &gmap, JUNCTION_RSS_TOL, verbose)
            }
            Method::Segmap => crate::segmap::detect_segmap(
                Some(bam), None, region, ref_fa, SEGMAP_MIN_V_MATCH, SEGMAP_MIN_J_SCORE,
                SEGMAP_MAX_GAP, PHASE_MIN_READS, false, verbose),
        };
        eprintln!("  {}: {} candidate clone(s)", m.as_str(), cands.len());
        absorb(&mut clones, cands, *m, &mut claimed, merge_identity, merge_coverage);
    }

    // A candidate failing the merge gate whose reads were all claimed earlier
    // becomes a zero-read clone. Dropping it is correct, but report it.
    let before = clones.len();
    let orphans = clones.iter().filter(|c| c.n_reads() == 0).count();

    // A clone below the read floor survives if independent phases found it.
    //
    // The phases search differently -- extract anchors on primers, junctions on
    // a soft-clip breakpoint, segmap on a V segment hit -- so agreement between
    // them is evidence the read carries a real rearrangement rather than an
    // artefact, in a way that a second read from one phase is not. Shallow
    // specimens are where this matters: on Nano_Leuk_0055 the clone that
    // matches the PCR assay's dominant call (26251 reads) sits at ONE WGS read
    // seen by all three phases, and a flat `>= 2` floor discarded it. The
    // clinical record lists it, at one read.
    //
    // Read depth still governs a single-phase call, so this widens sensitivity
    // without admitting uncorroborated singletons.
    let corroborated =
        |c: &UnifiedClone| c.n_reads() >= 1 && c.methods.len() >= min_methods;
    let rescued = clones
        .iter()
        .filter(|c| c.n_reads() < min_reads && corroborated(c))
        .count();
    clones.retain(|c| c.n_reads() >= min_reads || corroborated(c));
    let dropped = before - clones.len();
    if dropped > 0 {
        eprintln!(
            "dropped {} clone(s) below {} reads ({} of them claimed no reads at all: \
             a later phase re-found an existing clone but its consensus failed the merge gate)",
            dropped, min_reads, orphans
        );
    }
    if rescued > 0 {
        eprintln!(
            "kept {} clone(s) below {} reads on agreement between >= {} methods",
            rescued, min_reads, min_methods
        );
    }
    eprintln!(
        "{} unified clone(s) with >= {} reads, or fewer with >= {} methods agreeing",
        clones.len(),
        min_reads,
        min_methods
    );
    emit_json(&clones);
    if let Some(path) = read_map {
        write_read_map(&clones, path);
    }
    0
}
