kamino
======

Detection and reconstruction of clonal IGH V(D)J rearrangements for B-cell
malignancy MRD, from long read amplicon sequences or aligned WGS/adaptive sampling data.

Aligned BAMs may be on **T2T-CHM13v2.0** or **GRCh38**/**hg38**. The assembly is read
from the BAM header (by the length of chromosome 14), and the matching IGH
window is used: `chr14:99,789,469-101,205,136` on T2T, `chr14:105,536,437-106,929,844`
on GRCh38. The gene map given to `detect --gene-map` must be built on the same
assembly as the BAM.


Install
-------

```bash
git clone https://github.com/jwanglab/kamino
cd kamino
cargo build --release
```


Input files
-----------

| File | Contents | Used by |
|---|---|---|
| `igh_ref.fa` | 560 IMGT germline segments: **507 V, 34 D, 19 J**. 72 of the V entries are non-functional pseudogene families whose names contain parentheses, e.g. `IGHV(III)-2-1`. | all commands |
| `primers.fa` | 17 BIOMED2 primers: **15 forward** FR1 (`F_IGHV-FR1-A-1` ... `O-1`) and **2 reverse** J (`R_IGHJ-A-1`, `R_IGHJ-B-1`). The `F_`/`R_` name prefix is required and used by the code. | `detect`, `clone` |
| `igh_gene_coords.tsv` | 517 genes with genomic coordinates: `gene <TAB> start <TAB> end <TAB> class`. **503 V and 14 J — no D entries**, because individual D segments are ~20 bp and too short to seed. Regenerate with [`kamino genemap`](#genemap--build-the-gene-coordinate-map). | `detect --gene-map` |

BAM input additionally requires a `.bai` index alongside the BAM.


Which command do I want?
------------------------

```mermaid
flowchart TD
    START(["What do you have?"])
    START --> WGS["Whole-genome BAM<br/>indexed, aligned"]
    START --> AMP["Nanopore amplicon reads<br/>FASTA/FASTQ, gzip ok"]
    START --> SURV["A known clone to track<br/>in a follow-up specimen"]

    WGS --> DET["<b>detect</b><br/>runs all four phases,<br/>one clone set, no double-counted reads"]
    AMP --> CLN["<b>clone</b><br/>amplicon clone calling"]
    SURV --> FND["<b>find</b><br/>MRD surveillance search"]

    DET --> PH["extract &rarr; junctions &rarr; segmap &rarr; dj<br/><i>order = decreasing expected yield</i>"]

    DET --> OUT["JSON clone list on stdout<br/>+ optional read map TSV"]
    CLN --> OUT

    style DET fill:#2d6a4f,color:#fff
    style PH fill:#7c4700,color:#fff
    style CLN fill:#1d3557,color:#fff
    style FND fill:#6a3d9a,color:#fff
```

`detect` reconstructs IGH rearrangements from long-read WGS/adaptive sampling data.

`find` is for MRD tracking from amplicon sequences against a set of known clones.

`clone` is for building high-prevalence consensus clones from amplicon sequencing of diagnostic/high blast samples.


Command reference
-----------------

Every command writes its clone list as JSON to **stdout** and progress,
diagnostics, and summaries to **stderr**.

### Detection phases

`detect` runs four phases that detect IGH rearrangement using different methods.
They are not separate commands but can be selected individually using `--phases`.

| Phase | Method |
|---|---|---|---|
| `extract` | Finds primer-flanked FR1---J amplicons inside reads, assigns V/D/J, clusters, builds a consensus per clone. |
| `junctions` | Identify rearrangement breakpoints from the alignment itself: takes a window either side of each soft-clip boundary and anchors it to a functional V region. |
| `segmap` | Maps reads onto the germline segments themselves. The mapper places the long V; the J is found by DP in a bounded window beside it. |
| `dj` | `junctions` in D-J mode: incomplete rearrangements with a J but no V, requiring the read to connect the J cluster to the D region. |


The `extract` and `junctions` phases need inputs the others do not: without
`-p` the extract phase is skipped, and without `--gene-map` the junctions and dj
phases are.

### `detect` — clone detection from a WGS BAM

Runs the phases in order and merges their calls into one clone set, with every
read assigned to exactly one clone.

```bash
kamino detect --bam sample.T2T.sorted.bam -r assets/igh_ref.fa -p assets/primers.fa \
              --gene-map assets/igh_gene_coords.tsv --min-reads 2 \
              --read-map sample.readmap.tsv \
              > sample.detect.json 2> sample.detect.log
```

| Flag | Default | About |
|---|---|---|
| `--bam <file>` | required | Indexed BAM covering the IGH region. |
| `--region <str>` | `auto` | Genomic region for BAM extraction. `auto` finds chr14 in the header and picks the T2T-CHM13v2.0 or GRCh38 IGH window by its length. |
| `-r <file>` | required | IGH reference FASTA. |
| `-p <file>` | — | Primer FASTA. Without it the `extract` phase is skipped. |
| `--gene-map <file>` | — | Gene coordinate TSV. Without it the `junctions` and `dj` phases are skipped. |
| `--phases <list>` | `extract,junctions,segmap,dj` | Ordered phase list. Earlier phases claim reads first. |
| `--merge-identity <f>` | `0.90` | Minimum alignment identity for two calls to merge. |
| `--merge-coverage <f>` | `0.90` | Minimum coverage of the *shorter* consensus. |
| `--min-reads <n>` | `2` | Minimum supporting reads to report a clone. |
| `-l <f>` | `0.1` | Cluster merge threshold for the `extract` phase. |
| `--read-map <file>` | — | Write clone-to-read assignments as TSV. |


A read belongs to the first clone that claims it. When a
later phase re-finds a clone, its reads are recorded but not re-counted, so the
per-method counts always total `n_reads`, ex:

```json
"n_reads": 11,
"methods": ["extract", "junctions", "segmap"],
"reads_claimed_by_method": {"extract": 10, "junctions": 1, "segmap": 0},
"reads_seen_by_method":    {"extract": 10, "junctions": 11, "segmap": 4}
```

Two calls merge when the shorter consensus is &gte;90% covered by the alignment **and** identity is &gte;90%.


### `genemap` — build the gene coordinate map

Generates `igh_gene_coords.tsv`, which `junctions --gene-map` depends on

```bash
# T2T-CHM13v2.0 or GRCh38: the contig and window are picked from the assembly
kamino genemap -r assets/igh_ref.fa -g /path/to/T2T_chrXPAR_masked.fa -o assets/igh_gene_coords.tsv
kamino genemap -r assets/igh_ref.fa -g /path/to/hg38.fa -o assets/igh_gene_coords.hg38.tsv
```

Build one map per assembly you have BAMs on: `detect` refuses a gene map whose
coordinates fall outside the IGH window of the BAM's assembly.

| Flag | Default | About |
|---|---|---|
| `-r <file>` | required | IGH reference FASTA (the segments to place). |
| `-g <file>` | required | Genome assembly FASTA to map them onto. |
| `--contig <str>` | first chr14 alias found | Contig holding the IGH locus (`chr14`, `NC_060938.1`, `14`, `NC_000014.9`). |
| `--win-start` / `--win-end` | IGH locus of the detected assembly | Window on that contig; only this slice is indexed. Required together, and only needed for an assembly other than T2T-CHM13v2.0 or GRCh38. |
| `--preset <str>` | `sr` | `sr`, `map-ont`, `asm5`, `asm10`, `asm20`. |
| `--min-cov <f>` | `0.9` | Minimum fraction of a segment that must align. |
| `-o <file>` | stdout | Output TSV. |

Runs in about 20 seconds: only the ~1.4 Mb IGH window of one contig is indexed,
not the whole 3.1 Gb assembly. **D segments will not map** — at ~20 bp they are
too short to seed.


### `assign` — V/D/J typing of existing sequences

Types each sequence in a FASTA against the IGH reference, strand-aware, and
prints the calls to stderr. No clustering, no consensus.

```bash
kamino assign -q clones.fa -r assets/igh_ref.fa
```


### `clone` — amplicon clone calling

Call clonal sequences from PCR amplicon sequencing (BIOMED2), including
demultiplexing by barcode, extracting amplicon inserts, clustering, and consensus generation.

```bash
kamino clone -q reads.fq -p assets/primers.fa -r assets/igh_ref.fa
```

Takes `-b` barcodes, `-d` demux prefix, `-t` threads, `-c` careful mode, `-m`
max reads. Either `-p` or `-b` is required.


### `find` — search known clones in surveillance specimens

Given a clone FASTA and either reads or a PAF alignment, reports which known
clones are present and at what identity. (MRD tracking)

```bash
# align internally using rammap_core
kamino find -q clones.fa -r assets/igh_ref.fa --reads reads.fq.gz

# or supply a PAF
rammap -cx map-ont --cs -t8 clones.fa reads.fq.gz > aln.paf
kamino find -q clones.fa -r assets/igh_ref.fa -a aln.paf
```

| Flag | Default | Meaning |
|---|---|---|
| `-q <file>` | required | Clone FASTA. |
| `-r <file>` | required | IGH reference FASTA. |
| `--reads <file>` | — | PCR amplicon reads (mutually exclusive with `-a`) |
| `-a <file>` | — | PAF from `rammap -cx map-ont --cs` |
| `--preset <str>` | `map-ont` | Preset for internal alignment: `map-ont`, `map-hifi`, `sr`, `lr-hq` |


