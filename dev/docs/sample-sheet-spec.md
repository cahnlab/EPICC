# Sample Sheet Specification

This document defines the canonical format and validation rules for EPICC sample
sheets. It is the single source of truth for both the pipeline
(`workflow/scripts/samplefile_validation.py`) and the epicc-builder app.

## Format

Tab-separated values (TSV), UTF-8 encoding. First row is the column header.
Trailing whitespace on any field is stripped during parsing.

## Columns

| # | Column | Required | Type |
|---|--------|----------|------|
| 1 | Assay | Yes | Controlled vocabulary |
| 2 | Genome | Yes | Freetext |
| 3 | Levels | Yes | Structured freetext |
| 4 | Replicate_ID | Yes | Freetext |
| 5 | Read_files | Yes | Path / SRA ID |
| 6 | Read_layout | Yes | Controlled vocabulary |
| 7 | IP_target | Conditional | Freetext |
| 8 | Control | Conditional | Reference |
| 9 | Peak_type | Conditional | Controlled vocabulary |
| 10 | Comments | Optional | Freetext |

There is no Sample_ID column: it is derived (below).

`Peak_type` is last because it applies to only three assays; column lookup is by
header name on both sides, so the order is ergonomic rather than semantic.

## Per-Field Validation Rules

### Sample_ID (derived)

Identifier for each sample row, used as a filesystem path component and as the
reference target for the Control column. It is **not a column** (#91): both the
pipeline (`derive_sample_id` in `workflow/scripts/sample_sheet.py`) and the
builder (`deriveSampleId`) build it from the row, joined with `_`:

| Assay | Sample_ID | Example |
|-------|-----------|---------|
| `ChIP` | `{level values}_ChIP_{IP_target}_{Replicate_ID}` | `WT_leaf_ChIP_H3K9me2_rep1` |
| `CUT_RUN` | `{level values}_CR_{IP_target}_{Replicate_ID}` | `WT_leaf_CR_H3K27me3_rep1` |
| `CUT_TAG` | `{level values}_CT_{IP_target}_{Replicate_ID}` | `WT_leaf_CT_IgG_rep1` |
| others | `{level values}_{short}_{Replicate_ID}`, short = `ATAC`, `RNA`, `RAMPAGE`, `sRNA`, `WGBS`, `WGBS_nd`, `PBAT`, `EMseq`, `dmC` | `WT_leaf_RNA_rep1` |

Genome, Peak_type, Read_files, Read_layout, Control and Comments never
contribute: they describe how a library is analysed or where its files live,
not which library it is.

| Rule | Detail |
|------|--------|
| Derivable | Levels, Replicate_ID, a valid Assay and (pulldown assays) IP_target must be set |
| Unique | No two rows may derive the same Sample_ID for the same Genome. Distinct libraries differ in Replicate_ID (or IP_target); several sequencing runs of one library go in one row, Read_files joined with `+` |
| Safe parts | Each level value, IP_target and Replicate_ID hold only letters, digits, `.`, `-` and `_`, must not contain `__`, must not start or end with `_` (that would join into `__`, the reserved delimiter), nor start with `-` (tools would read an option) |
| One name per level combination | Rows whose different level values join into one name (`WT_a` and `b`, `WT` and `a_b`) are an error, whatever their assay: samples are merged and coloured by that name |

### Assay

Controlled vocabulary defining the experimental **method** only. The
peak-calling type (broad/narrow) is a separate parameter — see **Peak_type**
below. Determines pipeline routing and environment mapping.

**Valid values:**

| Assay | Env folder | Description |
|-------|------------|-------------|
| `ChIP` | `ChIP` | ChIP-seq (histone marks or TFs; set Peak_type) |
| `CUT_RUN` | `ChIP` | CUT&RUN (set Peak_type; default caller broad→epic2, narrow→SEACR) |
| `CUT_TAG` | `ChIP` | CUT&Tag (set Peak_type; default caller broad→epic2, narrow→SEACR) |
| `ATAC` | `ATAC` | ATAC-seq (peak type from `atac_callpeaks.peaktype`; no Peak_type / IP_target) |
| `RNAseq` | `RNA` | RNA-seq (mRNA/total RNA) |
| `RAMPAGE` | `RNA` | RAMPAGE TSS profiling |
| `sRNA` | `sRNA` | Small RNA-seq |
| `WGBS` | `mC` | Whole-genome bisulfite sequencing |
| `WGBS_nd` | `mC` | Non-directional WGBS (e.g. Zymo Pico) |
| `PBAT` | `mC` | Post-bisulfite adapter tagging |
| `EMseq` | `mC` | Enzymatic methyl-seq |
| `dmC` | `mC` | Direct methylation (nanopore modBAM or pre-computed bedMethyl) |

These values are defined in `workflow/scripts/sample_sheet.py:VALID_ASSAYS`.

**Pulldown family.** `ChIP`/`CUT_RUN`/`CUT_TAG` are collected in
`IP_PEAK_ASSAYS` and share the same semantics: `IP_target` is required (for both
IPs and their controls), `Peak_type` is required on rows that call peaks (those
with a `Control`) and optional on control-only rows, and `Control` may reference
another sample. Default peak caller by peak shape: ChIP → MACS2, CUT&* broad →
epic2, CUT&* narrow → SEACR. Override via `cut_callpeaks.broad_caller` /
`narrow_caller` in the options file (`epic2`, `seacr`, or `macs2`).

### Peak_type

The peak-calling type — a separate analytical parameter from Assay. Controlled
vocabulary: `broad` or `narrow`.

| Rule | Detail |
|------|--------|
| Required | `broad` or `narrow` on the `ChIP`/`CUT_RUN`/`CUT_TAG` rows with a `Control`; optional on a control-only row, which calls no peaks |
| Blank otherwise | Must be empty for all other assays (ATAC's is `atac_callpeaks.peaktype`; the rest have no peaks) |

`broad` suits histone-domain marks (H3K9me2, H3K27me3, H3K36me3, …); `narrow`
suits transcription factors and sharp marks (H3K4me3, H3K27ac, …).

### Genome

Reference genome name. Must be non-empty. This value is used to locate genome
files under `genomes/{Genome}/` and to group samples for comparative analyses.
Examples: `ColCEN`, `Spombe`, `hg38`.

**Multiple references per sample.** A comma-separated list maps the same reads
to several genomes — e.g. `B73,W22`. The row is exploded internally into one
`(Sample_ID, Genome)` entry per reference, so `Sample_ID` is derived once per
sheet row, remains globally unique, and does not encode the genome.

| Rule | Detail |
|------|--------|
| Required | Must be non-empty |
| Each entry must exist | Every listed genome needs an entry under `genomes:` in the options file |
| Safe name | A genome name follows the rules of the parts of a Sample_ID (above); `__` delimits it in post-alignment filenames |
| No duplicates | `A,A` is rejected (`explode_genomes`) |
| One row or several | A sample may have a row per genome instead of one row listing them; these rows must have the same Read_files (the order of `+`-joined runs aside) and the same Read_layout, since the reads are downloaded and trimmed once |
| Empties tolerated | `A,,B` parses as two references; the builder flags the stray comma as a warning, not an error |

Read download, trimming and raw/trim QC happen **once per sample** and are
genome-independent; alignment and everything after it run **once per genome**.
See "Per-replicate naming" below.

In the builder, the Genome cell is a tick-box picker (`genomeMultiEditor`)
listing every genome known from the Reference Genomes tab and from the other
rows, plus an inline field for adding a new one. Ticks are written back as the
comma-separated list; the cell also stays typeable so paste still works.

### Levels

Comma-separated list of `factor:level` pairs describing experimental conditions.

**Format**: `factor1:level1,factor2:level2,...`

**Examples**:
- `genotype:WT,tissue:root`
- `genotype:dcr1,tissue:cell`
- `temperature:37deg`

| Rule | Detail |
|------|--------|
| Required | Must be non-empty |
| Pair format | Each entry must contain exactly one `:` separating a non-empty factor name from a non-empty level value |
| Consistent factor count | All rows must have the same number of `factor:level` pairs |
| Consistent factor names | All rows must use the same factor names in the same order (e.g. if row 1 has `genotype,tissue`, all rows must have `genotype,tissue`) |
| Reserved character | Factor names and level values must not contain `=` |

**Derived values**: The level values (not factor names) are joined with `_` to
form the `levels_label` used in analysis-level filenames. For example,
`genotype:WT,tissue:root` produces `WT_root`.

**Controls**: Control samples (Input, WCE, IgG, etc.) must also specify Levels
with meaningful values where possible (e.g. `genotype:WT,tissue:root`), since
Levels determine how samples are grouped for analysis.

### Replicate_ID

Identifier for biological or technical replicates. Must be non-empty.

Common values: `rep1`, `rep2`, `repA`, `repB`, `1`, `2`.

Replicates are processed independently through mapping and initial analysis,
then merged for downstream steps like peak calling and IDR.

**Note**: `+` in Read_files concatenates multi-file inputs from the same library
(e.g. multiple sequencing lanes). This is distinct from replicate handling.

### Read_files

Path(s) to input data files or SRA accession(s). Must be non-empty.

**Supported formats**:

| Format | Syntax | Example |
|--------|--------|---------|
| SRA accession | `SRRnnnnnnn` | `SRR12345678` |
| SRA merge | `SRR...+SRR...` | `SRR111+SRR222+SRR333` |
| Local FASTQ (SE) | `/path/to/file.fq.gz` | `/data/reads.fastq.gz` |
| Local FASTQ (PE) | `/path/r1.fq.gz,/path/r2.fq.gz` | `/data/S1_R1.fq.gz,/data/S1_R2.fq.gz` |
| Local BAM | `/path/to/file.bam` | `/data/aligned.bam` |
| bedMethyl (dmC) | `/path/to/file.bed.gz` | `/data/methylation.bed.gz` |
| FASTQ merge (SE) | `f1.fq.gz+f2.fq.gz` | `/data/L1.fq.gz+/data/L2.fq.gz` |
| FASTQ merge (PE) | `a_R1,a_R2+b_R1,b_R2` | `/d/A_R1.fq.gz,/d/A_R2.fq.gz+/d/B_R1.fq.gz,/d/B_R2.fq.gz` |

`+`-merge concatenates components after download. Supported for **SRA
accessions** and **FASTQ files** (SE or PE; local or URL) — the components
are fetched/copied and concatenated (gzip members concatenate cleanly).
**BAM** (would need `samtools merge`) and **bedMethyl** (per-position
counts must be summed, not concatenated) cannot be `+`-merged; merge those
upstream. All components of a merge must be the same type.

| Rule | Detail |
|------|--------|
| Required | Must be non-empty |
| SRA regex | SRA accessions must match `^[SDE]RR\d+$` |
| Known type | Told by the name, in any case: `.fastq.gz`, `.fq.gz`, `.fastq`, `.fq`; `.bam`; `.bed.gz`, `.bedmethyl.gz` (bedMethyl). SAM and anything else is an error |
| Type for the assay | `dmC` takes a modBAM or a bedMethyl; every other assay SRA accessions, FASTQ files or a BAM |
| No mixing | Within a single `+`-separated component, all entries must be the same type; SRA accessions are joined with `+`, never `,` |
| Mergeable types | A multi-component `+`-merge must be all the same type and either all SRA accessions or all FASTQ files; BAM/bedMethyl/mixed `+`-merges are rejected (merge those upstream) |
| PE comma pair | For PE local FASTQs, each component should have a comma-separated R1,R2 pair |

| Rule | Detail |
|------|--------|
| PE comma pair required | PE layout with a single FASTQ, or more than two, per component is an error |
| SE single path required | SE layout with multiple comma-separated paths is an error |
| No cross-row duplicates | The same file path or SRA accession must not appear in more than one sample's Read_files |
| Each input once | The same file path or SRA accession must not appear twice in one row, as a repeated run or as both mates |
| Local paths must exist | Each local-path entry must resolve to an existing file on disk before the run starts. SRA accessions, HTTP(S) URLs and `s3://` URIs are checked by sample registration (`sample_registration: on`). |
| S3 URIs well-formed | An `s3://` entry must name both a bucket and a key (`s3://bucket/key`). Public (authentication-free) objects only — credentials and request signing are not supported. |

### Read_layout

Sequencing layout. Must be exactly `SE` (single-end) or `PE` (paired-end).

### IP_target

Describes what was immunoprecipitated (or equivalent). The value appears in
analysis-level names and plot labels.

| Rule | Detail |
|------|--------|
| Required for IP-peak assays | Must be non-empty for pulldown assay (`ChIP`, `CUT_RUN`, `CUT_TAG`), **including control samples** (e.g. `Input`, `WCE`, `IgG`) |
| Blank for others | Must be empty/absent for every other assay |

**Examples**: `H3K9me2`, `H3K4me3`, `H3K27me3`, `CTCF`, `Input`, `WCE`, `IgG`

### Control

References the (derived) Sample_ID of the control sample used for
normalization. In the builder it is a pick list of the derived IDs of eligible
rows; hovering an item highlights that row, and the reference follows the row if
an edit changes its ID.

| Rule | Detail |
|------|--------|
| Valid reference | Must match an existing (derived) Sample_ID in the sheet; close matches are suggested |
| Allowed assays only | May only be specified for pulldown assays (`ChIP`, `CUT_RUN`, `CUT_TAG`) and `RAMPAGE` samples, whose control is an RNA-seq sample (blank: the RNA-seq replicates of the same Levels) |
| Not itself | A sample may not list itself as its own Control |
| Same genomes | The control must be mapped to every genome of the samples naming it |
| Chain depth ≤ 2 | The referenced control **may** declare its own Control (the *dual-role* case below), but that one must not. Deeper chains are rejected; the bound also makes control cycles impossible |
| Sharing allowed | Multiple IP samples may reference the same control (typical CUT&RUN convention: one IgG per batch) |
| Optional | Blank/absent is valid (sample has no associated control) |

**Examples**:
- ChIP: `WT_leaf_ChIP_Input_rep1` (`Assay: ChIP`, `IP_target: Input`)
  referenced as `Control` by H3K9me2 IP samples.
- CUT&RUN: `WT_endosperm_CR_IgG_rep1` (`Assay: CUT_RUN`, `IP_target: IgG`)
  shared as `Control` by both H3K27me3 replicates in the same family. The
  builder's Control pick list offers only same-family assays (`ChIP`,
  `CUT_RUN`, or `CUT_TAG`); a cross-family control has to be written into
  the TSV by hand, where the pipeline accepts it.

**Dual-role samples.** A sample can serve as another row's control *and* be
analysed in its own right, as long as it declares a `Control` of its own. The
motivating case is an H3 ChIP used both to examine raw H3 distribution (its own
peaks, tracks, merged-replicate analysis, IDR and plots — normalized against
Input) and as the peak-calling control for H3K9me2:

```
Input_rep1     IP_target: Input      Control: (blank)
H3_rep1        IP_target: H3         Control: Input_rep1   <- dual role
H3K9me2_rep1   IP_target: H3K9me2    Control: H3_rep1
```

Dual-role samples receive the full analysis treatment. Qualification is
structural — *does this row declare a Control?* — not *is anyone using this row
as their control?*; see `is_peak_call_target` / `peak_callable_rows` in
`workflow/scripts/sample_sheet.py`. A pulldown row with **no** `Control` is not
analysable (peak calling requires one) and is dropped from peak/FC and
analysis-level targets, which is also what excludes an unreferenced
Input/WCE/IgG row.

### Comments

Free-text annotation for the user's own reference — batch, library prep,
sequencing run, caveats, anything. **The pipeline never reads it.**

| Rule | Detail |
|------|--------|
| Optional | May be blank, and the column may be absent entirely — sheets written before it existed still load (filled with `""`) |
| Unconstrained | Any text; no controlled vocabulary, no length limit, not assay-gated (unlike `Peak_type`/`IP_target`/`Control`, it is editable on every row) |
| Inert | Never contributes to analysis keys, analysis names, merge keys, or output paths |
| Tab/newline safe | The builder strips `\t`, `\r` and `\n` on export (`sanitizeCell`) so a pasted multi-line note cannot break the TSV |

A `#` inside the field is preserved: `read_sample_sheet` drops only *full-line*
comments, never truncating at a mid-field `#` (the same guarantee that keeps
URLs with fragments intact in `Read_files`).

## Cross-Field Validation

| Check | Severity | Detail |
|-------|----------|--------|
| Read_layout vs Read_files (PE with single path) | Error | PE layout but a component of Read_files has one FASTQ, or more than two |
| Read_layout vs Read_files (SE with multiple paths) | Error | SE layout but Read_files has multiple comma-separated paths |
| Duplicate Read_files entries | Error | Same file path or SRA accession used by more than one Sample_ID, or twice in one row |
| Read_files and Read_layout of one sample | Error | Rows of one Sample_ID on several genomes give other reads or another layout |
| Control vs Genome | Error | The Control has no row for one of the genomes of the sample |
| Levels giving one name | Error | Two rows with different level values that join into the same name |

## Derived Names

These are not user-specified columns but are computed from the sample sheet:

- **levels_label**: `_`-joined level values from Levels (e.g. `WT_root`)
- **analysis_name**: Components `(Assay, levels_label, IP_target, Genome)` joined
  with `__`, omitting empty parts. For ChIP samples (with IP_target):
  `ChIP_broad__WT_root__H3K9me2__ColCEN`. For non-ChIP (blank IP_target):
  `RNAseq__WT_root__ColCEN`.
- **env**: Pipeline environment folder, mapped from Assay via `ASSAY_TO_ENV`
- **peak_type**: `broad` or `narrow`, from the Peak_type column (ATAC: `atac_callpeaks.peaktype`)

## Implementation References

- Validation: `workflow/scripts/samplefile_validation.py`
- Constants and helpers: `workflow/scripts/sample_sheet.py`
