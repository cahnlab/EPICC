---
paths:
  - "/workflow/scripts/sample_sheet.py"
  - "/workflow/scripts/samplefile_validation.py"
  - "/config/example_samples.tsv"
  - "/tests/integration/data/*.tsv"
  - "/tests/unit/test_sample_sheet.py"
---

# Sample sheet and naming

## Columns

- **Sample_ID** is not a column: `derive_sample_id` builds it as `{level values}_{tag}_{Replicate_ID}`, tag = `ChIP_`/`CR_`/`CT_` + `IP_target` for ChIP/CUT_RUN/CUT_TAG (control rows too: `WT_ChIP_Input_rep1`), or the `ASSAY_SHORT` token (`RNA`, `sRNA`, `WGBS_nd`, …). Genome, Peak_type, Read_files, Read_layout, Control and Comments never contribute. `read_sample_sheet` derives it before the genome explode, so `Sample_ID` is an ordinary internal column downstream.
- Two rows deriving the same ID for one genome is an error; each part follows `config_validation.name_problem` (letters, digits, `.`, `-`, `_`; no `__`, no `_` at either end, no leading `-`), reported against its source column.
- Rows of one sample on several genomes must have the same Read_files (`_reads_of`: the order of `+`-joined runs aside) and Read_layout, since the registry keeps one entry per Sample_ID; the builder says so too.
- Two rows whose different level values join into one label (`WT_a`+`b`, `WT`+`a_b`) are an error too, whatever their assay: samples are merged and coloured by that label.
- A column that is none of the ten above, `Sample_ID` included, stops the run, named (by its place when it has no name), as does a column given twice.
- The builder mirrors the rule in `deriveSampleId` (parity tested over every shipped sheet in `tests/unit/test_builder_sample_id.py`), shows the ID read-only, never exports it, and rewrites Controls when a referenced row's ID changes (`adoptDerivedIds`).
- **Assay**: Controlled vocabulary (experimental method only): `ChIP`, `CUT_RUN`, `CUT_TAG`, `ATAC`, `RNAseq`, `RAMPAGE`, `sRNA`, `WGBS`, `WGBS_nd`, `PBAT`, `EMseq`, `dmC`.
- **Genome**: Reference genome name (e.g. `Spombe`, `ColCEN`), or a comma-separated list (`B73,W22`) to map the same reads to several references. Multi-genome rows are exploded internally into one row per `(Sample_ID, Genome)`. A genome name must not contain `__`.
- **Levels**: Comma-separated `factor:level` pairs (e.g. `genotype:WT,tissue:root`). All samples must have the same factors. No `=` in factor names or levels (reserved by the UpSet `label=type` map).
- **Replicate_ID**: Replicate identifier (e.g. `rep1`, `rep2`)
- **Read_files**: SRA accession (`SRR12345`), local path, HTTP(S) URL, public S3 URI (`s3://bucket/key`), or `+`-separated for merging multiple inputs (`+`-merge supported for SRA accessions and FASTQ files, local or URL; BAM/bedMethyl must be merged upstream)
- **Read_layout**: `SE` or `PE`
- **IP_target**: Required for pulldown assays (`ChIP`/`CUT_RUN`/`CUT_TAG`; e.g. `H3K9me2`, `WCE`, `Input`). Blank for others.
- **Control**: derived Sample_ID of the control sample (e.g. WCE or Input for ChIP). Chain depth is capped at 2: a control may declare its own Control — the *dual-role* case, where a sample is both another row's control and an analysis target itself (e.g. H3 as H3K9me2's control while normalized against Input) — but that one must not. A pulldown row with no Control is not peak-callable and is dropped from peak/analysis targets (`is_peak_call_target`).
- **Peak_type**: `broad` or `narrow` — the peak-calling type, separate from Assay. Required on `ChIP`/`CUT_RUN`/`CUT_TAG` rows that call peaks, i.e. those with a `Control` (broad for histone domains, narrow for TFs/sharp marks). Optional on a control-only row, which calls no peaks and whose peak type reaches no output path; must be blank for every other assay.
- **Comments**: Optional free text for the user's own notes. Unconstrained, not assay-gated, and completely inert — never read by the pipeline and never part of analysis keys, names, or output paths. The column may be absent entirely (filled with `""`). Tabs/newlines are stripped on builder export so the TSV stays intact.

## Names

- Per-replicate naming splits at the alignment boundary. Everything up to and including read trimming is genome-independent and uses the bare `Sample_ID` (e.g. `trim__WT_ChIP_H3K9me2_rep1__R1.fastq.gz`), so one download+trim serves every reference the sample is mapped to. From alignment onward the reference is part of what the file *is*, so paths use `mapped_name` = `{Sample_ID}__{Genome}` (e.g. `final__WT_ChIP_H3K9me2_rep1__ColCEN.bam`). `parse_sample_name` accepts either form; `base_sample()` strips the genome for pre-alignment inputs of boundary rules. This is what lets one sample be mapped to several genomes without output collisions.
- In the sample cache the same split holds by directory: a step that depends on the genome sits under the genome even before alignment (sRNA structural-RNA depletion aligns to the genome's structural RNAs), while NEXTflex deduplication stays in the trim directory, shared.
- `map_only` asks for `{env}/chkpts/map_{env}__{mapped_name}.done` per (sample, genome) (RNA also `DEG/counts__{mapped_name}.tab`, linked apart from the BAM), and for dmC, which has no map checkpoint, `mC/reports/summary_mC_SE_mapping_stats_{mapped_name}.txt` (its CX report is temp unless `keep_cx_reports`).
- Two rules that keep this split need care: logs of the cache envs (ChIP, ATAC, RNA) live in the sample cache and no stats job deletes them, and a shell `rm`/`cp` must never glob on an open sample name (`PE__{name}*`, `*"$sname"*`): `X__ColCEN` is a prefix of `X__ColCEN_v2`, so name the files or anchor on the delimiter after the name (`tests/unit/test_sample_name_globs.py` scans the rules).
- Analysis-level (merged replicate) files use a derived name: `{Assay}__{levels_label}__{IP_target}__{Genome}` (e.g. `ChIP_broad__WT__H3K9me2__Spombe`).
