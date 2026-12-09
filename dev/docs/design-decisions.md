# EPICC Design Decisions

A reference for architectural choices in the pipeline. Intended for contributors who need to understand why things are structured the way they are. Update this file when making major design decisions.

## Adding an entry

Entries are grouped by topic, not by date. Put a new entry at the end of the section it belongs to, so that PRs on different topics edit different parts of the file. Add a section, in the order of the contents below, only when no existing one fits. Each entry is a `###` heading followed by **Decision**, **Rationale** and **Alternatives considered**; add the issue or PR number to the heading when there is one. When an entry supersedes another, say so in the new one and leave the old one in place.

## Contents

- [Sample Sheet](#sample-sheet): Columns, naming and validation of the sample sheet.
- [Pipeline Architecture](#pipeline-architecture): How the workflow is split into files, directories and rerun points.
- [CLI Wrapper (`epicc`)](#cli-wrapper-epicc): The `epicc` command, its options and how it drives Snakemake.
- [Configuration](#configuration): The options file and its naming.
- [Conda Environment Strategy](#conda-environment-strategy): Which tools share an env, and why.
- [Reference Genomes and Annotations](#reference-genomes-and-annotations): Genome entries, values computed from the reference, annotation files and motif databases.
- [Data Acquisition](#data-acquisition): Getting reads and reference files.
- [Sample Registration and the Sample Cache](#sample-registration-and-the-sample-cache): Sample UIDs and the per-sample work done under them, one entry per data type.
- [Read Trimming and Alignment](#read-trimming-and-alignment): Trimming, aligners and their settings, shared by the data types.
- [ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq](#chip-seq-cutrun-cuttag-and-atac-seq): Peaks, differential peaks and motifs.
- [RNA-seq](#rna-seq): Counting, duplicates and differential expression.
- [Small RNA](#small-rna): Structural RNA depletion, sizes, ShortStack and differential clusters.
- [DNA Methylation](#dna-methylation): Bisulfite and direct methylation analysis.
- [Plots: Labels, Colours and Order](#plots-labels-colours-and-order): What every plot shows for a sample, and in which order.
- [Plots: Heatmaps and Profiles](#plots-heatmaps-and-profiles): The move from deeptools to R, matrices, scales, heatmaps and metaplots.
- [Plots: UpSet and PCA](#plots-upset-and-pca): Overlap and sample-similarity plots.
- [Sample Sheet and Options Builder](#sample-sheet-and-options-builder): `tools/epicc-builder.html`.
- [Performance and Disk Usage](#performance-and-disk-usage): Intermediate files, temp outputs and streaming.
- [Testing Strategy](#testing-strategy): Test organisms and test tiers.

---

## Sample Sheet

### Sample_ID as the primary filesystem identifier

**Decision**: Each row in the sample sheet carries a user-assigned `Sample_ID` that serves as the filename stem for all per-replicate outputs (e.g. `final__WT_H3K9me2_rep1.bam`).

**Rationale**: The previous scheme constructed a compound name from six fixed columns (`data_type`, `line`, `tissue`, `sample_type`, `replicate`, `ref_genome`) and then deconstructed it with regex throughout the pipeline. This created fragility: any field containing a double-underscore or unexpected character could corrupt the name, and adding a new field required changing every rule that parsed the name. Using `Sample_ID` as an opaque token eliminates construction/parsing entirely. Wildcards in rule patterns bind directly to Sample_ID.

**Alternatives considered**: Keeping the compound name but centralizing its construction and parsing in one module. Rejected because it still requires all six fields to be present for every assay type (many fields are meaningless for RNA-seq or WGBS), and regex-based parsing is inherently fragile.

### Sample_ID is derived from the row, not stored (#91)

**Decision**: The sample sheet has no `Sample_ID` column. `derive_sample_id` (`sample_sheet.py`) builds it as `{level values}_{tag}_{Replicate_ID}` joined with `_`, where the tag is `ChIP_`, `CR_` or `CT_` + `IP_target` for ChIP, CUT&RUN and CUT&Tag (control rows included, e.g. `WT_ChIP_Input_rep1`), and an assay short name (`RNA`, `sRNA`, `WGBS_nd`, …) otherwise. `read_sample_sheet` adds it as the first column before the genome explode, so the rest of the pipeline (which still keys on `Sample_ID` / `mapped_name`) is unchanged. The builder mirrors the rule (`deriveSampleId`), shows the ID read-only, never exports it, and offers `Control` as a strict pick list of derived IDs that follows a row when an edit renames it. Two rows that derive the same ID for one genome are a validation error naming both rows and the fix. A sheet that still has a `Sample_ID` column is rejected with an error naming the fix; the sheets in the repo were converted in the same change. There is no compatibility layer. This supersedes the "user-assigned" part of the previous entry; the ID is still the opaque filesystem token it describes.

**Rationale**: A typed ID could disagree with the metadata it names. A hand-edited name could also collide with another row, contain `__`, or carry unsafe characters, and the builder's "freeze the suggestion once edited" flag was exactly how such names got in. The rule extends the builder's previous suggestion pattern, which reproduced the existing IDs of the ATAC, RNA, sRNA and mC-assay rows, so those results trees are untouched. Every pulldown assay carries an assay tag in front of its IP_target: without one, a CUT&RUN, a CUT&Tag and a ChIP of one target collide. ChIP takes the tag `ChIP` too, rather than being the untagged default, so every pulldown name states its method and none is special-cased. **Cost:** every ChIP sample is renamed (`WT_H3K9me2_rep1` → `WT_ChIP_H3K9me2_rep1`, Inputs and WCEs included), so per-sample files in an existing results tree no longer match what the pipeline asks for, and every ChIP sample reruns from download onward on its next run. Analysis-level names (`ChIP_broad__WT__H3K9me2__G`) do not change, but they are rebuilt from the rerun replicates. The pombe dry-run plans the same 269 jobs as before, with the ChIP sample names as the only difference. Genome, Peak_type, Read_files, Read_layout, Control and Comments are excluded because they describe the analysis or the file location, not the library. That lets one row map to several genomes under one name, and it is the seam the per-sample UID proposal (`sample-uid-cache.md`) needs: there, identity comes from the read content, and Sample_ID is only the human-readable label the symlink layer maps onto. Until that lands, editing a field the ID is built from renames the sample and reruns its per-sample steps, just as a manual rename did before. Collisions are an error rather than auto-suffixed (`_2`), because a suffix depends on row order and would rename samples when rows move.

**Alternatives considered**: (1) Honouring an old `Sample_ID` column as a per-row override, or ignoring it and translating Controls that name its IDs. Either keeps old sheets running, but it is a compatibility layer to maintain, against the project's policy of carrying no backward-compatibility code before the Bioconda release; rejected in review. (2) Validating the column against the derived value. Rejected: it keeps the column in the schema for no gain. (3) Including Genome or Read_layout in the ID. Rejected: Genome breaks the one-download-per-library split (#39), and either would rename every existing sample. (4) Control as a row reference (row number or `IP_target` of the same Levels/Replicate). Rejected as ambiguous and fragile under row moves; the derived ID is human-readable and stable.

### Analysis-level names are derived, not stored

**Decision**: Merged-replicate (analysis-level) filenames are computed from group fields as `{Assay}__{levels_label}__{IP_target}__{Genome}`, with empty parts omitted so non-ChIP assays do not produce `____` in their paths.

**Rationale**: Analysis-level names need to be deterministic and human-readable, but they are fully derivable from sample metadata and should never be specified by the user. Deriving them keeps the sample sheet minimal while ensuring that replicates with identical metadata always resolve to the same analysis group.

**Alternatives considered**: Storing an explicit analysis group column. Rejected because it would require users to keep this column consistent with the other metadata fields, creating a validation burden and a new source of user error.

### `Levels` column for arbitrary experimental factors

**Decision**: Experimental conditions are encoded as comma-separated `factor:level` pairs in a single `Levels` column (e.g. `genotype:WT,tissue:root`). All samples in a run must have the same factor names and count.

**Rationale**: The old format had fixed `line` and `tissue` columns, which could not represent designs with a single factor, three or more factors, or factor names other than genotype and tissue. The `Levels` approach is schema-free while remaining machine-parseable. The factor names improve readability and allow the epicc-builder app to render dynamic per-factor columns for data entry.

**Alternatives considered**: Multiple fixed columns with a naming convention (e.g. `Factor1`, `Factor2`). Rejected because it shifts the schema negotiation problem from the pipeline to the user while providing no additional flexibility.

### Explicit control linking via a `Control` column

**Decision**: The `Control` column in each IP sample row must contain the `Sample_ID` of its corresponding input or whole-cell extract sample. Control chaining (a control pointing to another control) is forbidden.

**Rationale**: The previous pipeline assigned controls by matching `sample_type == "Input"` within the same group. This made it impossible to use different controls for different marks, or to use a whole-cell extract (WCE) with a name other than "Input". Explicit linking also means the relationship is self-documenting and survives any renaming of samples.

**Alternatives considered**: Keeping implicit matching by name convention. Rejected because it cannot handle multiple control types in the same experiment (Input, WCE, IgG) or different controls per mark.

### Peak type from an explicit column, not from the IP_target name

**Decision**: Peak type comes from the `Peak_type` column (`broad` for histone-domain marks, `narrow` for transcription factors and sharp marks). The IP_target name is not inspected to determine it.

**Rationale**: The original approach pattern-matched `IP_target` strings against a regex list in the options file. This required users to maintain the regex list and could silently mis-classify marks not in it. An explicit column makes the decision explicit at sample-sheet entry time and eliminates the regex config entirely.

**Alternatives considered**: (1) Retaining the regex approach. Rejected because it is error-prone for novel marks and obscures the setting from the sample sheet. (2) Encoding it in the Assay token (`ChIP_broad`), which is what shipped first. Rejected because it conflates an analytical parameter with an experimental invariant: the assay records what happened at the bench and cannot change, while peak type is a choice that can be revisited on the same libraries.

### No backward compatibility with old-format sheets

**Decision**: The sample-sheet format is a clean break from the old one; old-format detection was removed from the validation code. A migration script was provided for a time and then dropped ahead of 1.0.0 — see "No legacy assay tokens" below.

**Rationale**: Maintaining dual-format support would require the validation and parsing code to branch on format detection, and the old format could not be reliably detected by column names (old sheets did not always include headers).

### No legacy assay tokens

**Decision**: Ahead of 1.0.0, the combined assay tokens (`ChIP_broad`, `CUT_RUN_narrow`, …) are no longer accepted in a sheet's `Assay` column, the builder no longer splits them on import, and `scripts/migrate_sample_sheet.py` is removed. `Assay` takes the method only; `Peak_type` carries broad/narrow.

The combined tokens remain as an **internal** representation: `add_compat_columns` folds `(Assay, Peak_type)` into one via `combine_assay_peaktype` and writes it back over the `Assay` column, and `ASSAY_TO_ENV`, `ASSAY_TO_PEAKTYPE` and the analysis-name builder all key on that form. They are listed in `_COMBINED_PEAK_ASSAYS`, not in `VALID_ASSAYS`.

**Rationale**: Dual-form input meant two ways to express one thing, and the validation code carried a branch whose only job was to tell users which form to switch to. A 1.0.0 release is the point to require the canonical form. Keeping the combined token internally is unrelated to back-compat — it is the key that output paths and env lookups are built from, and removing it would rename every ChIP output.

**Alternatives considered**: Removing the combined token throughout and keying lookups on `(Assay, Peak_type)` pairs. Rejected for this release: it renames every post-alignment ChIP path on top of the rename already coming from the Genome split, for no user-visible gain.

---

## Pipeline Architecture

### Sample-sheet logic centralized in `workflow/scripts/sample_sheet.py`

**Decision**: All functions for reading, validating, and querying sample metadata live in a single module (`sample_sheet.py`). The Snakefile imports from this module and calls a small set of well-defined functions rather than implementing parsing logic inline.

**Rationale**: Before the refactor, approximately 130 lines of sample-sheet parsing logic were embedded in the Snakefile, interleaved with rule definitions. This made the logic untestable in isolation and difficult to reason about. Centralizing it in an importable module enables unit testing of every parsing and validation function against in-memory DataFrames, independent of Snakemake.

### Modular rule files organized by assay type

**Decision**: Rules are split across eight `.smk` files, one per assay type, plus `environment_setup.smk` and `sample_download.smk`. The main Snakefile orchestrates inclusion and does no analysis work itself.

**Rationale**: A monolithic Snakefile becomes unnavigable as the number of assays grows. Per-assay rule files make it straightforward to locate rules, understand dependencies within an assay, and modify one assay's logic without risk of affecting others. The main Snakefile serves as an index and configuration point.

### Results directory organized by environment, not by assay

**Decision**: Output files go to `results/{env}/` where `env` is a coarser grouping than assay: `ChIP` serves both `ChIP_broad` and `ChIP_narrow`; `RNA` serves both `RNAseq` and `RAMPAGE`; `mC` serves `WGBS`, `WGBS_nd`, `PBAT`, `EMseq`, and `dmC`.

**Rationale**: Assays within the same environment share tools, conda environments, and downstream analysis steps (peak calling for both broad and narrow ChIP, differential expression for both RNAseq and RAMPAGE). Grouping their outputs together simplifies combined analysis rules that aggregate across replicates or marks, and reduces the number of top-level directories a user needs to navigate.

### Checkpoint files for analysis-level rerun control

**Decision**: Analysis-level steps (peak calling, differential expression, DMR calling, combined plots) write empty sentinel files to `results/{env}/chkpts/`. Deleting a checkpoint file forces that analysis to rerun on the next pipeline invocation.

**Rationale**: Snakemake re-runs rules when inputs are newer than outputs. For analysis-level rules that aggregate across many samples, the inputs include all mapped BAMs, all peak files, and configuration parameters. Any upstream change — adding a new sample, adjusting a parameter — would otherwise trigger rerunning all downstream combined analysis. Checkpoint files decouple the re-run decision from file timestamps, giving users explicit control over which analyses to regenerate.

---

## CLI Wrapper (`epicc`)

### Python script with subcommands, not a bash wrapper

**Decision**: The `epicc` CLI wrapper is a Python script using `argparse` subcommands (`run`, `dry-run`, `validate`, `profile`, `clean`). It constructs and invokes snakemake as a subprocess, mapping user-friendly flags to snakemake's `--config`, `--configfile`, `--profile`, and other arguments. Arbitrary snakemake arguments can be passed through via `--` separator.

**Rationale**: Python is consistent with the rest of the codebase (Snakefile, sample_sheet.py, profiler). `argparse` provides structured subcommands with auto-generated help text and type validation — all cumbersome in bash. The wrapper needs to read YAML config files (PyYAML already in the conda env) and may integrate more tightly with pipeline internals over time. Using `subprocess.run()` (not `os.exec`) allows the wrapper to capture exit codes and print post-run summaries.

**Alternatives considered**: (1) Bash wrapper script. Rejected due to poor YAML support, verbose argument parsing, and divergence from the Python codebase. (2) Click instead of argparse. Rejected as an unnecessary dependency — argparse is in the standard library and sufficient for this use case. (3) `--smk` flag for snakemake passthrough. Rejected in favor of the standard POSIX `--` separator, which is more intuitive and doesn't require a custom flag.

### Configurable output directories via dual-context path replacement

**Decision**: Hardcoded `results/` and `genomes/` path prefixes were replaced across all 9 pipeline files (827 lines) using two different patterns depending on context. In Python context (input/output directives, expand calls, params lambdas), a `RESULTS_DIR`/`GENOMES_DIR` variable derived from `config["output_dir"]`/`config["genome_dir"]` is used with f-string wrapping. In shell blocks (triple-quoted `shell: """..."""`), Snakemake's native `{config[output_dir]}`/`{config[genome_dir]}` substitution is used. Defaults are `"results"` and `"genomes"` for full backward compatibility.

**Rationale**: Shell blocks in Snakemake are not Python code — they are template strings where `{...}` patterns are substituted by Snakemake at runtime. Converting shell blocks to Python f-strings (prefixing with `f` and doubling all existing `{wildcards.x}`, `{params.x}`, `{input}`, `{output}`, etc.) would require hundreds of additional changes and make shell blocks harder to read. The `{config[key]}` syntax is natively supported in Snakemake shell blocks alongside other substitutions, providing a clean solution with no extra infrastructure (no `params:` injection needed).

**Alternatives considered**: (1) Symlinks (`results/` → target directory). Rejected: fragile, breaks on move, doesn't support concurrent runs with different output directories. (2) `workdir:` directive. Rejected: changes CWD for all rules, breaks relative paths in config. (3) Passing directory via `params:` in each rule. Rejected: would require adding `results_dir=RESULTS_DIR` to params in every rule with a shell block — more invasive and error-prone than `{config[key]}`. (4) Converting shell blocks to f-strings. Rejected: requires doubling all existing `{...}` patterns in shell blocks, hurting readability for minimal benefit.

### Execution mode auto-detection

**Decision**: When neither `--profile` nor `--cores` is specified, the wrapper auto-detects SLURM by checking for `sbatch` in PATH. If found, it uses `profiles/slurm`; otherwise it runs locally with half of `nproc` cores.

**Rationale**: Users shouldn't need to remember different invocations for different environments. The explicit `--profile` and `--cores` flags serve as overrides for non-standard setups. This pattern matches the existing `validate_pombe.sh` script.

### One genome per run, and per-run TE files (`--ref-genome`, `--te-file`)

**Decision**: `epicc run`/`validate --ref-genome GENOME` sets a new `only_genome` option that drops every exploded sample-sheet row for any other genome (`restrict_to_genome`, applied before `check_table` and `check_genome_config`). `epicc output` sets it from its own `--ref-genome`. `--te-file PATH` writes `genomes.<GENOME>.alt_te_file` into the merged options file; the genome is `--ref-genome`, or the sheet's only genome, and anything else is an error. An `alt_te_file` is prepared as `<GENOME>__TE_file_<tag>.bed` and analysed under the target name `all_TEs_<tag>`, the tag taken from its file name (`workflow/scripts/te_files.py`); the options-file `te_file` keeps `<GENOME>__TE_file.bed` and `all_TEs`. The alternative rule records its source in `<GENOME>__TE_file_<tag>.source`, and a later file whose name gives the same tag but whose path differs gets the tag plus 8 hex digits of the path's SHA-1. An `alt_te_file` equal to `te_file` gets no tag. `check_te_file`'s shell moved into a shared `TE_PREP_SHELL` string, byte-identical to before, so existing TE files are not re-prepared by the code rerun-trigger. `--te-file` does not turn on `te_analysis`, but in `epicc output --plot-type browser` it does turn on `browser_TE_file`.

**Rationale**: A TE annotation is species-specific, so a CLI TE file can only mean one genome, and it is only unambiguous when the run is about one genome. Filtering before validation means a sheet listing `B73,W22` can be run for B73 without a W22 entry in the options file, which is the point of asking for one genome (issue #98). The genome key is written as a tuple path, not a dotted one, because genome names may contain dots. The CLI TE file is tagged rather than written over `te_file` because each genome has one prepared TE file and every TE output (about 20 heatmaps and profiles, the sRNA counts and checkpoint) names the target `all_TEs` with no trace of which annotation it used: swapping the source makes Snakemake re-prepare the file, so a run with `--te-file` followed by one without it would redo all TE analyses twice, which takes hours on large genomes, and leave whichever results ran last under the shared names.

**Alternatives considered**: (1) A `--te-file GENOME=PATH` form taking several genomes. Rejected as more syntax for a case the options file already covers. (2) Filtering targets, not samples, by genome. Rejected: every genome's config would still be validated and parsed, so an unconfigured genome would still stop the run. (3) Writing the CLI TE file over `te_file`, or tagging only the prepared file with a fixed suffix such as `_cli`. Rejected: a fixed suffix stops the options-file TE file being rebuilt but two different CLI files still share one name, and the downstream `all_TEs` outputs would still rerun whenever their input changed. (4) Always tagging with a hash of the path. Rejected for unreadable names (`all_TEs_3fa1c2d9`); the hash is only the fallback for a name clash. (5) Offering `--te-file` on `epicc output --plot-type browser` only. Rejected: issue #98 asked for it on `run`.

### Extra browser tracks are a list option, set from the CLI through the merged options file

**Decision**: `browser_extra_tracks` is a list of BED paths or `{file, label, color}` mappings, normalized by `workflow/scripts/browser_extra_tracks.py` (labels from file names, colours from a fixed palette). `epicc output --extra-tracks a.bed,b.bed [--extra-tracks-labels …] [--extra-tracks-colors …]` replaces the list for that run through the temp merged options file, since `--config` cannot express a list of mappings. `prep_browser_on_region` clips each file to the locus and writes an `extra_tracks__*.txt` table that `R_browser_plot.R` reads as its 8th argument. The plot script now always gets the highlight files, empty when there are none.

**Rationale**: The browser rules are also reached from a full run, so the setting belongs in the options file, with the CLI flags as a per-run override; one normalizer keeps the CLI's early errors and the workflow's startup check identical. Features are clipped, not just filtered, because Gviz plots the union of every track's range, so one feature reaching past the locus zoomed the plot out (seen with a multi-megabase sRNA cluster on hg38 chr21). Labels go through a shell loop, so tabs, quotes, `$`, backticks and backslashes are rejected instead of escaped.

**Alternatives considered**: (1) CLI flags only, with no options key. Rejected: full runs could not use the tracks. (2) Passing tracks to the R script as more positional arguments. Rejected: a manifest file keeps the argument list fixed whatever the number of tracks.

### epicc merges a user profile's per-rule resources over the workflow profile

**Decision**: When the `--profile` in use sets `set-resources:` or `set-threads:`, `epicc run/validate/output` write a copy of the workflow profile with those entries merged in, rule by rule and resource by resource, the user's winning. They pass that copy as `--workflow-profile`. It lives under the run directory's `.snakemake/epicc/`, is removed at exit, and stale copies are pruned like the merged options file. The profile is found the way Snakemake finds it: a directory, else a name under the XDG config dirs; `config.v8+.yaml` before `config.yaml`. Both the mapping form and the CLI-style list form of the two keys are read.

**Rationale**: #131: a copied SLURM profile with `set-resources: {rule: {runtime: "4d"}}` had no effect, and only editing the workflow profile worked (a partition change too). Snakemake reads `--profile`, then `--workflow-profile`, and takes an option set in both whole from the latter. `profiles/default` sets resources and threads for every rule, so a user profile's per-rule block never survived, while the shipped SLURM template tells users to put overrides exactly there. Merging per key keeps the shipped tuning for everything the user didn't touch.

**Alternatives considered**: (1) Documenting "edit the workflow profile instead". Rejected: users would fork a file the repo updates, and their per-cluster settings belong in the cluster profile. (2) Not passing the workflow profile when a user profile is given. Rejected: the user's profile would then have to restate resources for every rule. (3) Passing the overrides as `--set-resources` on the command line. Rejected: long command lines, and `--set-resources` from the CLI also replaces the whole option rather than merging into it.

---

## Configuration

### "Options file" replaces "config file" for the pipeline YAML

**Decision**: The pipeline's main YAML configuration file was renamed from `config/config.yaml` to `config/epicc-options.yaml`, and all references to "config file" in documentation, code comments, and error messages were changed to "options file". Test config files were similarly renamed (e.g. `test_config_pombe.yaml` → `test_options_pombe.yaml`). The `config/` directory name, Snakemake's `--configfile` CLI flag, and profile config files (`profiles/slurm/config.yaml`) were left unchanged.

**Rationale**: "Config" is overloaded in the Snakemake ecosystem — the pipeline's main YAML, the SLURM profile YAML, and Snakemake's own configuration all use `config.yaml`. Calling the pipeline's YAML the "options file" clarifies that a complete run configuration is the composite of a sample sheet and an options file, and eliminates confusion with profile configs. The `epicc-` prefix in the filename makes the file self-identifying when it appears outside the repository context.

**Alternatives considered**: Renaming to `pipeline.yaml` or `settings.yaml`. Rejected because "options" better conveys user-tunable parameters, and the `epicc-` prefix ties it to the pipeline identity. Renaming the `config/` directory was considered but rejected because it would break Snakemake's default config path resolution and add unnecessary churn.

---

## Conda Environment Strategy

### Consolidate to the minimum number of environments consistent with dependency conflicts

**Decision**: Eight conda environments were reduced to five by merging environments that shared an R/Bioconductor stack and had no package version conflicts.

| Env file | Serves |
|---|---|
| `epibutton.yaml` | base utilities, combined analysis, upset plots |
| `epibutton_chip.yaml` | ChIP-seq and ATAC-seq |
| `epibutton_rnaseq.yaml` | RNA-seq and small RNA-seq |
| `epibutton_mc.yaml` | bisulfite mC and direct methylation (dmC) |
| `epibutton_idr.yaml` | IDR only |

**Rationale**: The original eight environments contained significant redundancy: `r-base` installed three times, `bedtools` five times, `samtools` four times, and the common R visualization stack (dplyr, ggplot2, RColorBrewer) four or five times. The estimated total footprint was ~32 GB. Consolidating environments with compatible dependency trees reduces the installation footprint by roughly 3-4.5 GB and shortens initial setup time.

**Alternatives considered**: Merging all analysis tools into a single environment. Rejected because IDR requires `numpy <= 1.19` (due to deprecated `np.int`), which would conflict with numpy versions required by other tools. Merging ChIP tools into the base environment was also considered but rejected because bowtie2 + MACS2 + MaNorm represent a clean functional grouping with minimal overlap gain.

### IDR environment remains isolated

**Decision**: `epibutton_idr.yaml` is kept as a standalone environment pinned to `numpy <= 1.19`.

**Rationale**: The `idr` package depends on a numpy API (`np.int`) removed in numpy 1.20. Patching IDR upstream or using a compatibility shim was considered less portable than simply isolating the environment. Since IDR is run in a single rule, the isolation cost is low.

### `r-remotes::install_github` hack eliminated

**Decision**: The R upset plot scripts previously called `remotes::install_github("krassowski/complex-upset#212")` at runtime to work around a ComplexUpset incompatibility with ggplot2 4.0. This was removed; the conda-distributed `r-complexupset` package already incorporates the fix.

**Rationale**: Runtime installation of R packages inside a Snakemake rule is fragile (requires internet access from compute nodes, fails on air-gapped clusters, and makes the environment non-reproducible). The workaround was only necessary because the conda package lagged behind the fix; once the conda package was updated, the hack had no remaining purpose.

### Conda package tarball cleanup in SLURM profile

**Decision**: `conda-cleanup-pkgs: tarballs` is set in `profiles/slurm/config.yaml`. Orphaned environment cleanup (`--conda-cleanup-envs`) is documented as a manual maintenance step, not automated inside pipeline runs.

**Rationale**: Cleanup of orphaned environments changes which environments Snakemake considers valid and cannot be safely run concurrently with an active pipeline execution. Tarball cleanup is safe to automate because it only removes cached source archives after installation is complete.

### R plotting rules get their own conda env

**Decision**: The packages the R plots and scales need (r-data.table, r-jsonlite, r-scales, r-ggplot2, bioconductor-complexheatmap, plus python and gzip) go in a new env, `workflow/envs/epibutton_plots.yaml` (`CONDA_ENV_PLOTS`). `epibutton.yaml` is left unchanged. `computing_matrix_scales` moves to the new env now, and each plot rule follows when R starts drawing it.

**Rationale**: `epibutton.yaml` is shared by 38 rules: 11 genome-prep, 6 download and trim, and 21 combined-analysis. Snakemake's software-env rerun trigger reruns every job whose env definition changed, and everything downstream of it. Adding four plotting packages there would have rerun genome prep, downloads and trimming on every resumed run. A separate env limits a plotting-package change to plotting jobs. `computing_matrix_scales` needs only `python3`, `Rscript` and `gzip` once it runs in R, so it fits the new env completely. A dry-run against an existing run showed no rerun reason changed for any job except that rule.

**Alternatives considered**: (1) Adding the packages to `epibutton.yaml`, as phase 1 first did. Rejected for the reruns above. (2) Moving every R-drawing rule (UpSet, stats, browser) to the new env now. Deferred: they need packages the new env doesn't have yet (ComplexUpset, Gviz, ...), and moving them gains nothing until they change.

---

## Reference Genomes and Annotations

### Genome config namespaced under `genomes:` with inlined species parameters

**Decision**: All reference genome blocks in `epicc-options.yaml` are namespaced under a `genomes:` key. Species-level parameters (`star_index`, `genomesize`, `ncbiID`, `genus`, `go_database`) that were previously in separate top-level species blocks are inlined into each genome entry. Rule files access genome config via `config["genomes"][ref_genome][field]`. A backward-compatibility shim in the Snakefile auto-migrates old bare-key format configs at startup with a deprecation warning. Startup validation (`check_genome_config()`) verifies that every genome referenced in the sample sheet has the required fields for its assay types.

**Rationale**: The previous layout placed genome blocks as bare top-level keys alongside unrelated config (e.g. `ColCEN:` at the same level as `quality_threshold:`). Species parameters required a fragile two-hop lookup pattern: `config[config[ref_genome]['species']][field]`. This was error-prone (a typo in the `species` field silently broke all downstream lookups), hard to validate at startup, and confusing for new users. Namespacing under `genomes:` makes the config self-documenting, inlining eliminates the indirection, and startup validation catches missing fields before rule execution.

**Alternatives considered**: (1) Keeping the two-level genome + species separation but namespacing both. Rejected because the indirection provided no real benefit — each genome already needed a unique species mapping, and most species blocks were used by exactly one genome. (2) Removing the `species` field entirely. Rejected because it still serves a documentation purpose and is used in the GO database naming convention.

### Auto-computed genomesize and STAR index from reference FASTA

**Decision**: `genomesize` (MACS2 `-g` effective genome size) and `star_index` (`--genomeSAindexNbases`) are computed automatically from the reference FASTA by a `compute_genome_stats` rule in `environment_setup.smk`. The rule produces `genomes/{ref_genome}/genome_stats.json` containing total bases, N bases, effective size, and STAR SA index nbases. Consumer rules (MACS2 peak calling, STAR index building) read the computed values from the JSON file at execution time. User-provided values in the options file take precedence (override check in shell blocks via params).

**Formulas**:
- `genomesize` = total bases − hard-masked (N/n) bases. This is appropriate for MACS2 `-g`, which needs the effective (non-N) genome size. Softmasked (lowercase) bases are NOT subtracted: they represent mappable repeats and should be included in the effective size.
- `star_index` = `min(14, floor(log2(totalBases) / 2 - 1))` per the STAR manual recommendation.

**Rationale**: Both values are fully derivable from the reference FASTA. Requiring users to specify them manually was error-prone (the S. pombe test case had an incorrect `star_index` of 11 instead of the correct 10) and created an unnecessary barrier for adding new genomes. The override mechanism preserves backward compatibility and allows expert users to tune values.

**Design**: The stats are computed in a dedicated rule (not a params lambda) because Snakemake params lambdas run at DAG time before execution, so they cannot read files produced by other rules on a fresh run. The `genome_stats.json` file is added as an input to consumer rules, ensuring proper dependency ordering. The shell block checks for a config override first (via a params lambda using `.get()`), falling back to the JSON file read only when no override is provided.

**Alternatives considered**: (1) Computing uniquely-mappable-regions for genomesize. Rejected because it is computationally heavyweight, read-length-dependent, and provides only marginal benefit for MACS2 peak calling. (2) Computing in a Python script imported at DAG time. Rejected because it would require the FASTA to exist before DAG resolution, breaking clean builds. (3) Using a checkpoint rule. Rejected as unnecessarily complex; a standard rule with input dependencies achieves the same effect.

### Auto-resolved NCBI TaxId and auto-derived GO database name

**Decision**: The NCBI TaxId (`ncbi_taxid`, renamed from `ncbiID`) is auto-resolved at pipeline runtime from genus+species using `ncbi-datasets-cli`. The GO database name is auto-derived as `org.<G><species>_<GenomeName>.eg.db` (e.g. `org.Athaliana_ColCEN.eg.db`). Both the `ncbi_taxid` and `go_database` config fields are no longer required — `ncbi_taxid` can be set as an optional override, and `go_database` is removed entirely.

**Rationale**: Both values are fully derivable from genus, species, and genome name. Requiring users to look up TaxIds manually and construct GO database names was error-prone and created unnecessary data entry. The genome-name suffix in the GO database name prevents collisions when multiple reference genomes share the same binomial (e.g. two maize assemblies). The `resolve_taxid` rule follows the same pattern as `compute_genome_stats`: produce a JSON file consumed as input by downstream rules, with user-provided values taking precedence.

**Design**: A new `resolve_taxid` rule in `environment_setup.smk` produces `genomes/{ref_genome}/taxid.json`. When `ncbi_taxid` is set in config (and is not `<auto>`), the override is written directly. Otherwise, `datasets summary taxonomy taxon "{genus} {species}"` is called. If the lookup fails, the JSON contains `null` and a warning is emitted — dependent analysis (GO) will fail at the R script stage with a clear error. The `create_GO_database` rule reads the TaxId from the JSON file at execution time.

**Alternatives considered**: (1) Looking up TaxId at DAG time via a params lambda calling `subprocess`. Rejected for the same reason as genome stats — it would require network access during DAG resolution and fail on air-gapped nodes. (2) Keeping `go_database` as an optional override. Rejected because no use case was identified for a user-specified name that deviates from the convention, and removing it simplifies the config surface.

### Auto-derived GTF from GFF via gffread

**Decision**: When `gtf_file` is omitted or set to `<auto>` in the genome config, the `check_gtf` rule automatically derives the GTF from the GFF using `gffread -T`. User-provided GTF paths continue to work as overrides. `gtf_file` is no longer a required field in startup validation.

**Rationale**: The GTF is only consumed by STAR indexing (`make_STAR_indices`), and is fully derivable from the GFF annotation that users must already provide. Requiring both files was a common source of setup friction — users had to manually run `gffread` before starting the pipeline. Since the conversion is deterministic and fast, auto-deriving it follows the same pattern as `genomesize`, `star_index`, and `ncbi_taxid`: compute by default, allow override.

**Design**: The `check_gtf` rule takes the GFF as an input (creating a dependency on `check_gff`), reads the `gtf_file` config value via `.get('gtf_file', '<auto>')`, and branches: user-provided paths are validated and copied/decompressed as before; `<auto>` triggers `gffread -T`. An empty-output guard catches GFF files that gffread cannot convert (e.g. non-standard GFF formats) and directs users to supply a GTF explicitly. `gffread` (bioconda) was added to the `epibutton.yaml` conda environment.

**Alternatives considered**: (1) Using a checkpoint rule. Rejected as unnecessary — a standard rule with an input dependency on the GFF achieves the same ordering. (2) Running gffread unconditionally and ignoring user GTF files. Rejected because some users have curated GTF files with modifications not present in their GFF (e.g. additional transcript annotations).

### GFF3-to-BED conversion for TE annotations

**Decision**: The `check_te_file` rule accepts `.gff3(.gz)` and `.gff(.gz)` files in addition to `.bed(.gz)`. GFF3 input is automatically converted to BED6 format using awk, extracting the `ID=` attribute from column 9 as the name (column 4). The existing BED uniqueness validation runs on the output regardless of input format.

**Rationale**: The Col-CEN reference genome distributes TE annotations in EDTA GFF3 format (`t2t-col.20201227.fasta.mod.EDTA.TEanno.gff3.gz`). Requiring users to pre-convert GFF3 to BED is an unnecessary manual step. Since EDTA GFF3 uses `ID=TE_homo_NNN` (already unique), the conversion is deterministic and lossless for the fields the pipeline uses (coordinates, name, strand).

**Alternatives considered**: (1) Requiring BED format only and documenting the conversion command. Rejected because it creates a manual step that blocks self-contained test cases. (2) Using `bedtools` or `gffread` for conversion. Rejected because awk is simpler, has no additional dependencies, and handles the specific GFF3→BED6 mapping needed here.

### One JASPAR database per genome, downloaded by taxonomic group

**Decision** (cahnlab/EPICC#155, from #128): the JASPAR file tomtom compares motifs with is set per genome, `genomes.<GENOME>.jaspar_db`, and downloaded rather than shipped.
- **Values:** `auto` (default), a JASPAR group (`plants`, `fungi`, `insects`, `nematodes`, `urochordates`, `vertebrates`), `all` (the all-taxa collection), a URL, or a local MEME file. A bare word that is no group is an error, not a path (`plant` is a typo far more often than a file).
- **`auto` from the existing TaxId:** a checkpoint, `resolve_jaspar_group`, reads the lineage (`parents`) of the TaxId `resolve_taxid` finds for GO, with `datasets summary taxonomy taxon`, and matches it against the six groups' TaxIds (33090, 4751, 50557, 6231, 7712, 7742). No match, or no genus/species to look up, gives `all` with a warning; a failed lookup fails the job instead, so a network error isn't kept as a choice. A null TaxId from `resolve_taxid` (which writes one on a network failure too) is looked up again from genus and species, and a TaxId NCBI doesn't recognise stops the job naming `ncbi_taxid`. `resolve_taxid` is not edited, so GO does not rerun, and a genome given a group, URL or path never runs the checkpoint.
- **Shared downloads:** group files go to `{genome_dir}/JASPAR/` under JASPAR's own names; a URL to `url_<10 hex of its SHA-1>__<basename>` there. Both are checked for a MEME header and a `MOTIF` line before they are kept.
- **Release pinned:** `jaspar_pin_release: true` (default) is JASPAR 2026, a constant in `workflow/scripts/jaspar.py`. Unpinned, the main process takes the newest release on JASPAR's API whose group files all exist and records it in `{output_dir}/.epicc/jaspar_release.json` for the cluster jobs, warning that a new release reruns tomtom. While another run holds a lock it plans with exactly what its own jobs will read, the recorded release or 2026, without querying or writing: jobs re-evaluate their inputs, so changing the record under a running run would ask them for a file it never planned, and the lock is per working directory while the record is per output directory.
- **tomtom split from meme-chip:** `compare_motifs_to_jaspar` takes the database as an input and writes the old target (`chkpts/motifs__{peak_file}.done`); `find_motifs_in_file` now ends at `chkpts/meme_chip__{peak_file}.done`. A database change reruns only tomtom. The split changes the meme-chip rule, so existing results rerun meme-chip once.
- **CLI:** `--jaspar-db VALUE` (every configured genome) or `GENOME=VALUE,...`, written as `genomes.<GENOME>.jaspar_db` through the merged options file; `--[no-]jaspar-pin-release`.
- **Old options files:** a top-level `jaspar_db` stops the run, motifs on or off, with the line to write under each genome entry (no compatibility layer before the release; see CLAUDE.md, Development Stage). The builder moves it into the genome entries on import.

**Rationale**: The shipped file was plant-only and a release behind, so any other organism needed a manual download, and one global file could not serve a sheet with genomes of several taxa. The TaxId lookup already exists for GO, so `auto` costs one more query per genome. Group files carry the release in their names, so a pinned release keeps runs reproducible and an unpinned one reruns visibly rather than silently changing results. As a rule input (not a param string), the database can come from a download rule, and splitting tomtom keeps the slow meme-chip step out of a database change.

**Alternatives considered**: (1) A warning or the all-taxa file for mixed-taxa runs. Unneeded: each motif job takes its own genome's database. (2) Resolving the group at startup in Python. Rejected: it would query NCBI on every planning run and need its own cache for cluster jobs; the checkpoint reuses `taxid.json` and runs once per genome. (3) Keeping files per genome under `genomes/<GENOME>/`. Rejected: genomes of one group would each download the same file. (4) Following the latest release by default. Rejected: a run would change whenever JASPAR publishes.

---

## Data Acquisition

### URL support for Read_files and genome config fields

**Decision**: Read_files in the sample sheet and genome config fields (`fasta_file`, `gff_file`, `te_file`) accept HTTP(S) URLs in addition to local paths and SRA accessions. URLs are downloaded via curl at rule execution time with retry logic, redirect following, and scheme restriction (`--proto '=https,http'`).

**Rationale**: Making integration test cases self-contained and reproducible requires that all inputs can be fetched from public sources without pre-staging data on local filesystems. The ColCEN test case uses GitHub-hosted genome files and modBAMs hosted on a lab web share (labshare.cshl.edu), which cannot be addressed as SRA accessions. URL support also benefits users who store data on institutional web servers or cloud storage rather than SRA.

**Design**: URL detection occurs at two levels:
1. **Sample sheet parsing** (`sample_sheet.py`): `get_seq_id_and_path()` detects `http://`/`https://` prefixes. BAM/bedMethyl URLs behave like local paths (URL string IS the path). FASTQ URLs use `seq_id="URL"` as a dispatch sentinel, analogous to `"EXPLICIT"` for local paths.
2. **Rule shell blocks**: Reference file rules (`check_fasta`, `check_gff`, `check_te_file`) and sample input rules (`get_fastq_pe/se`, `get_dmc_input`) check for URL prefixes before local file checks. Downloads use `curl --fail --location --max-redirs 5 --retry 3 --proto '=https,http'` for security and reliability.

**Alternatives considered**: (1) A pre-download step that resolves all URLs before DAG execution. Rejected because it would require network access during DAG resolution and would not integrate with Snakemake's retry mechanism. (2) Using `urllib`/`requests` in Python. Rejected because shell-level curl is consistent with the existing download patterns (ENA downloads) and available in all conda environments.

### ENA-first SRA downloads with fasterq-dump fallback

**Decision**: SRA download rules (`get_fastq_pe`, `get_fastq_se`) first attempt to download pre-compressed `.fastq.gz` files from ENA via HTTPS, falling back to `fasterq-dump` only on failure. The ENA URL is constructed deterministically from the accession using a helper script (`workflow/scripts/ena_download.sh`). The fasterq-dump fallback uses `--temp "${TMPDIR:-/tmp}"` for scratch storage, and PE mate compression runs in parallel.

**Rationale**: `fasterq-dump` writes uncompressed FASTQs (often 10-50 GB per mate) to disk, then `pigz` compresses them sequentially. ENA provides the same data pre-compressed, eliminating both the uncompressed intermediate and the compression step. This reduces peak disk usage by 2-3x and removes the I/O bottleneck of writing and reading large uncompressed files on NFS storage. The fallback ensures robustness: ENA may be unavailable, or accessions may not yet be mirrored (ENA mirrors lag SRA by hours to days). Using `$TMPDIR` for fasterq-dump scratch avoids filling shared `/tmp` and makes use of SLURM-allocated node-local storage. A dedicated `download` resource preset (8 threads) replaces the `heavy` preset (4 threads) for download rules, since both ENA downloads and pigz compression are I/O-bound and benefit from additional threads.

**Alternatives considered**: (1) Aspera (ascp) protocol for faster ENA transfers. Rejected because the IBM Aspera client is a non-trivial dependency that many HPC sites do not install. (2) ENA file-report API for URL/checksum validation. Rejected because URL construction from accession numbers is deterministic and well-documented; a failed curl cleanly signals fallback. (3) Always using fasterq-dump with `--include-technical` and piping directly to gzip. Rejected because fasterq-dump does not support stdout output, so the uncompressed intermediate cannot be avoided.

### Retrying downloads from EBI and other servers

**Decision**: curl downloads retry the failures servers actually show. `ena_download.sh` passes `--retry 10 --retry-delay 10 --retry-max-time 120 --retry-connrefused --speed-limit 1000 --speed-time 120` and runs curl with `-C -` in a loop of up to four attempts, resuming a cut transfer (curl exit 16, 18, 35, 52, 55, 56, 92) and a stalled one that has data (28); any other error, a 404 above all, fails at once so `fetch_reads.sh` goes straight to fasterq-dump. The downloads into a file with no fallback (Rfam, genome FASTA and GFF, dmC URL inputs, `fetch_reads.sh`'s URL inputs) take `CURL_RETRY` (`environment_setup.smk`): `--retry 10 --retry-delay 10 --retry-connrefused --retry-all-errors --speed-limit 1000 --speed-time 120`, without `--retry-max-time`, and never write into a pipe.

**Rationale**: From a laptop (2026-12-08) `ftp.sra.ebi.ac.uk` and `ftp.ebi.ac.uk` refused HTTPS connections in bursts lasting seconds to a minute, within one round trip (curl exit 7), the same from WSL and the Windows host, while port 80, FTP and `www.ebi.ac.uk` answered; long transfers were also cut (exit 56). 13 of the pombe run's 17 samples fell back to fasterq-dump. curl's `--retry` covers timeouts and some HTTP codes, not a refused connection, so the old `--retry 2` and `--retry 3` never fired; with `--retry-connrefused` most attempts got through, one burst lasting 50 s. `--speed-limit` turns a stalled connection into a timeout instead of a job that hangs until its time limit. `--retry-max-time` is not a cap on the time spent retrying: curl makes no retry at all once that time has passed since the first attempt began. So ENA keeps `--retry-max-time 120`, which covers such a burst but keeps a route that drops packets from costing ten connect timeouts per sample before the fallback, while its loop resumes a cut or stall later on, each curl call with a fresh window. `CURL_RETRY` has no loop, so it leaves the flag out: with it, a cut more than two minutes into a large download (a URL FASTQ, a dmC BAM, a genome FASTA) failed unretried, and a stall, detected only after `--speed-time`, was never retried. Ten tries 10 s apart still fail a wrong URL or a 404 after about two minutes of waits (a route that drops packets after about seven, each try first waiting the 30 s connect timeout). The same calls dropped their `--max-time` (2 h for URL reads and dmC inputs, 30 min for genome files): curl retries its expiry as a timeout, so a download longer than the cap restarted from zero ten times before failing, and the stall limit already catches a hung transfer. ENA serves byte ranges, so a cut multi-GB FASTQ resumes instead of starting again. `--retry-all-errors` restarts a download and truncates its output file, which is safe for a file but would send a pipe the first bytes twice.

**Alternatives considered**: (1) `--retry-all-errors` for ENA too. Rejected: a run with no FASTQ at ENA answers 404, which would then be retried for two minutes before the fallback. (2) Leaving cut transfers to curl's own retry. Rejected: curl does not count a cut transfer (exit 18 or 56) as transient, so its retry never fires on one; the loop names the exit codes it resumes on, which a test against a local server checks. curl's retry still covers refusals, timeouts and 5xx inside each attempt. (3) Plain HTTP or FTP, which did not refuse. Rejected: HTTPS protects the download in transit, and the ENA portal API already uses it. (4) Pinning `curl>=7.71` in the env YAMLs for `--retry-all-errors`. Not done: every rule env already carries a recent curl as a dependency, and a change to `epibutton.yaml` reruns every rule that shares it, genome preparation included.

---

## Sample Registration and the Sample Cache

### Samples are registered at startup and given a UID from their input data

**Decision**: Step 2 of `dev/docs/sample-uid-cache.md`. The Snakefile's main process probes each sample's inputs, without downloading them, and records a UID per sample in `<output_dir>/.epicc/manifest.json` (`workflow/scripts/sample_registry.py`, stdlib only). An SRA run is keyed on its accession, with ENA's MD5s, sizes, read count and layout recorded (NCBI confirms runs ENA lacks). A public S3 object is keyed on its ETag and size, a URL on itself and its size, and a local file on its real path and size. A probe failure stops the run (`sample_registration: on`, the default). `offline` uses no network and requires every remote input to be registered already, and `off` skips registration. `epicc register` runs it on its own. No output path uses the UID yet, and tier-2 content hashing comes in a later step.

**Rationale**: Per-sample work is most of a run's cost, and today it is keyed on Sample_ID, which since #91 is derived from Levels. A level rename therefore reruns every download and trim. Keying that work on the data (step 3) needs an identity that exists before rules are declared. Shipping registration first, with no path changes, proves the identity on real sheets and can be reverted on its own. It also moves an unreachable URL or a mistyped accession from a failed download job hours in to a startup error that lists every bad input. Probes are cached by input, so a rerun, a dry-run, a renamed sample or a cluster job (which never registers) makes no request.

**Alternatives considered**: (1) Warn instead of stopping while the UID is unused. Rejected: the failures it catches are real input problems the run would hit anyway, and a warning in startup output is easily missed. `off` and `offline` cover firewalled sites. (2) Including tier-2 hashing now. Deferred: it needs the download rules to report hashes back to the head node, and it is a separate review. (3) A registration rule or checkpoint. Rejected in the design (§7): UIDs will pick output paths, so they must exist at parse time. (4) Probing in every process. Rejected: cluster jobs re-parse the Snakefile, which would mean one network probe per input per job, and concurrent manifest writes. (5) URL-safe base64 UIDs, as first designed. Rejected: a UID could start with `-`, which `rm` and `ls` read as an option, and two UIDs differing only in case would be one directory on a case-insensitive filesystem. The UID is `s` plus lowercase Crockford base32; the leading letter also keeps an all-digit or `1e…` UID from being read as a number by pandas, YAML or R. Base32 holds 40 bits in 8 characters instead of 48, which the collision check covers.

### Per-sample ChIP and ATAC work runs in a UID tree, with links from the results directory

**Decision**: Step 3 of `dev/docs/sample-uid-cache.md`, for ChIP, CUT&RUN, CUT&Tag and ATAC. Download, trimming, FastQC and alignment run under `<output_dir>/sample_cache/<UID>/<trim digest>/<genome>/<align digest>/` (`workflow/rules/sample_tree.smk`). A digest is `t` or `a` plus 8 base32 characters of the SHA-256 of the settings that change that step's output, resolved to values. The files in `results/ChIP|ATAC/` that carry sample names are relative links into the tree, made by link rules. Tree rules take params only from the UID and the digests. The tree BAM is always kept. `sample_registration: off` now computes UIDs without the network. Cluster jobs read UIDs from the manifest. `epicc cache status` reports the tree. Other envs follow one PR at a time.

**Rationale**: Renaming a sample, which since #91 includes changing a level, reran its download and alignment. With every tree param free of names, a renamed sample's tree jobs have nothing to rerun; only its link jobs and what reads the new names run. This was verified on the pombe sheet by renaming a sample after its tree outputs existed. ChIP and ATAC come first because they share their mapping rules, and the first stage has to include the alignment: reads are `temp()` by default, so a download-and-trim-only stage would cache nothing a rename could reuse. Links can only point at kept files, because a `temp()` file whose only consumer is a link job is deleted before anything reads through the link. So under `keep_final_bams: false` the links are temp files, and the Snakefile's `onsuccess` deletes the tree BAM behind each link Snakemake removed, since Snakemake deletes only the link itself. It deletes a BAM only where `dispatch_final_bam` left a marker (a link was made) and no `final__` link under `results/` still resolves to it, so a BAM aligned by a failed run, or linked by another analysis, survives.

**Alternatives considered**: (1) Download and trim for every env first. Rejected: nothing survives a rename under default retention (above). (2) Downstream rules read the tree directly, without links. Rejected in the design (§8): `results/` would lose its readable names. (3) Adopting existing results trees into the UID tree. Rejected: no compatibility layer before the bioconda release, so existing runs realign once. (4) Making each consumer of a temp tree file also declare it, so retention could still apply to the BAM. Rejected: every consumer of `final__…bam` (peaks, bigwigs, merging, PCA, MAnorm) would need to know about the tree. (5) `ln -r` for the links. Rejected: BSD/macOS `ln` lacks it. Python's `relpath` gives the same relative target. (6) Always keeping the tree BAM, so `keep_final_bams` would not apply to ChIP/ATAC. Rejected: users who chose `false` to save space would lose that. (7) Hard links from `results/` into the tree, so both names could be plain `temp()`. Rejected: deleting the cache would free no space while a results name remained, old names after a rename would keep full copies alive, and an in-place edit through one name changes the other. (8) A cleanup in `onerror` too. Rejected: after a failure a missing link may be one that was never made, and deleting its BAM would force a realign; the next successful run cleans up. (9) A hidden `<output_dir>/.epicc/samples/`, as first built. Rejected: the cache holds the largest files of a run, and users managing storage, or looking for a sample's BAM or reports, would overlook a hidden directory. The small registration manifest stays in `.epicc/`, since nothing there needs a user's attention.

### RNA-seq per-sample work joins the sample cache, aligned by one STAR job

**Decision**: RNA-seq and RAMPAGE download, trim and align in `sample_cache/`, as ChIP and ATAC do. STAR mapping, optional deduplication, sorting, indexing and flagstat become one rule, `align_rna`. It writes `final.bam(.bai)`, `counts.tab`, `align.txt` and `flagstat.txt` to `<UID>/<t…>/<genome>/<r…>/`. The STAR settings get their own digest letter, `r`. `dispatch_rna_alignment` links the BAM and the counts into `results/RNA/`. The stats rules read the trimming and STAR reports through links and the logs from the cache. Bigwigs, replicate merging, DEGs and TSS calling are unchanged and read the links. STAR's scratch goes in a work directory inside the alignment directory.

**Rationale**: RNA-seq was the next env with an expensive per-sample stage, and it reuses the download and trim rules unchanged. Folding STAR and the filter step into one job means the unsorted STAR BAM never becomes a declared file, the same shape as `align_chip`. The digest letter is needed because both align rules write `{uid}/{tdig}/{genome}/{digest}/final.bam`: with one letter Snakemake could not tell which rule makes a directory. The GFF/GTF and `star_index` strings are in the digest because the index is built with the annotation, which changes both the spliced alignment and the gene counts. The old STAR rules kept their temp work out of `$TMPDIR` on purpose (a tmpfs `/tmp` sized off `mem_mb` cannot hold an unsorted BAM), and the work directory keeps that under `use_node_tmpdir`.

**Alternatives considered**: (1) Keeping STAR and the filter step as two tree rules. Rejected: the unsorted BAM would be a temp file of one tree rule read by another, which works, but buys nothing over one job and doubles the scheduling. (2) Constraining each align rule's digest wildcard to an explicit list of digests. Rejected: an alternation regex built from the run's digests, and a letter says what a directory holds at a glance. (3) Moving the bigwigs into the cache too. Rejected for now: they depend on `rna_tracks` settings, merged replicates make them as well, and they are rebuilt from the BAM in minutes. (4) STAR scratch in `$TMPDIR`. Rejected: under `use_node_tmpdir` it would land on node `/tmp`, which the old rules avoided deliberately.

### Bisulfite mC joins the sample cache, with alignment and extraction as separate jobs

**Decision**: WGBS, WGBS_nd, PBAT and EMseq download, trim, align and extract under `sample_cache/`, as ChIP, ATAC and RNA do. `align_bismark` runs Bismark, `deduplicate_bismark` and `bam2nuc`, writing to `<UID>/<t…>/<genome>/<b…>/`. `extract_bismark` runs `bismark_methylation_extractor`, writing to `<b…>/<x…>/`. Each job has its own digest. `dispatch_mc_alignment` links the CX report where every mC step already reads it; `link_mc_bam` links the deduplicated BAM as `mC/mapped/final__{m}.bam`, only under `keep_final_bams`. `keep_cx_reports` now defaults to true, in the options and in the `standard` tier. Under `keep_cx_reports: false`, the CX link is temp and the cached CX report is released after a successful run, as BAMs are under `keep_final_bams: false`. `release_cached` generalises the BAM release to any cached file behind a results link. `--buffer_size` is taken out of the extraction digest and reaches the job as a resource, looked up by extraction directory. dmC keeps its own rules for now.

**Rationale**: Methylation extraction takes hours and its CX reports are large. `keep_cx_reports: false` was the documented default, but the by-name rules never applied it: their `temp()` was on an intermediate they then moved, so CX reports always stayed in `mC/methylcall/`. Keeping them by default preserves what users had, and lets a renamed sample rerun nothing. Released CX reports stay available for saving space: with one job for both steps, a released CX report would make a renamed sample realign; as two jobs, it only re-extracts from the kept BAM. `--buffer_size` sits in the same `process_*` string as `--ignore_r2`, but it only sizes the extractor's sort buffer, so a memory change should neither move the output to a new directory nor rerun it: as a param it would, since Snakemake reruns a job whose params changed, while resources are no rerun trigger. It is looked up per directory because assays whose options differ only in the buffer share a digest. The BAM link is its own job so that a renamed sample, whose CX link needs only the CX report, reruns nothing after `keep_final_bams: false` released the BAM; the CX link marks the alignment directory too, so that BAM can be released without ever having had a link.

**Alternatives considered**: (1) One job, as before. Rejected: a released CX report would cost a realignment. (2) Releasing CX reports by default, as `keep_cx_reports: false` was documented. Rejected: users had in practice always kept them, and a renamed sample would re-extract for hours. (3) Including dmC. Deferred to a follow-up PR: its inputs are modBAM or bedMethyl rather than FASTQ, and it branches on a checkpoint over the input type. (4) Keeping Bismark's names (`PE__{m}.deduplicated.bam`) in `results/`. Rejected: they carry the layout and an extra directory level. `final__{m}.bam` matches the other envs, and the reports are still copied to `mC/reports/` under their old names.

### dmC joins the sample cache, routed by input name, with the pileup always kept

**Decision**: dmC (modBAM or bedMethyl) runs under `sample_cache/` with no trim level. `fetch_dmc_input` gets the input once per UID. Per genome, `prepare_modbam` claims or realigns a modBAM, `pileup_modbam` runs modkit, `import_bedmethyl` validates and places a bedMethyl, and `convert_dmc_cx` writes the CX report, each under its own digest (`m`, `p`, `i`, `c`). The route comes from the input's name at startup; the fetch job checks the content (`validate_dmc_input.py sniff`), and the checkpoint over a type marker is gone. `keep_dmc_intermediates: false` releases the aligned modBAM after a successful run; the pileup stays cached either way, and is linked into `results/` only when kept.

**Rationale**: The sample sheet already decides the type: `get_seq_id_and_path` accepts only `.bam`, `.bed.gz` and `.bedmethyl.gz` for dmC, so a checkpoint added a DAG re-evaluation and a marker file without adding information; a mislabeled file now fails in the first job, with a message naming the rule. Three jobs mean a `combine_mods` change reruns pileup and conversion without realigning, and a `methylation_contexts` change reruns only the conversion. That only holds if the pileup survives, so it is never released: it is a fraction of the modBAM's size, while recreating it costs a download, an alignment and a pileup. Read counts for the stats file are taken when the modBAM is aligned; before, the stats rule read a temp BAM that might already be gone. No cache rule takes a path into the checkout as a param or input, so modkit moved from `workflow/bin/` to `<output_dir>/.epicc/bin/modkit-<version>/`: as an input of the pileup and summary, its old path reran them whenever the checkout moved or epicc was reinstalled, and an installed epicc's directory may not be writable. The conversion's label is the UID for the same reason: the input's path as the sheet spells it can change while the UID does not.

**Alternatives considered**: (1) Keeping the checkpoint and detecting the type from content. Rejected: the name already decides, and the content check catches the mismatch. (2) One job for alignment and pileup. Rejected: a pileup setting would realign. (3) Releasing the pileup with the modBAM under `keep_dmc_intermediates: false`. Rejected: a context change would then redo everything. (4) A trim-like level for dmC. Rejected: nothing to trim. (5) Keeping modkit in the checkout behind `ancient()`. Rejected: `ancient` ignores mtimes, but a changed input path still reruns the job.

### sRNA joins the sample cache: deduplication shared, depletion and ShortStack per genome

**Decision**: sRNA downloads and trims in the sample cache like the other envs. NEXTflex deduplication (`deduplicate_srna`) runs once per trimmed read set, in the trim directory's `nextflex/`, with no digest: its options are fixed. Per genome, `deplete_structural_rnas` and `map_srna` (ShortStack) each run under a digest that names the reads it takes, so their directories sit side by side under the genome. ShortStack gets its read file linked under the UID, and its condensed BAM is linked into `results/sRNA/mapped/` under the old name, which the joint ShortStack run turns into its `Counts.txt` column names. The size stats read length tables written beside each read set. The by-name download and trim rules are gone. Deduplication is `seqkit rmdup -s -P` (by default seqkit also takes a read's reverse complement for a copy) on the full read, random ends included, then `seqkit subseq` and `seqkit seq -m 15`, with seqkit added to `epibutton.yaml`; the old `seqcluster collapse` was in no env, so the option could not run.

**Rationale**: Deduplication does not touch a reference, so its output is the same for every genome; keeping it shared, as the by-name rules did, avoids repeating it for a sample mapped to several genomes. Naming the read file by UID keeps sample names out of the cache, so a rename reruns only the links; the joint run reads the links, whose names are unchanged. Length tables replace the stats rule's read of the trimmed FASTQ, which is temp and gone by the time a renamed sample's stats are made. The randomers are the only thing that tells PCR copies from distinct molecules of one sRNA, so duplicates are removed before they are cut; collapsing after the cut merged 522,889 distinct molecules into 483,229 sequences on a chr21 library, and would cut each sRNA's count. seqkit is exact (all 522,889 kept, in seqcluster's order) and widely used, and no read is dropped that seqcluster kept. Adding it to `epibutton.yaml` reruns the jobs of that env once (genome prep, download and trimming, and so every alignment); that was accepted over a further env.

**Alternatives considered**: (1) One prepare job per genome (deduplication and depletion) before ShortStack. Rejected: deduplication would repeat per genome for an identical result. (2) Nesting ShortStack under the depletion directory, as dmC nests pileup under alignment. Rejected: with depletion or deduplication off, the nesting changes depth, and a digest that names its reads gives the same invalidation with one layout. (3) Keeping the depleted FASTQ, so a ShortStack setting reruns only the mapping. Rejected for now: one more FASTQ per sample and genome, against a quick bowtie2 pass. (4) Naming the cached BAM after the sample. Rejected: a rename would rerun ShortStack. (5) fastp `--dedup`, already in the env. Rejected: it compares hashes and dropped 35 of 522,889 distinct molecules, which can sink a cluster near ShortStack's 1-read-per-million seed. (6) Restoring seqcluster. Rejected: it needs `setuptools<81` (it imports `pkg_resources`) and was dropped from the env once already. (7) An awk or Python collapse reproducing seqcluster's averaged qualities. Rejected in favour of a maintained tool; ShortStack ignores qualities, so averaging changes nothing it counts. (8) seqkit in an env of its own, which would rerun nothing. Rejected: one more env.

### Per-replicate bigwigs join the sample cache; merged and fold-change tracks stay in results/

**Decision**: Each replicate's bigwig tracks are made in the sample cache, under the directory they read, in a `w` digest of the track settings and the genome (`workflow/rules/sample_tracks.smk`): ChIP and ATAC coverage under the alignment (ATAC shifts in a scratch directory first), RNA's stranded and unstranded tracks under the STAR alignment, sRNA's per-size tracks under ShortStack, and mC's per-context tracks under the CX report, bisulfite or dmC. They are linked into `results/<env>/tracks/` under the names every consumer already reads. The gene-count link moves out of `dispatch_rna_alignment` into `link_rna_counts`. Merged-replicate tracks, ChIP fold-change tracks, and ChIP/ATAC replicate tracks under `aligned_bams` stay in `results/`, made by the env rules, now constrained to those names and renamed for what they still make (`track_merged_atac`, `track_merged_rna_stranded` / `_unstranded`, `track_merged_srna`, `track_merged_mc`, `track_copied_chip`). A profile entry for an old name stops the run and names both successors.

**Rationale**: Before this, a renamed sample, or one reused in another analysis, needed its tracks remade under the new name, which needed the BAM (realigned if `keep_final_bams: false` had released it) or, for mC, the CX report (re-extracted if `keep_cx_reports: false` had released it), so the cache saved alignment only when nothing was released. With the tracks cached, the links alone serve: Snakemake checks a job's inputs only when it has to run. Tracks are small, so they are always kept. Putting each track directory under what it reads means a change upstream (trimming, alignment, extraction, ShortStack settings) moves the tracks with it, and the `w` digest moves them on a track setting alone.

**Alternatives considered**: (1) Caching merged-replicate tracks too. Rejected: they are named after the analysis and depend on which replicates it has, so they have no per-sample identity; the same goes for fold-change tracks, which depend on the control. (2) `ruleorder` between the link rules and the env rules, leaving the env rules' patterns open. Rejected: Snakemake keeps the losing candidate job in the DAG and raises `AmbiguousRuleException` in its final check (seen on the ColCEN sheet's ATAC tracks); constraining the env rules to the names they still make removes the overlap. (3) Caching ATAC's shifted BAM, so peak calling and tracks share one shift. Rejected for now: one more BAM per replicate kept, against a fast `alignmentSieve` pass; peak calling still shifts in `results/`. (4) Caching the size-filtered sRNA BAMs. Rejected: they are a cheap filter of the kept condensed BAM, and merging still makes them in `results/`. (5) Keeping the env rules' names, with a warning when a profile tunes one but not the cache rule beside it (what this PR first did). Rejected: an old name would then quietly cover a fraction of its old jobs; renaming makes every old entry fail loudly, with no backward compatibility to keep. (6) Sharing one shell text between each cache rule and its env rule. Rejected: changing the env rules' shell text would rerun every merged track once, for no change in output; the unit tests run both on the same input and compare the tracks instead.

### FastQC always runs; QC_option is gone

**Decision**: Every sample with reads gets FastQC of its trimmed reads, of its raw reads unless `trimmed_fastqs`, and for sRNA of its deduplicated and depleted reads, on every run, `map_only` included (`read_qc` in the Snakefile, used by every env's output function and by `map_only_sample_targets`). The reports are made in the sample cache and linked into `results/<env>/reports/`. `QC_option` is removed from the options file, the builder and the README; one left in an options file gets a warning and is ignored.

**Rationale**: Once reads moved into the sample cache as temp files, `QC_option` no longer decided whether FastQC cost anything, only when: a report asked for after the run remade its reads (download and trimming), and the remade reads, newer than the alignment, reran it. FastQC is single-threaded and small next to an alignment (about a minute for a small library, 10–20 minutes for a 100M-read file), and it runs beside the aligners as its own jobs.

**Alternatives considered**: (1) Make the cache reports always and link them only under `QC_option: all` (what the sRNA cache PR first did). Rejected: the option then controls only symlinks. (2) One FastQC job over every sample's files at the end of per-sample prep. Rejected: the reads are temp and gone by then, Snakemake already schedules the per-file jobs in parallel, and a joint job would tie the reports together, so adding a sample would rerun FastQC for all of them. (3) Stopping the run on a leftover `QC_option`, as for the removed deeptools plot options. Rejected: the key is harmless, and nearly every existing options file sets it.

---

## Read Trimming and Alignment

### fastp replaces cutadapt for adapter removal and quality trimming

**Decision**: Replace cutadapt with fastp across all assay types (ChIP, ATAC, RNA, sRNA, mC). The config structure was changed from tool-specific CLI strings (`trimming_quality: "-q 10 -m 20"`) to tool-agnostic keys (`quality_threshold`, `min_read_length`, `trim_front`). Standard Illumina adapters are set to `"auto"` for fastp auto-detection; non-standard adapters (NextFlex for sRNA, Nextera for ATAC) remain explicit. Trimming metrics output changed from cutadapt `.txt` to fastp `.json`, and HTML QC reports are now generated alongside.

**Rationale**: fastp is 2-5x faster than cutadapt, actively maintained (v1.0 released 2025), and provides automatic adapter detection for both SE and PE reads, built-in HTML/JSON QC reports, and polyG tail trimming. The tool-agnostic config keys decouple the configuration from any specific trimming tool, making future tool changes easier. fastp also applies default read-level quality filtering (discard reads with >40% bases below Q15) that cutadapt does not have, which is generally beneficial for catching truly low-quality reads. The `trim_front` key replaces the previously unimplemented manual Pico/EMseq override comment with a functional config option.

**Alternatives considered**: (1) skewer: unmaintained since ~2016, lacks QC reporting, would require a separate QC tool. (2) Keeping cutadapt with parallelized JSON output: cutadapt lacks built-in JSON metrics and auto-detection, so the benefit would be marginal. (3) trim_galore (a cutadapt wrapper): adds a dependency layer without significant speed improvement over cutadapt itself.

### Trimming settings can name an assay; the builder separates ChIP-seq from CUT&RUN and CUT&Tag

**Decision**: The fastp option blocks (`quality_threshold`, `min_read_length`, `trim_front`, `adapter1`, `adapter2`) stay keyed by data type, and any of them may also name an Assay, whose entry wins for that assay's samples (`sample_sheet.trimming_setting`, used by the trimming rules through `trimming_param`). In the builder (#128), the ChIP section is titled for all three pulldown assays and grouped by which assays each block applies to. CUT&RUN and CUT&Tag get their own trimming fields, blank by default ("same as ChIP-seq", so nothing is exported), plus the `cut_callpeaks` fields that already existed in the options file. The same issue also brought fingerprint help that says what the number counts, structural RNA classes as Remove/Exempt checkboxes, and heatmap colour rows per data type and per mark of the sample sheet.

**Rationale**: Jon asked for ChIP-only and shared options to be told apart, with separate adapters noted as the concrete case. CUT&Tag libraries are Tn5-tagmented, with Nextera adapters, unlike ChIP-seq and CUT&RUN libraries. But CUT&RUN and CUT&Tag share the ChIP data type, and trimming was keyed by data type, so a builder field alone would have had nothing to write to. An assay key, falling back to the data type, adds that without a new option or a change to the shipped file. Every existing run resolves to the same values, so no trimming job reruns. The lookup is generic, so it also serves PBAT vs WGBS or RAMPAGE vs RNA-seq libraries.

**Alternatives considered**: (1) Separate `CUT_RUN`/`CUT_TAG` data types for trimming only. Rejected: data type means results folder and conda env throughout the pipeline, and splitting it for trimming would be a far larger change. (2) Builder-only relabelling. Rejected: it would make the options look separable when the pipeline could not tell them apart. (3) Shipping CUT_TAG adapter defaults. Rejected: fastp's auto-detection handles Nextera adapters, and a shipped entry would change existing CUT&Tag runs' params and rerun their trimming.

### Chromap as default aligner for ChIP-seq and ATAC-seq

**Decision**: Add Chromap as the default aligner for ChIP-seq and ATAC-seq, with automatic fallback to bowtie2 for multi-mapping strategies. Options keys `chip_aligner`/`atac_aligner` select the aligner (default `"chromap"`); `chip_mapping_strategy`/`atac_mapping_strategy` replace the old `*_mapping_option` keys. When chromap is selected but the mapping strategy is `repeat` or `repeatall`, the pipeline automatically falls back to bowtie2 because chromap lacks bowtie2's `-k 100` multi-mapping mode. The MAPQ filter is extracted from the existing `bt2_mapping_strategy` config rather than hardcoded, making it aligner-agnostic. Stats rules auto-detect the metrics format (bowtie2 vs chromap stderr) for parsing.

**Rationale**: Chromap is a minimizer-based aligner specifically designed for ChIP-seq and ATAC-seq data. Benchmarks show ~99.8% peak concordance with bowtie2 at 10-40x the speed. For large-genome organisms (e.g. maize at 2.2 Gb), this translates to substantial wall-clock savings on both local and cluster runs. Chromap is available on bioconda and actively maintained. The automatic fallback mechanism means users get the speed benefit by default while retaining bowtie2's multi-mapping capability when needed.

**Alternatives considered**: (1) Replacing bowtie2 entirely: rejected because chromap cannot replicate `-k 100` multi-mapping mode needed for repeat analysis. (2) Using chromap's BED output for ATAC (with `--preset atac` and Tn5 shift): rejected because downstream bigwig generation requires BAM input, and the existing `atac_shift_bam` rule (deeptools `alignmentSieve --ATACshift`) handles the shift correctly on BAM. (3) Adding chromap sensitivity tuning via `-e` (error threshold): deferred as a future enhancement since chromap has no preset sensitivity modes analogous to bowtie2's `--very-sensitive`.

### Named assay types for bisulfite library prep methods

**Decision**: Non-directional WGBS (Zymo Pico Methyl-Seq, Swift Accel-NGS, etc.) and PBAT libraries are represented as distinct Assay types (`WGBS_nd`, `PBAT`) rather than parameterized via a generic `directionality` field on the existing `WGBS` type. Each assay type maps to a named entry in the `mC_mapping` config block, which specifies the bismark alignment and extraction flags.

| Assay type | Bismark alignment flag | `--ignore_r2 2` | Directionality |
|---|---|---|---|
| `WGBS` | (none) | Yes (end-repair artifact) | Directional (strands 1+2) |
| `WGBS_nd` | `--non_directional` | No | All 4 strands |
| `PBAT` | `--pbat` | No | Strands 3+4 only |
| `EMseq` | (none) | No | Directional (strands 1+2) |

**Rationale**: Users think in terms of library prep method, not bismark flags. The set of bisulfite library preps is bounded (directional WGBS, non-directional WGBS, PBAT, EMseq) and unlikely to grow. Named types make the sample sheet self-documenting, eliminate the need for users to understand bismark's `--non_directional` vs `--pbat` distinction, and allow the config to provide per-type defaults for all mapping and extraction parameters. The `mC_mapping` config block already supports per-type overrides, so adding new types requires no structural changes.

**Alternatives considered**: (1) A `directionality` field in the sample sheet (values: `directional`, `non_directional`, `pbat`). Rejected because it would be empty for all non-mC samples, adding column noise; it conflates a pipeline parameter with sample metadata; and it requires users to know which directionality their library prep produces. (2) A generic `WGBS` type with a per-sample `library_prep` annotation. Rejected for similar reasons — it pushes pipeline routing decisions into a secondary field rather than the primary Assay type that already determines all other routing.

---

## ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq

### PE reads treated as SE when an analysis group has mixed layouts

**Decision**: When an analysis group (same Assay + Levels + IP_target + Genome) contains both PE and SE replicates, the merged/pseudoreplicate peak calling forces SE treatment (`-f BAM` instead of `-f BAMPE`). Per-replicate peak calls still use each sample's own layout. A warning is printed at startup.

**Rationale**: Merging PE and SE BAMs produces a mixed BAM. MACS2 with `-f BAMPE` on such a BAM crashes (`fragment size = 0.0`, `ZeroDivisionError`) because SE reads have no mate pair information. The SE format (`-f BAM`) treats each read as an independent tag extended from its 5' end by the estimated fragment size `d` -- for PE reads this means both mates are treated as separate SE reads rather than using the actual insert size as fragment boundaries. This is slightly suboptimal for PE data but perfectly functional for peak detection. Per-replicate calls retain full PE information where available, so IDR comparison still benefits from PE fragment resolution on PE replicates.

**Alternatives considered**: (1) Rejecting mixed PE/SE at validation time. Rejected because it's a legitimate, if uncommon, scenario (e.g. ENCODE experiments from different eras). (2) Stripping pairing flags before merging. Rejected as unnecessary -- MACS2 `-f BAM` already handles both read types correctly. (3) Separate merged peak calling per layout. Rejected as over-complex for a rare edge case.

### MAnorm reads paired-end data as fragments, and each data type gets a differential-peak summary

**Decision**: The read layout of an MAnorm pair is decided in the rule, not left to `diffpeaks_params`. When both samples are paired-end it runs with `--pe` (added if the options file lacks it), and when both are single-end `--pe` is stripped. A PE/SE pair is given both samples as BED reads, the PE sample by its first mates, and runs single-end with the SE shift. The shipped `ATAC_pe` becomes `-w 1000 --pe`. `summarize_diff_peaks` writes one table per data type (`{ChIP,ATAC}/reports/summary_diffpeaks__…txt`): peaks higher in sample 1, higher in sample 2, and unbiased, for every pair. The counts come from MAnorm's own `output_filters` BEDs, so they follow its cutoffs, and a skipped pair keeps its reason.

**Rationale**: #123 reported ATAC comparisons with every M and A value at 0. MAnorm's BAM reader skips every read flagged as paired unless `--pe` is given, and the shipped `ATAC_pe` (`-w 1000 --s1 75 --s2 75`) had none. So both paired-end samples counted no reads, and with the pseudocount M = A = 0 everywhere. Reproduced on simulated paired-end BAMs: densities of exactly 1 in every peak, and with `--pe` the 4x peaks come out at M ≈ −2. The flag applies to both files, so a PE/SE pair (ChIP too) lost its PE side the same way. Converting both to single-end BED reads keeps the two samples on one footing. The summary mirrors the DEG and sRNA cluster summaries the issue compares against.

**Alternatives considered**: (1) Only fixing the shipped `ATAC_pe`. Rejected: options files copied from the old default would keep the bug, so the rule guarantees `--pe` instead. (2) Skipping mixed-layout pairs. Rejected: they are common when public data is combined. (3) A DESeq2-style count model for ATAC (raised in #123). Not done here: MAnorm, given the reads, is a reasonable comparison for ATAC peaks. A count-based alternative is a separate change if wanted. (4) Counting from the `all_MAvalues` table with fixed cutoffs. Rejected: it could disagree with MAnorm's own filtered files when `-m`/`-p` are changed.

### meme-chip runs on its own defaults; MEME's count and an optional STREME cap are exposed

**Decision**: `find_motifs_in_file` passes meme-chip two counts:
- `motif_params.meme_nmotifs` sets `-meme-nmotifs` (default 3, MEME-ChIP's own default).
- `motif_params.streme_nmotifs` sets `-streme-nmotifs` only when set. Its default, null, passes nothing, so STREME runs as meme-chip runs it on its own.

There is no `-meme-p`, and the rule runs on 1 thread in `profiles/default`. `motif_params` is checked at startup (`motif_settings` in `config_validation.py`): whole numbers of 0 or more (0 skips that finder), `min_width` ≤ `max_width`, and a missing or null `motif_params` gives the defaults. The old `n_motifs` is ignored with a warning naming both counts.

**Rationale**: MEME-ChIP runs two motif finders, and one setting for both (`n_motifs`, 10) tied together two very different costs. MEME takes a fixed count and costs about 6 minutes per motif on 1,673 pombe regions; meme-chip hands it at most 100 kb of sequence (`-meme-searchsize`), so that cost does not grow with the input. Without `-streme-nmotifs`, STREME reports motifs until 3 in a row fail its hold-out p < 0.05 (meme-chip 5.5.9 passes `--nmotifs` to STREME only when the option is given), and it reads every input sequence. Timed through meme-chip with MEME off, on ColCEN protein-coding promoters (400 bp upstream of each TSS, 1 CPU):

| Regions | STREME uncapped | STREME capped at 10 |
|---|---|---|
| 5,000 | 203 s, 11 motifs | 192 s, 10 motifs |
| 27,475 | 85 min, 34 motifs | 74 min, 10 motifs |

So STREME's time is set by the input size, not the motif count: the cap saved 5% and 13% while dropping 1 and 24 motifs that passed STREME's test. On a large input STREME, not MEME, is most of the job. So each finder gets its own count, both default to what meme-chip does on its own, and a STREME cap is there for anyone who wants fewer motifs. `-meme-p` starts MEME through MPI, which bioconda's MEME is built without: one motif took the same 380 s with `-p 1` and `-p 4`, so the 4 threads the profile asked for sat idle.

**Alternatives considered**:
1. Renaming `n_motifs` to `streme_nmotifs` with default 10, as asked on #144. Rejected: a fixed default cap drops motifs that passed STREME's own test. The option exists, but unset by default.
2. Keeping `n_motifs` as a shared setting next to the two counts. Rejected: three settings for two flags, with a precedence rule to learn.
3. Making `n_motifs` an error. Rejected: an options file copied from an older default has it, and ignoring it with a warning only lifts a cap.
4. Keeping `-meme-p` for MPI builds. Rejected: EPICC's environments come from bioconda. Using an MPI build would mean editing the rule.

### Per-replicate motifs come only with motifs on, and a motif target is known only as the pipeline names it

**Decision** (cahnlab/EPICC#173): `motifs_allreps` adds motifs on each replicate's peaks to `motifs`. With `motifs` off it adds no target, turns on neither the JASPAR lookup nor `epicc validate`'s database check, and gets a startup warning. Both keys are read once as switches (`config_validation.motif_switches`, on `_flag`, as the UpSet switches are) and written back into `config` as booleans, so every reader, `epicc validate` included, agrees that `"false"` is off. The builder shows it under the motifs toggle, only while motifs is on, and exports it only then. `_motif_input` (`ChIPseq.smk`) knows a `peaks_*` name only in the form the peak calls give it: a replicate by its mapped name, called as `final` (or `pseudo1`/`pseudo2`), and only if its peaks can be called (not a control); an analysis by its analysis name, as `merged`, `pseudo1` or `pseudo2`; with the prefix of its layout and env and the `_peaks` suffix. The options file's `motif_target_file_label` is checked before any of these.

**Rationale**: The per-replicate targets were named after the mapped name but looked up by bare Sample_ID, so every `motifs_allreps` run stopped while building the DAG; a run with only `motifs_allreps` on would have run motif analyses the user had turned off. A name the lookup accepted but no rule makes failed later on a missing input or "No control found", far from the name that caused it. `epicc output --plot-type motifs` names the label after the input file, which may be called `peaks_….bed`, so the label must win over the peak-file forms.

**Alternatives considered**: (1) `motifs_allreps` on its own turning motifs on for replicates only. Rejected: the replicate results are read against the merged ones, and the key reads as an addition to `motifs`. (2) Matching a replicate by bare Sample_ID or mapped name (`match_sample_rows`). Rejected: no rule names a replicate's peak file by its bare Sample_ID, and on a multi-genome sheet the bare name is ambiguous.

---

## RNA-seq

### RNA-seq duplicate marking: none, paired-end only, or all

**Decision**: `rna_deduplicate` takes `none` (default), `pe` or `all`; the old `false` is `none`, and `true` is `pe` with a startup warning. Paired-end samples are marked by STAR with `UniqueIdenticalNotMulti` on the coordinate-sorted BAM: RAMPAGE always, with ENCODE's `--bamRemoveDuplicatesMate2basesN 15`, and RNA-seq under `pe` or `all`. Single-end samples are marked only under `all`, by `samtools markdup` on the uniquely mapped reads. `samtools view -e '[NH]==1' -U` splits them off, and the multi-mappers are merged back unmarked. `epicc --rna-deduplicate [none|pe|all]` (bare = `pe`) and the builder's select follow. The STAR digest's `dedup` names the tool or is `false`.

**Rationale**: STAR's help says its marking needs a sorted, paired-end BAM. The old rules gave it the unsorted BAM, and gave it single-end BAMs whenever `rna_deduplicate` was on. Its `UniqueIdentical` mode also marks every multi-mapper, and STAR's signal tracks skip marked reads. So paired-end RAMPAGE tracks, which are always marked, never had multi-mappers, whatever `rna_tracks` said.

On simulated pombe reads with 6,076 known duplicate copies:

| | STAR `UniqueIdentical` | STAR `UniqueIdenticalNotMulti` | `samtools markdup` |
|---|---|---|---|
| SE copies flagged | 247 | 1 | 6,067 |
| SE originals flagged | 246 | 0 | 7 |
| PE copies flagged | 6,067 | 5,855 | 5,927 |

So STAR cannot mark single-end reads. Real data then ruled out `samtools markdup` for paired-end. It marks a multi-mapper's primary alignment but not its secondary ones: `-S` covers supplementary alignments only in samtools 1.22, and on a pombe SE library it flagged 14.0M of 14.0M multi-mapper primaries and 0 secondaries. That skews `multiple` tracks. It also matches pairs on their ends and ignores the CIGAR: on a chr21 PE RNA-seq library it flagged 97% of uniquely mapped pairs, where STAR `NotMulti` flagged 50%. Without UMIs neither figure is ground truth, but the looser match collides more by chance in deep, gene-concentrated libraries. Restricted to uniquely mapped reads, `samtools markdup` leaves multi-mappers alone, as `NotMulti` does. On that pombe library the split, mark and merge took 55 s for 49M records and flagged the same unique reads. Single-end marking stays opt-in.

**Alternatives considered**:
1. `samtools markdup` for all RNA-seq, and STAR only for RAMPAGE. Rejected after the real runs, for the multi-mapper and CIGAR differences above.
2. `markdup -S`. Rejected: it does not mark secondary alignments.
3. Marking every alignment of a flagged read by name. Rejected: it needs a read-name lookup across a coordinate-sorted file, and it still drops multi-mappers.
4. Plain `UniqueIdentical` for paired-end, as before. Rejected: it removes every multi-mapper from the tracks.
5. samblaster. Rejected: another dependency, with the same template-end matching as `markdup`.
6. Making `true` an error. Rejected: options files copied from older defaults have it.

### RNA gene counts come from featureCounts on the final BAM

**Decision**: `count_rna` counts genes with featureCounts on the final, duplicate-marked BAM. It runs in the RNA env (`subread>=2.0.2,<3` added to `epibutton_rnaseq.yaml`) with `-t exon -g gene_id --ignoreDup`, plus `-p --countReadPairs` for paired-end, once for each strandedness (`-s 0/1/2`). It writes `counts.tab` in STAR's `ReadsPerGene` layout: `N_unmapped`, `N_multimapping`, `N_noFeature`, `N_ambiguous`, an added `N_duplicate`, then each gene's unstranded, forward and reverse counts. STAR no longer runs `--quantMode GeneCounts`. The counting options are part of the STAR digest, since `counts.tab` sits in the alignment directory.

**Rationale**: STAR counts genes while it aligns, before duplicates are marked, so `rna_deduplicate` changed the bigwigs but never the DEG counts. STAR cannot count from a BAM. Counting the final BAM makes the counts follow the marking. Keeping STAR's layout means every DEG, RPKM and GO script works unchanged, since they all drop the `N_` rows. On a pombe single-end library featureCounts matched STAR's counts exactly for all 12,437 genes in all three columns. On a chr21 paired-end library they differ in one documented way. When a fragment's mates touch two overlapping genes (RCAN1 and its read-through transcript, say), STAR calls it ambiguous, while featureCounts gives it to the gene both mates overlap: 992 fragments for RCAN1 against STAR's 117. That raised the strand column the DEGs use by 1.9%, in 15 of 900 genes. `N_multimapping` counts alignments rather than reads, and `N_unmapped` is 0 because the BAM holds no unmapped reads; neither row reaches a DEG.

**Alternatives considered**: (1) featureCounts only when duplicates are marked, keeping STAR's counts otherwise. Rejected: two counting methods depending on a setting. (2) `htseq-count` in union mode, which STAR documents its counts as matching. Rejected: single-threaded Python, three passes per sample, and a new dependency, to reproduce a stricter rule that discards fragments featureCounts can place. (3) featureCounts `-O` or `--largestOverlap`. Rejected: `-O` counts a fragment for every gene it touches, and `--largestOverlap` departs further from STAR. (4) An env of its own for featureCounts, to avoid rerunning every rule of the RNA env. Rejected: RNA samples realign into the sample cache once anyway, and EPICC keeps no compatibility with earlier results.

### DEGs are called with edgeR's quasi-likelihood test by default, with configurable cutoffs and a volcano plot per pair

**Decision**: `deg_options` (`test`, `fdr`, `min_log2fc`, `prior_count`) sets how `R_call_DEGs.R` calls DEGs, and `srna_deg_options` sets the same keys for `R_call_srna_DEGs.R`, each key it leaves out following `deg_options`. The default test is `qlf` (`estimateDisp`, `glmQLFit(robust = TRUE)`, `glmQLFTest`, then |log2FC| ≥ `min_log2fc`); `treat` (`glmTreat` against `min_log2fc`) and `exact` (the previous `exactTest`) are the alternatives. Defaults are FDR ≤ 0.05 and |log2FC| ≥ 1 (previously a hard-coded 2). Every pair gets a volcano plot whose x axis is the log2FC shrunk by `predFC(prior.count = prior_count)`; the FC and DEG tables keep the tested log2FC. Both scripts share `deg_common.R`. `epicc run/validate` take `--deg-test`, `--deg-fdr`, `--deg-min-log2fc`.

**Rationale**: Started from Jon's PR #124 (user-set cutoffs and a volcano sketch) and his comment there asking for the QL F-test as the default with the exact test kept. The QL test accounts for uncertainty in the dispersion estimate and is edgeR's recommended test for bulk RNA-seq; the exact test is kept so earlier results can be reproduced. `treat` is offered because filtering on |logFC| after the test leaves the FDR blind to the cutoff, while `glmTreat` tests against it. A 2-fold default matches common practice; the old 4-fold cutoff was stricter than most analyses use. sRNA defaults to the RNA settings so a run is consistent unless asked otherwise, but can be set apart because cluster counts behave differently from gene counts. The settings go to the scripts as arguments (a rule param), so changing them reruns only the two DEG rules.

**Alternatives considered**: (1) apeglm shrinkage for the volcano (suggested in #124). Rejected for now: it adds a dependency and fits only the GLM tests, while edgeR's `predFC` works with all three and is already installed. (2) DESeq2 as a further option. Not now, per Jon. (3) Writing the shrunk log2FC into the tables. Rejected: the tables report what was tested, so the DEG call and the logFC shown beside it always agree. (4) One multi-page volcano PDF per run, declared as a rule output. Kept to one file per pair, like the FC/DEG tables, which are also undeclared.

### MDS plots: one PDF of four pages per DEG analysis

**Decision**: `R_call_DEGs.R` and `R_call_srna_DEGs.R` draw the MDS plot as pages of one PDF (`deg_mds_pages` in `deg_common.R`): dimensions 1 and 2 with points, then with replicate labels, then dimensions 2 and 3 the same two ways. With fewer than four samples there is no dimension 3, and only the first two pages are drawn. The DEG rules declare the one file (`MDS_RNAseq_{analysis}_{genome}.pdf`, `MDS_sRNA_{analysis}_{genome}__on_{target}.pdf`).

**Rationale**: The four views are read together, and four files per analysis cluttered `combined/plots/`. Only the `_d12` file was declared, so the other three were invisible to Snakemake. Drawing the pages in R needs no extra tool or rule, and before this a three-sample analysis failed on dimension 3.

**Alternatives considered**: (1) A separate rule merging the four PDFs (`qpdf`, `pdfunite`). Rejected: it adds a tool to an env and a job for what one `pdf()` device does. (2) Moving the MDS plots to ggplot2 with the run's sample colours. Left to the R plotting plan (`dev/docs/r-plotting-plan.md`), which already lists it.

---

## Small RNA

### Auto-derive structural RNA FASTA via Infernal

**Decision**: When `structural_rna_fafile` is omitted or set to `<auto>`, the pipeline automatically builds a genome-specific structural RNA FASTA by running Infernal `cmscan` against the Rfam covariance model database. The Rfam database is downloaded once and shared across genomes. User-provided FASTA paths continue to work as overrides.

**Rationale**: The previous approach required users to manually query the Rfam MySQL database, extract sequences with easel tools, and configure the path — a 9-step process documented in `Help/Structural_RNAs_Rfam.md`. This was the single highest barrier to enabling sRNA structural RNA depletion. Worse, users often reused a non-species-specific FASTA (e.g. Zea mays structural RNAs for Arabidopsis), reducing depletion specificity. Infernal `cmscan` with Rfam CMs produces genome-specific annotations of all structural RNA loci (rRNA, tRNA, snoRNA, snRNA, etc.) directly from the reference FASTA.

**Design**: Two new rules in `environment_setup.smk`. `download_rfam` fetches `Rfam.cm.gz` and `Rfam.clanin` from EBI FTP and runs `cmpress`. `build_structural_rna_db` splits the genome into per-chromosome FASTAs (contigs < 1 Mbp are binned together to avoid excessive parallelism with fragmented assemblies), runs `cmscan` in parallel via `xargs -P`, merges results, filters clan overlaps (lines marked ` = ` in cmscan `--fmt 2` output), and extracts sequences with `bedtools getfasta`. The `-Z` flag is set to the total genome size (both strands, in Mb) for proper E-value calibration across per-chromosome runs. Default threshold is `--cut_ga` (Rfam per-family gathering thresholds); configurable via `infernal_threshold` option (`"ga"` or a numeric E-value). `get_structural_rna_fasta()` in `smallRNA.smk` routes to the auto-derived or user-provided FASTA.

**Alternatives considered**: (1) Snakemake checkpoint scatter/gather for per-chromosome parallelization. Rejected as over-complex — checkpoint rules require DAG reconstruction and the number of chromosomes isn't known until runtime; internal `xargs -P` parallelization within a single rule is simpler and equally effective. (2) Per-sequence E-value threshold instead of `--cut_ga`. Rejected as default because gathering thresholds are per-family calibrated by Rfam curators and avoid both over- and under-filtering; E-value is available as an advanced override for divergent organisms.

### Deplete only selected Rfam classes (default rRNA, tRNA, snRNA)

**Decision**: The auto-derived structural RNA FASTA depletes only hits to Rfam families chosen by `structural_rna_classes`. It has two lists. `filter` holds the classes to deplete, by default `[rRNA, tRNA, snRNA]`: rRNA, tRNA and all snRNAs including snoRNAs. `keep` holds classes exempt from `filter`, by default `[]`. A family's class comes from the `type` column of Rfam's `database_files/family.txt.gz` (e.g. `Gene; snRNA; snoRNA; CD-box;`), and a class name matches a family when it is any term of that `;`-separated path. A new rule, `select_structural_rna_classes`, reads the existing `infernal.tblout` and the family table (fetched by `download_rfam_family_table`). It writes `structural_rnas_selected.{bed,fa}` and carries the effective selection as a params string; `get_structural_rna_fasta` points the bowtie2 index at it. A user-provided `structural_rna_fafile` is used as given and never passes through the selection. These are startup errors: an unknown class name in either list, a non-list value (including `filter:` left empty, i.e. null), an unknown key, and a non-boolean legacy toggle. Validation is `validate_structural_rna_classes` in `workflow/scripts/rfam_classes.py`, called from the Snakefile next to the quoted-params check.

**Rationale**: Rfam is a database of non-coding RNA families, not of structural RNAs. In release 15.1, 1,598 of its 4,227 families are `Gene; miRNA;`, and it also carries lncRNAs, bacterial sRNAs, riboswitches and CRISPR repeats. Depleting every cmscan hit removed reads from miRNA precursors and other loci an sRNA analysis is usually about. The manual procedure the auto-derivation replaced (`Help/Structural_RNAs_Rfam.md`) had always selected by `family.type`, and the auto path lost that.

The type is not in `Rfam.cm`: its header has NAME/ACC/DESC but no TP line. It comes from `family.txt.gz` (~370 KB), far smaller than `Rfam.seed`, the only other place it appears. Matching on any term of the path lets one word name a whole branch. Rfam nests snoRNA under snRNA (`Gene; snRNA; snoRNA; …`), so `snRNA` takes the spliceosomal snRNAs (`Gene; snRNA; splicing;` — U1, U2, U4, U5, U6, U11, U12, U4atac, U6atac) together with the C/D-box, H/ACA-box and scaRNA snoRNA families. The default was first `snoRNA`, which leaves the spliceosomal snRNAs in. It was widened to `snRNA` because those are abundant, stable structural RNAs whose fragments contaminate sRNA libraries just as snoRNA fragments do, and they are not loci an sRNA analysis is after. A user who wants only one half can name `snoRNA` or `splicing`.

Selection is a separate rule because `build_structural_rna_db` runs cmscan, which takes hours on large genomes. Its shell is left byte-identical, so neither this change nor a later change of classes trips Snakemake's code rerun-trigger on it. Only the selection, the bowtie2 index and the sRNA steps downstream of it rerun.

**Alternatives considered**:
1. Restricting the CM database itself (`cmfetch` the selected families into a sub-database), so cmscan only searches them. Rejected: every class change would rerun cmscan. Clan competition (`--clanin`) would also resolve overlaps among the selected families only, so a selected family could claim a locus that an unselected family explains better. Scanning all families and selecting afterwards keeps overlap resolution Rfam-wide.
2. Exact matching on the full type string (`Gene; snRNA; snoRNA; CD-box;`). Rejected as unwieldy, and it cannot express "all snRNAs" in one word.
3. Matching only the leaf term. Rejected: snRNA and snoRNA are interior terms (snoRNA's leaves are CD-box/HACA-box/scaRNA), so the default could not be written as one class each.
4. Validating class names against the downloaded family table. Rejected for startup validation, because the table does not exist before the first run. Validation uses the Rfam 15.1 vocabulary, and the selection step warns when a requested class matches no family in the table it actually reads (vocabulary drift in a newer release).
5. Pinning `family.txt.gz` to the release of `Rfam.cm`. Not done: both come from `CURRENT`, and accessions are stable across releases. An accession missing from the table is reported in the log and treated as unclassified, so it is never depleted.

### `structural_rna_classes` replaces the depletion toggle; `keep` wins over `filter`

**Decision**: `filter: []` means no structural RNA depletion. `STRUCTURAL_RNA_DEPLETION` (`depletion_enabled`) is false, so neither the Rfam scan nor the depletion step enters the DAG, the same as the old toggle. This also applies to a genome with an explicit `structural_rna_fafile`, which otherwise is used as given. The boolean `structural_rna_depletion` is removed from the options file and the rules. A user file that still sets it keeps working: `false` is read as `filter: []`, overriding any filter list (the shipped options file always merges one in), and `true` is ignored. Both print a deprecation warning. `filter` and `keep` may both be set: a family is depleted when one of its type terms is in `filter` and none is in `keep`. A class listed in both is never depleted, and a startup warning names it. Either key may be omitted; an omitted `filter` takes the default. The earlier keep-only mode (deplete everything except `keep`) is gone. That case is now written `filter: [Gene, Cis-reg, Intron]` with `keep: [miRNA]`.

**Rationale**: A first version made `filter: []` an error ("set structural_rna_depletion: false instead") and allowed only one of `filter`/`keep`. Review asked for `filter: []` to replace the toggle, so there is one setting for what is depleted, including "nothing". With both lists allowed, the overlap needs a rule. `keep` winning makes `keep` a precise exemption: `filter: [snRNA]` with `keep: [snoRNA]` takes the spliceosomal snRNAs only, and a family whose path has a term in each list (`Gene; snRNA; snoRNA; CD-box;` against `filter: [CD-box]`, `keep: [snRNA]`) is spared whichever term is more specific. Exemption is the safer failure: an over-broad `keep` leaves some structural RNA reads in, which shows up in the size and depletion reports, whereas an over-broad `filter` silently discards real sRNA loci. The overlap is a warning and not an error, because it has a well-defined meaning and arises naturally when a user narrows a shared options file.

Two other choices follow from this:
- **The option is now active in the shipped options file.** Under the one-key design it had to stay commented out: Snakemake deep-merges a user `--configfile`, and a shipped `filter` plus a user `keep` would have been an error. Now that merge is the intended semantics: the user's `keep` applies to the default `filter`, and a user list replaces the shipped one.
- **The rule param is the effective selection, not the raw config.** It is built from sorted, de-duplicated lists, with a `filter` class that `keep` cancels dropped. Configurations that deplete the same families by construction (reordered lists, an omitted vs empty `keep`, a cancelled filter class) therefore do not rerun anything.

**Alternatives considered**:
1. `filter` wins on overlap. Rejected: then `keep` could not carve a subtree out of a broader `filter` class, which is its main use.
2. Making the overlap an error. Rejected, see above.
3. Keeping the boolean alongside the lists. Rejected: two settings for one thing, with an ambiguous combination (`true` plus `filter: []`).
4. Dropping the old toggle outright. Rejected for one release: existing options files with `structural_rna_depletion: false` would silently start depleting. Reading it, with a warning, preserves their behaviour.

### sRNA size bounds: one min read length, track sizes within it, heatmap sizes within the tracks

**Decision**: The NEXTflex deduplication runs only on reads EPICC trims (not with `trimmed_fastqs`) and keeps inserts of at least the sRNA `min_read_length` (`seqkit seq -m`) instead of a fixed 15 nt, and the size stats count NEXTflex trimmed reads at insert length from the same cutoff. In the builder, the min track size (`srna_min_size`) must be at least the min read length, 1 under `trimmed_fastqs`, the max track size at least the min, and the heatmap sizes must lie within the two; the fields show the error and the export refuses it, and the pipeline checks the same at startup on every run, with or without sRNA samples (`srna_size_settings`), along with a max below the min and a heatmap size listed twice; it reads quoted sizes and a single heatmap size and writes the ints back into the config, which the rules read (`SRNA_TRACK_SIZES`, `SRNA_HEATMAP_SIZES`; `srna_track_sizes()` is gone). The color list has a row per valid heatmap size, under sRNA.

**Rationale**: With NEXTflex on, fastp's `min_read_length` applied to a read still carrying its 8 random nt, so the shortest insert mapped was the fixed 15 of the deduplication whatever the user set: the setting meant two things. One cutoff on the insert makes it the shortest read mapped with or without NEXTflex. The deduplication runs under the trim digest, which holds `min_read_length`, so the step needs no digest of its own. A track below the shortest read would be empty, and a heatmap size outside the tracks asks for a track the run would not make otherwise, so the bounds follow from one another. With pre-trimmed reads no length filter runs, hence 1. ShortStack sets no minimum for alignment (its 15 bounds `--dicermin`/`--dicermax`), but with its one mismatch a 12-nt read matches a 135 Mb genome by chance at several hundred places and a 15-nt one at about ten, so the README advises against reads under 15 nt.

**Alternatives considered**: (1) A builder-only floor of max(min read length - 8, 15) under NEXTflex. Rejected: it documents the double meaning rather than removing it. (2) Passing min read length + 8 to fastp under NEXTflex. Rejected: the deduplication's cutoff alone sets the insert length; fastp's filter on the longer read then only drops reads that would fail it anyway. (3) Builder-only bounds. Rejected: the pipeline then made a heatmap size outside the track range on demand and an empty track below the min read length, so a hand-written options file disagreed with the builder; `srna_size_settings` stops such a run at startup, and the tracks are the range alone. (5) Checking only runs with sRNA samples, which alone read these settings. Rejected: an options file would then pass or fail depending on the sheet it runs with, and a mistake would surface only when sRNA samples are added; so, as #165 proposed, every run is checked (the builder export too), and #165's normalisation of quoted and single sizes and its refusal of a repeated size were taken over. The NEXTflex warning still needs sRNA rows: it concerns their reads. (4) NEXTflex deduplication on `trimmed_fastqs` input. Rejected: those reads are used as given (their random ends may already be cut), so they go straight to mapping and the setting gets a warning (`nextflex_dedup`).

### ShortStack's zero cluster cutoff: align, then cluster with a cutoff of at least 1

**Decision**: `map_srna` runs ShortStack twice: `--align_only` on the reads, then `--bamfile` on the condensed BAM with the `--mincov` `shortstack_mincov.py` gives, the one in `shortstack_params` or, when that one makes the cutoff 0 reads, 1e6 / reads (a cutoff of 1). The script counts reads as ShortStack does (XW tags of the primary alignments). The joint de novo run passes the same over its BAMs. The bug is reported upstream (MikeAxtell/ShortStack#179).

**Rationale**: ShortStack 4.1.2 rounds `mincov × reads / 1e6` and never raises it to 1, so under 500,000 reads every base qualifies and each chromosome is one cluster. Small libraries (pombe after structural-RNA depletion) hit it. Its reads are the primary alignments of its own BAM, known only after alignment, so the split is what lets the cutoff be known before the cluster search, which then runs once. On pombe, clustering a BAM gave the same `Results.txt` and `Results.gff3` as the single run that made it; two single runs of one read file differ by about as much as a single and a split run (ShortStack's alignment is not deterministic: 24 against 20 differing lines of 7,822). A `--mincov` below 1 is fine: ShortStack wants only a number above 0, in reads per million.

**Alternatives considered**: (1) Reading "the min read depth is 0" from the log of a single run and clustering again from the BAM (the first version of this change). Rejected: the first cluster search, a whole-chromosome one, ran for nothing, and with `--dn_mirna` on a large genome that may be long. (2) Predicting from the FASTQ read count. Rejected: it is only an upper bound of what ShortStack counts, so a library just above 500,000 reads could still get 0. (3) Stopping with an error that asks the user to raise `--mincov`. Rejected: the fix is mechanical. (4) A higher global `--mincov`. Rejected: it raises the cutoff of every library, normal ones included.

### sRNA DEG flags of their own, DEG flags on `epicc output`, and `srna-clusters` runs the differential step

**Decision**: `--srna-deg-test`, `--srna-deg-fdr` and `--srna-deg-min-log2fc` write `srna_deg_options.*`, beside the `--deg-*` flags for `deg_options`. All six live in `add_deg_options`, which `run`, `validate` and `output` share. `epicc output --plot-type srna-clusters` now targets the differential-cluster checkpoint (`calling_differential_sRNA_clusters__{analysis}__{genome}__on_{label}.done`) instead of ShortStack's `Counts.txt`, so it runs ShortStack and then edgeR. The builder's RNA-seq and sRNA sections hold the two blocks.

**Rationale**: `srna_deg_options` existed (#133) but could only be set in the YAML. `epicc output` builds products that read the DEG calls (`rnaseq-histogram` and `go` read `unique_DEGs`), and a run under a different `--analysis-name` is how a user tries other cutoffs without touching a finished run's outputs, since every DEG output path carries the analysis name. For sRNA that only works if `srna-clusters` reaches the DEG step. It didn't, although the README described it doing so. The checkpoint depends on the counts, so the one target covers both.

The joint ShortStack run that feeds it was keyed on the analysis name (its folder and a param), so a trial under a new name reran ShortStack over every library. It now lives in `sRNA/shortstack/{genome}__on_{target}__{sample_set}/`, keyed on what it is computed from: the genome, the target and a 10-digit digest of the set of sRNA libraries (`sample_set_digest`). A new analysis name over the same libraries reuses it. A different set gets its own run, so analyses sharing an output directory never overwrite each other's. Dicer sizes and the loci file rerun it in place through Snakemake's params and input triggers. `collect_srna_target_results` copies `Counts.txt` and `Results.txt` into the analysis folder, so every reader and documented path is unchanged. Existing runs rerun ShortStack once, since its output moved.

**Alternatives considered**: (1) Two targets for `srna-clusters` (counts and checkpoint). Rejected: the checkpoint already pulls in the counts, and `OUTPUT_TYPES` has one target per type. (2) Refusing the DEG flags for output types that don't read DEGs (as the browser-only flags are refused elsewhere). Not done: they are harmless there, and the same options file feeds every type. (3) Leaving `srna-clusters` at the counts and correcting the README. Rejected: the differential tables are what the output is for. (4) Keying ShortStack on genome and target alone. Rejected: two analyses over different libraries in one output directory would rerun and overwrite each other's ShortStack. (5) Symlinking instead of copying into the analysis folder. Rejected: counts and results are small, and a copy survives the shared run being rerun for another analysis.

---

## DNA Methylation

### One `methylation_contexts` for every mC assay; a dmC sample missing a listed context stops at conversion

**Decision**: dmC data is analysed in the contexts `methylation_contexts` lists, like every other mC assay. There is no separate dmC context list. `bedmethyl_to_cx_report.py` counts covered calls per context. If a listed context has none, it stops `convert_bedmethyl_to_cx_report` with an error that names `methylation_contexts` and gives the two fixes: list only the contexts the ONT/PacBio calls cover, or call the reads with an all-context model (Dorado's `5mC_5hmC`). The zero-coverage guard in `R_call_DMRs_pair_metilene.R` stays (metilene segfaults on an empty group), and its message now names the same setting. The hg38 chr21 test options set `methylation_contexts: ["CG"]`.

**Rationale**: The hg38 chr21 test set pairs a CpG-only ONT bedMethyl (HG002, Dorado 5mCG model) with WGBS groups. Under CG/CHG/CHH every CHG/CHH pair with it died in the metilene guard, on every attempt. PR #126 first added `dmc_methylation.contexts`, which scheduled pairs with a dmC side only in the declared contexts. In review (Jon: "I don't get the advantage of having dmC contexts independently from the methylation contexts already set") it was simplified to the single setting. A run that mixes CpG-only dmC with bisulfite data is comparing different things in CHG/CHH anyway. For human somatic data, non-CpG methylation is background, so `[CG]` is the right run-wide choice. A plant run that needs CHG/CHH from ONT needs an all-context model, which Dorado offers, not a second setting. What was actually wrong was the failure: it surfaced at DMR calling as a bare zero-coverage error. The conversion is the first step that knows a sample's contexts (a bedMethyl has no context column; it is derived from the reference), so it now fails there with the fix spelled out.

**Alternatives considered**: (1) `dmc_methylation.contexts`, a per-assay list that limits DMR pairs with a dmC side (first version of #126). Rejected in review: a second setting that overlaps `methylation_contexts` for little gain. Its bigwigs and PCA still covered every run context, so it only fixed DMRs. (2) Writing an empty DMR result with a note when a dmC side has no calls. Rejected: it hides a configuration mismatch behind results that look complete, and it needs a new param that reruns every pair-context DMR job. (3) Checking only in the metilene driver. Rejected: by then the bigwig and cache steps have run on nothing, and the error can't say why. Note that the new check changes the conversion rule's shell, so existing dmC conversions rerun once (Snakemake's code trigger). Bisulfite samples are not affected.

---

## Plots: Labels, Colours and Order

### Plot labels are cosmetic: data steps use stable keys

**Decision**: No combined-analysis step that computes data takes a plot label or colour as a param. `computeMatrix` names its columns `{sid}__{track}` (`sid` = analysis name or replicate `mapped_name`), the browser extraction (`multiBigwigSummary -l`, its scratch tracks and its `filenames__*` table) uses the same keys, the PCA `multiBigwigSummary`/`multiBamSummary` uses `mapped_name`, and the UpSet peak/cluster/TSS merges name samples by sample id. The plotting rules alone apply labels and colours: `plotHeatmap`/`plotProfile --samplesLabel`/`--colors` from a display table looked up per matrix column by `matrix_sample_labels.py`, `plotPCA --labels`, a join in `make_single_loci_browser_plot`, and, in the UpSet R scripts, a recode of the merged file's Samples column from an id→label map that stops on an unmapped id. The `labels_*`/`marks_*`/`colors_*.txt` side files the matrix rule used to write (untracked outputs) are gone; `computing_matrix_scales` reads each column's mark from its key.

**Rationale**: Snakemake reruns a job when its params change. With labels as params of `computeMatrix`, `multiBigwigSummary` and the peak merge, any change to how labels are built — a new labelling rule, a sample added to a plot, which changes the disambiguation of the others — rebuilt every matrix and summary, the slowest jobs in the combined analysis. Keys depend only on the sample sheet, which those jobs depend on anyway. Reading the column order from the matrix header rather than recomputing it means one display table serves both the unstranded and the plus/minus/nostrand layouts, and a matrix that no longer matches the sheet fails with a message instead of mislabelling. On ColCEN, perturbing every label changes the rendered command of only the six plotting rules (41 jobs); before, it also changed all 30 `making_stranded_matrix_on_targetfile`, 7 `prep_browser_on_region`, 6 `summarize_tracks_pca` and 4 merge jobs. Changing the key format costs a one-time rebuild of those jobs.

**Alternatives considered**: (1) Keeping labels in the matrix and relabelling at plot time with `computeMatrixOperations relabel`. Rejected: it rewrites the whole matrix per plot for a string change, and the label would still have to be a param of the matrix job to be applied first. (2) Excluding params from the rerun triggers. Rejected: params are a legitimate trigger for every other rule, and the setting is the user's. (3) Keying the plots by position (column n is sample n). Rejected: positional joins silently mislabel a stale matrix; keys fail loudly.

### Plot labels show a component only where it varies

**Decision**: Combined-analysis labels are built by one function, `build_plot_labels` in `sample_sheet.py`, from structured components rather than concatenated at each call site. The components are each Levels factor value, the mark (IP_target, `m<context>`, RNA type, `sRNA_<n>nt`), the assay, and the replicate where replicates are plotted individually. Over the samples drawn in one plot, a component is shown on every label if it varies and dropped if it is invariant. The assay is shown without its peak type, or with it when only the peak type varies, and is skipped on an entry whose mark already names it (ATAC, RNAseq/RAMPAGE, sRNA). A label that would be empty (one sample, or nothing varies) is the full `levels_label`. Labels still identical get the full assay token, then the Sample_ID. Colours stay keyed on the full `levels_label`. The mC per-context profile's line names come from the same parts with the mark omitted.

**Rationale**: The old rule appended the assay only to labels that collided, so one ColCEN plot had `Col0_seedling_mCG_PBAT` and `Col0_seedling_mCG_WGBS` next to an unqualified `Col0_flower_mCG` — EMseq, but nothing said so, and whether a label carried its assay depended on which other samples happened to be plotted. Showing what varies is consistent within a plot, and dropping what is invariant removes noise (every RNA label repeating `seedling` and `RNAseq`). Structured parts let the profile script name a line without parsing a label, which broke the string-stripping it did before once a CG-only run dropped the context. Because labels are cosmetic (previous entry), the change reruns only plotting jobs: on ColCEN, commit-to-commit, only the six plot rules' commands change.

**Alternatives considered**: (1) Always showing every component. Rejected: labels like `Col0_seedling_RNAseq_RNAseq_rep1` crowd heatmap columns and legends. (2) Keeping collision-only disambiguation. Rejected for the inconsistency above. (3) Putting invariant components in the plot title instead. Possibly later; deeptools titles are per plot and the browser/UpSet scripts have none to spare, so it would be a per-tool change. (4) Keying colours on the shortened label. Rejected: the same genotype would change colour between plots.

### Plot column order is set by `plot_order` and applied at plot time

**Decision**: `plot_order` sets the order of heatmap and profile columns and browser tracks: `group_by` (`mark`, the default, or `sample`), `samples` (`alphabetical`, the default and the old order; `sheet`; or a level order per factor) and `marks` (`default`, the old ChIP → ATAC → RNA → sRNA → mC; `sheet`; or a list of marks and families). Under `group_by: sample` a sample is its Levels, so every assay of WT leaf sits together. `_plot_columns` keeps building bigwigs and keys in the old order, which `computeMatrix` and the browser extraction take, and gives each column a sort key; the display tables (`display`, `browser_display`) list their rows in plot order, `matrix_sample_labels.py` keeps that order, `order_samples` (`matrix_io.R`) moves the matrix's samples to it, and the browser join follows it. Sample colours are handed out over every analysis sample of the genome, in sample order (alphabetically under the default). The sheet's row order is kept as a `sheet_row` column before `read_sample_sheet` sorts the sheet. The builder edits the same block, with draggable level and mark lists, marks not in the sheet allowed, and a preview table of the resulting order.

**Rationale**: The order a figure is read in is a choice about the figure, not about the data, so it follows the rule already applied to labels: data steps take no cosmetic input, and a change reruns plots only. Matrix columns could have been reordered instead, but that reruns every `computeMatrix`, the slow step on large genomes. A sort key that does not depend on the strand pass lets one display table serve the stranded and unstranded matrices. Grouping by analysis sample would split a biological sample across assays (WT ChIP, then every other ChIP sample, then WT RNA-seq), which is not what grouping by sample means to a reader. Marks named in a list but absent from a sheet are ignored, so one options file serves several sheets, which is also why the builder lets users add them. Colours were assigned per plot over that plot's samples, so a sample could change colour between the ChIP and the combined heatmap; assigning them over the genome's samples gives one colour per sample in a run. tab20 has 20 colours, so past 20 levels in a genome a genome-wide assignment would give two samples of one plot the same colour; there each plot falls back to its own samples, as before.

**Alternatives considered**: (1) Reordering the bigwigs given to `computeMatrix`. Rejected: an order change would rerun every matrix. (2) Changing the default to sheet order. Rejected (Jon's call): existing runs keep their look unless the option is set. (3) A single `sort_by` list mixing factors and marks. Rejected: harder to explain and to edit in the builder than one setting per axis. (4) Ordering PCA and UpSet plots too. Left out: their order is not a column order and they draw no matrix.

---

## Plots: Heatmaps and Profiles

### Plots move to R and take their look from one theme

**Decision**: EPICC's plots are to be drawn in R and styled by one shared theme, `workflow/scripts/plot_theme.R`, that every plotting script sources. It holds the built-in themes (`default`, `presentation`) as R lists of keys: fonts and sizes, line widths, dash cycle, strip and legend style, fallback palette (tab20), heatmap colour ramps per data type, and PDF panel sizes. Its helpers turn a theme into a ggplot2 theme, `grid::gpar` for ComplexHeatmap and Gviz, dash patterns and legend sizing. Users pick a theme with `plot_theme` and replace individual keys with `plot_theme_overrides` in the options YAML. `plot_theme_spec` (`config_validation.py`) serialises the choice to stable JSON, which plot rules alone take as a param and hand to the script as a file. `plot_theme.R` refuses unknown keys and type changes; `heatmap_colors` is the one open map. Sample colours stay out of the theme: they keep coming from the display table (tab20 keyed on `levels_label`). Heatmaps will use ComplexHeatmap. R reads the `computeMatrix` `.gz` directly (header JSON + `data.table::fread`), and deeptools keeps computing matrices, PCA and fingerprints. `heatmaps_plot_params`/`profiles_plot_params` will be translated onto theme keys and deprecated. The first step (this entry) is the theme module, with the mC per-context metaplot moved onto it; it renders pixel-identical under the default theme. The conversion plan, inventory and risks are in `dev/docs/r-plotting-plan.md`.

**Rationale**: deeptools 4 changed five plotting behaviours the pipeline relied on (region-group labels, profile colormap, legend placement, among others; see `CLAUDE.md`), each found only in the output. Owning the drawing in R removes that exposure, lets a plot facet on sample properties (the mC metaplot could not be done in deeptools), and gives every plot the same look. A theme as data with validated overrides lets users restyle without editing scripts, and a typo fails loudly instead of being ignored. As a plot-rule param the theme reruns only plots. ComplexHeatmap was chosen over ggplot2 for heatmaps because each sample column needs its own colour scale and legend, rows split by region group, a profile annotation on top, and rasterisation at 43k-region scale, all of which it provides. Reading the matrix directly costs about 5 s and 2.2 GB peak for a 43k × 2,160 matrix, the same order as deeptools itself, and avoids a deeptools dump step per plot.

**Alternatives considered**: (1) ggplot2 + patchwork for heatmaps. No new package and one styling system, but per-column fill scales, group splits and the top profile would all be hand-built. (2) A user-supplied R theme file sourced after the built-ins. Most flexible, but it runs arbitrary code inside jobs and nothing is validated; it can be added later on top of the key overrides. (3) Reading deeptools text dumps (`plotProfile --outFileNameData`, `plotHeatmap --outFileNameMatrix`). The first has no per-region data and the second requires running the plotter being replaced. (4) Dropping `heatmaps_plot_params` outright. Rejected in favour of a deprecation period that maps the known flags.

### Old deeptools plot flags are translated only once R draws that plot

**Status**: profiles translated since phase 2 (`R_DRAWN_PLOT_FAMILIES = ("profiles",)`); heatmaps follow in phase 3. Review of #114 noted that the list was empty in phase 1, so the code was parked on branch `claude/r-plot-legacy-flags` (commit `fc1130c`). Phase 2 restored only the profiles half, for the same reason: the heatmaps half could not run before phase 3, so it stays on that branch until then. The phase 2 version also reads the `--flag=value` form, and the Snakefile prints the deprecation warning only from the main process, not from every cluster job. `profiles_plot_params` is gone from the shipped options file and the builder.

**Decision**: `heatmaps_plot_params` and `profiles_plot_params` are translated onto plot-theme keys by `legacy_plot_params()` (`config_validation.py`), one family at a time.
- **Translated flags:**
  - `--colorMap NAME` becomes `heatmap_colors.<env>: NAME`;
  - `--colorList` becomes a colour list;
  - `--missingDataColor` becomes `heatmap_missing_color`;
  - `--plotType` becomes `profile_type`;
  - `--interpolationMethod` is dropped.
- **Gating:** the translation runs only for families listed in `R_DRAWN_PLOT_FAMILIES` in the Snakefile. That list is empty in phase 1; phase 2 adds `profiles` and phase 3 `heatmaps`. Once a family is listed, each of its settings gets a deprecation warning, and a flag with no theme equivalent stops the run at startup.
- **No reruns:** translations equal to the theme defaults are dropped, so the shipped options file adds nothing to the theme JSON. The user's own `plot_theme_overrides` win key by key, and entry by entry within `heatmap_colors`.
- **Colour-map names:** to make `--colorMap` translatable, a `heatmap_colors` entry may be one matplotlib colour-map name. Names resolve through `workflow/scripts/plot_colormaps.json`, which holds all 91 matplotlib maps at 17 stops (generated by `dev/gen_plot_colormaps.py`, `_r` reverses). Python and R check names against that one table.

**Rationale**: While deeptools still draws a plot, its flags must reach it unchanged. Warning about them, or refusing ones R can't express, before that plot moves would break working configs for no gain. Gating per family lets each conversion PR switch on its own translation. A JSON table lets both languages validate the same names without matplotlib at run time. 17 stops include the quarter points that define the diverging maps (seismic, bwr), so these maps keep the shape they have in deeptools.

**Alternatives considered**: (1) Translating everything in phase 1. Rejected: heatmaps would warn about flags that still take effect, and unknown flags would be refused while deeptools could still use them. (2) Accepting only colour lists in the theme. Rejected: a translated `--colorMap viridis` would then need a hand-copied ramp. (3) A hand-picked subset of maps. Rejected: deeptools accepts any matplotlib name, and the whole table is 18 KB.

### Heatmap and profile scales are ported to R before any plot moves

**Decision**: `computing_matrix_scales` is ported to R as `workflow/scripts/plot_scales.R` in phase 1, before any heatmap or profile moves off deeptools.
- **What the port provides:**
  - one zMin/zMax/yMin/yMax per matrix column, in column order;
  - `heatmaps_scales: type` (one range per mark), `sample` (one per column) and `default` (one shared scale, `default_scales()`);
  - every quirk of the rule: dataRange's 10th/90th percentiles, NaN propagation (mC always falls back to `heat_m*`), the 0..0.005 and 0..0.01 fallbacks, range-based y padding, and the `Profile_pergroup__` collapse (`shared_ylim()`).
- **Y bounds:** they come from `matrix_io.R`'s `group_means()`, the averaging the R profiles will draw with, which matches `plotProfile`.
- **Lookups:** R plots look scales up by column key (`scale_for_column()`), never by mark block.
- **The rule runs it now** (`R_matrix_scales.R`, same flag files; user's decision: "move all scaling to R"). It no longer calls `dataRange` or `plotProfile`, and its three temp intermediates are gone. z values come out as the same doubles as before, and y as the same text.

**Rationale**: The user asked that per-type and per-mark scaling survive the switch, and the bash is where it can silently break: 51d0cbb fixed scales handed out in mark blocks to interleaved stranded columns. Porting it first, and proving it equal to the rule, gives phases 2–3 a tested source of limits. Taking the y bounds from the same averaging code as the curves rules out bounds that don't fit the plot.
- **Unit tests:** cover each mode, interleaved columns, H3K9me vs H3K9me2 and the fallbacks.
- **Comparison with the rule:** `dev/scales_rule.py` runs the rule's own shell block from the `.smk`. Against it, R matches in `type` and `sample` modes under mean and median.
- **Rendered check:** a plotHeatmap render with either set of limits is pixel-identical.

**Alternatives considered**: (1) Keep the bash rule and have R read its files. Rejected: it keeps a deeptools `plotProfile` run in the pipeline, and the bounds would come from different code than the curves. (1b) Move only y and keep `dataRange` for z. Workable, since `dataRange` is data work, but the user chose to move all scaling, which leaves one implementation. (2) Recompute scales differently in R, e.g. min/max instead of percentiles. Rejected: it would change every heatmap's colours. Any such change should be a separate, visible decision.

### The `all` matrix is joined from the `most` and mC matrices

**Decision**: `final_matrix_{mp}__all__…` is no longer a computeMatrix run. `joining_all_matrix` builds it from the `most` matrix and the mC matrix with `workflow/scripts/matrix_join_all.py`. This is the one implementation of that join: the phase 3 combined heatmap (`dev/docs/r-plotting-plan.md`) reads this matrix rather than joining the two again in R, and `all` means "both together".
- **Columns:** the `most` columns, then the mC columns.
- **Bins:** every column at one bin size, the gcd of `bs` and `bs_mc` (50 by default), each bin repeated. Values are the text computeMatrix wrote, at their own resolution.
- **Rows:** joined per region group on (chrom, start, end, name, strand), duplicates matched in order, in target-file order. The mC matrix has every region in that order, since it has no `--skipZeros`. A row only `most` has goes right after its predecessor in `most`, so `--sortRegions keep` still shows target-file order rather than a block at the end of the group.
- **Fill:** a region missing from `most` (dropped by `--skipZeros`) is filled with 0, one missing from mC with NaN.
- **Dropping:** only with both inputs, a row with no data in any column (every non-mC value zero, every mC value NaN) is dropped. With one input (no mC samples, or only mC) every row is kept, so `all` shows the same regions as that env.
- **Header:** `missing data as zero` and `skip zeros` are `false`, since each half's fill is already in the values. computeMatrix always writes booleans there.
- **Memory:** values are never held for the whole matrix. A first pass reads only the BED columns to plan the order, and a second pass streams both files row by row. At ColCEN TE scale (43,000 regions; `most` 20 samples × 180 bins, mC 9 columns × 90 bins), on synthetic matrices, it peaks at 104 MB and takes 135 s, writing a byte-identical body to the first in-memory version (14.6 GB, 196 s). The rule runs on the `standard` tier (2 GB, 2 h).

**Rationale**: `making_stranded_matrix_on_targetfile` used `base_mc`/`bs_mc` only when the env was `mC`, so `all` got `--missingDataAsZero --skipZeros` and bin size `bs` for its mC bigwigs. An uncovered cytosine read as 0 % methylation. On the hg38 chr21 fixture, mean mCG over genes came out at 38 % instead of 72 %, and the cell line at 18 % instead of 61 %, so every `Heatmap__…__all__` and `Profile__…__all__` understated methylation. computeMatrix takes one set of options per run, and both matrices already exist whenever `all` is plotted, so joining them costs no computeMatrix run.
- **One bin size:** deeptools keeps the bin layout per sample in the header, and `plotHeatmap` and `plotProfile`'s per-sample panels use it. But `plotProfile --perGroup` and the R profiles (`matrix_io.R`, `plot_profile.R` on #118) draw every line on one bin-index axis with the first sample's ticks, so mixed bin sizes would squeeze the mC lines into part of the panel. computeMatrix requires every segment to be a multiple of the bin size, so the gcd always divides the layout.
- **Own join:** `computeMatrixOperations cbind` joins on the region name alone, so duplicate names (TE annotations) collapse. It also keeps only the first matrix's rows.

**Alternatives considered**: (1) Compute the mC bigwigs into `all` in a second computeMatrix pass without `--missingDataAsZero`, then merge. Rejected: it repeats the mC matrix's work and still needs the same join and bin handling. (2) Rebin `most` up to `bs_mc` by averaging. Rejected: it changes the non-mC values and coarsens them. (3) Keep mixed bin sizes (plain cbind). Rejected for the `--perGroup` and R profile axes above. (4) Only a warning and docs until phase 3 joins the matrices in R. Rejected: phase 3 covers only the heatmap, so `Profile__…__all__` would stay wrong, and it would have built the same join a second time. (5) Read both matrices into numpy arrays. Rejected: float32 changes the last printed digit of the values, float64 needs over a gigabyte at TE scale, and streaming text needs neither.

### Profiles are drawn in R from the matrix, with reusable parts

**Decision**: `Profile__` and `Profile_pergroup__` are drawn by `workflow/scripts/R_profile.R` (ggplot2) instead of `plotProfile`, in `CONDA_ENV_PLOTS`. The drawing lives in `plot_profile.R` as separate parts: `profile_data()` (curves from `group_means()`, plus an se/std band), `profile_limits()` (per-column y range from `plot_scales.R`) and `profile_ggplot()`, with one function per plot on top. The mC per-context plot (`R_mc_profile_by_context.R`, which read a `plotProfile --outFileNameData` dump) is folded in as `plot_profile_by_context()`.
- **Limits:** the script computes them from the curves it draws (`profile_ylims()`, the y half of `matrix_scales()`, which calls it too; `default_ylim()` for `default`), with the same `profiles_scale` average, instead of reading `params_profile`. Each `Profile__` panel spans exactly its own column's range, looked up by key. The se/std band and the fill are clipped to the panel's limits, and fill runs down to the panel's ymin rather than 0, as deeptools clipped to `--yMin/--yMax`; without it a band or a 0 baseline widened the axis, so two panels of one mark disagreed and an mC fill dragged a 40–52 axis down to 0. The rule takes no `heat_m*`, which only set heatmap colours.
- **Look:** a `Profile__` panel is drawn in its column's display colour, with region groups told apart by dash pattern. deeptools coloured the groups with the first entries of the per-sample `--colors` list, so the colour of a line there meant nothing.
- **Phase-1 findings settled:** `Profile__` now uses `profiles_scale` for the curves as well as the limits. `default` mode's `Profile_pergroup__` takes `default_scales()` instead of the awk collapse to `--yMin 99999 --yMax -99999`, which drew an empty plot. The type-mode ±999999 sentinel in `plot_scales.R` is removed, so a mark whose 10th percentile is above 999999 keeps its zMin; this is the one intended change to the heatmap scale files. Two findings are kept on purpose: awk's number format in the flag files, which only the deeptools heatmaps read now and which go away in phase 3, and the −0.01..0.01 range of an all-zero profile, which keeps a flat zero line visible mid-panel for signed tracks.

**Rationale**: The heatmap's top profile (phase 3) must show the same curves and limits as `Profile__`, so the data and limits functions are shared rather than written twice. Computing the limits in the plot script from the drawn averages means a curve can never leave its axis, and the profile rule no longer waits on `computing_matrix_scales`. Reading the matrix directly drops two `plotProfile` runs per job (three for mC) and the `--plotHeight` workaround for deeptools 4's legend.

**Alternatives considered**: (1) Reading `params_profile` for the limits. Rejected: it parses the awk-rounded text back into numbers and keeps the profile rule behind the scales rule, while the same function is available in R. (2) Keeping deeptools' group colouring in `Profile__`. Rejected: it was an accident of reusing the per-sample colour list, and broke the rule that a sample keeps its colour across plots. (3) Keeping `R_mc_profile_by_context.R` beside the new script. Rejected: two readers of the same data, one of them through a deeptools dump.

### The mC per-group metaplot is faceted on context, in R

**Status**: superseded in phase 2 — the per-context plot is now `plot_profile_by_context()` in `plot_profile.R`, read from the matrix (see "Profiles are drawn in R from the matrix").

**Decision**: For methylation, `Profile_pergroup__` is drawn by `workflow/scripts/R_mc_profile_by_context.R` (ggplot2) instead of `plotProfile --perGroup`. It reads `plotProfile --outFileNameData` from the usual single mC matrix and draws one panel per context in one row (CG | CHG | CHH), each with its own y-axis and a line per sample. A target with a `nostrand` region group gets a second row. Line colours are the same tab20-on-`levels_label` assignment `--perGroup` used; samples that share a colour (same `levels_label`, differing only in assay or replicate) get distinct dash patterns so their lines can still be told apart. The heatmaps, `Profile__` and every non-mC plot are unchanged, and there is still one mC matrix and one PDF per plot.

**Rationale**: The mC matrix's columns are sample × context, and line colours are keyed on `levels_label` so a genotype keeps one colour across plots. `--perGroup` makes panels only by region group, so it drew all of a sample's contexts as same-coloured lines in one panel. deeptools cannot facet on a sample property. The R plot needs no new matrices or jobs: the ColCEN dry-run plans the same 609 jobs as before. Free y-axes matter because CG sits at tens of percent and CHH at a few.

**Alternatives considered**: (1) One matrix and PDF per context (`mCG` / `mCHG` / `mCHH` envs). This was implemented first and then dropped at the user's request, because the contexts are easier to compare in one PDF. It also tripled the mC matrix jobs. (2) Rebinding the matrix so that contexts become region groups (relabel samples, set the group to the context, `rbind`) and keeping `--perGroup`. Rejected: that duplicates regions across groups, collides with the `nostrand` group, and needs per-panel y-limits that deeptools takes only as positional lists. (3) Colouring lines by context. Rejected: colour already identifies the sample.

### R heatmaps keep per-type interpolation, resampled in R; one heatmap holds every data type

**Status**: implemented in phase 3 (user decisions during the review of #118, the second one widening the first from `heatmap_sort_mc_after_others: true` to every run). How it was built is the next-but-one entry, "Heatmaps are drawn in R one sample column at a time, at pixel size".

**Decision**:
- **Interpolation per data type.** A theme key `heatmap_interpolation`, shaped like `heatmap_colors` (an open map from data type to `bilinear` | `nearest`, same fallbacks), defaults to `bilinear` for continuous tracks and `nearest` for mC, matching deeptools today. `--interpolationMethod` in `heatmaps_plot_params` is translated onto it rather than dropped. Other matplotlib values map to the closer of the two with a warning (`none` → `nearest`; `bicubic`, `lanczos`, `antialiased`, … → `bilinear`). A value matplotlib would not accept is an error.
- **Resampled in R before drawing.** Rows are binned by mean to the raster height (as planned), and columns are resampled to the column's pixel width: linear between bin centres for `bilinear`, repeated blocks for `nearest`. A pixel that would mix in a missing bin takes its nearest bin's value instead. The result is drawn at pixel size with no further smoothing (`interpolate = FALSE`), not through ComplexHeatmap's magick filter or the PDF viewer's interpolation flag.
- **One heatmap with every data type, in every run.** Each sample column is its own ComplexHeatmap `Heatmap` in a `HeatmapList` with one row order, so mC (Oranges, grey for missing, blocks) sits beside ChIP/RNA (seismic, smoothed). The default heatmap target is this figure, `Heatmap__{mp}__all__…`.
  - **Sorting:** rows sort on the non-mC columns. A run with only mC samples sorts on mC.
  - **Input:** the `all` matrix as PR #119 builds it. `matrix_join_all.py` (rule `joining_all_matrix`) joins the `most` and mC final matrices per group on (chrom, start, end, name, strand). It fills `most` gaps with 0 and mC gaps with NaN, and puts every column on the gcd bin size by repeating bins. That is the only join; the R heatmap does not join again, and it sorts the rows itself on the non-mC columns. `all` is the user's "both together" placeholder ("the plan is just most and mC matrix and then merge results"). Phase 3 depends on #119 merging first.
  - **Retired:** `Heatmap_sorted__…__mC__`, `sort_heatmap`, `plotting_sorted_heatmap_on_targetfile` and the `sorted_final_matrix_*__mC__*` files.
  - **mC sorted on itself:** the mC-only heatmap, `Heatmap__…__mC__`, made on demand (`epicc output --plot-type heatmap --env mC`). It sorts on mC with the normal `heatmaps_sort_options`. In the user's words: "If people want sorted on mC, they generate a heatmap of just mC."
  - **`heatmap_sort_mc_after_others`:** deprecated. It warns if set, pointing to the mC-only heatmap, and is then ignored. It leaves the options file, the builder and the docs.
  - **Per-env heatmaps:** `Heatmap__…__mC__` and `Heatmap__…__most__` leave the default targets but stay available on demand (`epicc output --env mC|most`). The per-env rule serves them unchanged.

**Rationale**: The user judged both interpolation modes to matter for readability: smoothing makes a continuous track readable, and blocks show mC's coarse, often-missing bins honestly. Resampling in R makes the output the same in every viewer and testable on small matrices; device and viewer filters differ by resolution and software. The combined figure answers the question the sorted mC heatmap was a workaround for: reading methylation against the marks in one row order, in one figure instead of two. The user: "mC heatmap was only separated because of the different interpolation method. If it can be one, then no need for specific plot or specific sort." With interpolation set per column, nothing is left to separate, so the option that chose between two layouts goes too. The old `all` matrix couldn't be used: computeMatrix built it with the non-mC options (`--missingDataAsZero --skipZeros`, the non-mC bin size), so its mC columns showed uncovered cytosines as 0 % methylation. #119 builds it by joining the `most` and mC matrices instead, so one join serves the heatmap, the `all` profiles and anything else that reads `all`. Repeated mC bins still draw as blocks under `nearest`.

**Alternatives considered**: (1) Dropping interpolation, the earlier plan ("accept it as a visible change"). Rejected by the user. (2) Leaving smoothing to ComplexHeatmap's `raster_magick_filter` or to the PDF `/Interpolate` flag. Rejected: the result depends on ImageMagick, the raster size and the viewer, and can't be tested. (3) Joining the `most` and mC matrices in R inside the heatmap script (the first version of this plan). Superseded by #119: a second join implementation could disagree with the `all` matrix that the profiles read. (4) Keeping `Heatmap_sorted__`, or `heatmap_sort_mc_after_others: false` with its own mC figure, as options beside the combined figure. Rejected by the user: the separation existed only for interpolation. (5) Keeping `Heatmap__…__mC__` as a default target. Rejected: it repeats the combined figure's mC columns in another order. It stays on demand as the way to sort mC on itself (user decision), at no cost, since the per-env rule is generic.

### plotHeatmap runs through a wrapper that copies its rasterized images, and asks for memory sized from the matrix

**Status**: superseded in phase 3. The heatmaps are drawn in R and the wrapper is deleted; the matrix-sized request stays, refit to the R script (next entry).

**Decision**: Both heatmap rules run `python3 workflow/scripts/plotheatmap_lowmem.py` (plotHeatmap with matplotlib's `RendererPdf.draw_image` patched to copy the image it is given) instead of `plotHeatmap`, and declare `mem_mb` from `heatmap_mem_mb` (`workflow/scripts/heatmap_memory.py`), computed from the matrix header. The workflow profile keeps only their runtime.
- **Model:** 1 GB + 32 bytes per matrix value + 3 MB per column, × 1.5, at least 4 GB, rounded up to a whole GB, times the attempt number. Before the matrix exists (DAG building, dry-runs) the request is the old 32 GB; Snakemake evaluates it again when it schedules the job.

**Rationale**: Heatmap jobs were being OOM-killed at 32 GB. Measured on synthetic matrices with deeptools 4.0.0 (180 bins per column), plotHeatmap's peak RSS grew with the square of the column count, about 6 MB × columns²: 22.6 GB at 60 columns and 88.8 GB at 120 with 2,000 regions, and 31 GB at 60 columns with 50,000. Interpolation made no difference; lower dpi (dpi²), narrower panels and PNG output all cut it.
- **Cause:** plotHeatmap makes the figure about 4 cm wide per column and rasterizes each heatmap. In a vector output matplotlib (3.11) draws a rasterized artist on an Agg canvas the size of the whole figure (`MixedModeRenderer.start_rasterizing`) and passes the backend a cropped view of it; the PDF backend holds every image until savefig writes the file, so every heatmap keeps a full-figure canvas alive.
- **Fix:** with a copy, peak RSS falls to 0.8 GB (60 columns) and 1.4 GB (120 columns), and the PDF's embedded image streams are byte-identical to plotHeatmap's own. What is left grows with regions × columns, about 31 bytes per value (16.8 GB at 50,000 regions × 60 columns), which the memory request covers.

**Alternatives considered**: (1) A bigger fixed request. Rejected: at 180 columns the quadratic term alone needs ~200 GB, and small runs would reserve far more than they use. (2) Lower `--dpi` or PNG output. Rejected as the default: it changes the output, though `--dpi 100` in `heatmaps_plot_params` stays a workaround. (3) Waiting for the phase 3 R heatmaps. Rejected for now: runs need to finish before then; phase 3 should draw each panel at panel resolution from binned rows so neither cost returns. (4) Patching `MixedModeRenderer.stop_rasterizing`. Rejected: savefig wraps the renderer in ways that broke an instance-level patch, and the class-level `draw_image` patch is smaller.

### Heatmaps are drawn in R one sample column at a time, at pixel size

**Decision**: `plotting_heatmap_on_targetfile` runs `workflow/scripts/R_heatmap.R` (on `plot_heatmap.R`) in `CONDA_ENV_PLOTS`. `sort_heatmap`, `plotting_sorted_heatmap_on_targetfile`, `Heatmap_sorted__` and `plotheatmap_lowmem.py` are gone, and the default heatmap target is `Heatmap__{regions,tss,tes}__all__…` (previous-but-one entry).
- **Layout:** one ComplexHeatmap `Heatmap` per matrix column in a `HeatmapList`, sharing the row order and the `row_split` into region groups. Above each column, a custom annotation draws that column's curves from `profile_data()` on `profile_limits()` (per column under `default`), so they are the ones `Profile__` shows. Below it are the x ticks and a colour bar over the column's zMin..zMax. A legend of the group dash patterns appears when there is more than one group. Region-group titles run up their slice, or across when one is taller than its slice (a small `nostrand` group).
- **Pixels:** the body of each slice is drawn by a `layer_fun` with `grid.raster(interpolate = FALSE)` at the slice's own size in pixels (`heatmap_raster_dpi`, default 150). The image is computed in R: rows averaged down to the pixel rows (`bin_rows`), or spread over them when there are fewer; bins resampled to the column width, linearly between bin centres (`bilinear`) or as blocks (`nearest`), never mixing in a missing value. `Heatmap` itself only gets a one-column placeholder matrix with as many rows as the binned image, so the slices keep their proportions.
- **Colours:** the theme ramp per data type, spread from zMin to zMax and interpolated in RGB as matplotlib does (circlize's `colorRamp2` works in LAB by default). zMin/zMax are read per column by key from `computing_matrix_scales`' file (`read_heatmap_zlim`, `scale_for_column`). Under `heatmaps_scales: default` the file is empty and the script works out one scale per data type (`default_heatmap_zlim`), with plotHeatmap's rule for each (1st/98th percentiles, the full range when a value is missing). A column with one value throughout is drawn in the ramp's middle colour, its bar labelled with that value alone.
- **Data type per column:** a sixth `type` column in the display table (the env, the context for mC, `RNA_RAMPAGE` for RAMPAGE, which the theme lookup finds under `RNA`). It picks the colours and the interpolation; in the `all` env it also tells which columns the rows sort on (the non-mC ones).
- **Memory:** `read_matrix_table` keeps the values in the data.table fread built, and the script takes one sample block at a time out of it (`matrix_block`). Row scores accumulate per sample (`row_scores`), the row order is applied per block rather than to the matrix (`row_order`), and the `default` scale's percentiles are found by counting into buckets and sorting only the buckets that hold the wanted ranks (`default_zlim_columns`, identical to `quantile()`). Peak RSS: 0.9 GB at 2,000 × 60, 1.4 GB at 2,000 × 120, 2.6 GB at 20,000 × 30, 10.5 GB at 50,000 × 60 (180 bins), against 0.8 / 1.4 / 3.5 / 16.8 GB for deeptools with the wrapper. `heatmap_memory.py` is refit to 0.5 GB + 19 bytes per value + 2 MB per column, × 1.5.
- **Sorted regions BED:** written as `--outFileSortedRegions` wrote it, except `blockStart`, which is 0. deeptools wrote the start minus the start's first digit (`int()` of the first character of a joined string).

**Rationale**: Drawing at the output's pixel size makes memory follow the figure rather than the region count, so the columns² blowup of #122 cannot come back, and the image is the same in every PDF viewer. Taking one sample at a time from a table read once avoids the two extra full copies `as.matrix` and a sort would make; that copying is what put deeptools at 31 bytes per value. Reading the z limits from `computing_matrix_scales` keeps one source for them; the y limits come from the curves drawn, as in `Profile__`.

**Alternatives considered**: (1) ComplexHeatmap's own rasterisation (`use_raster`, `raster_resize_mat`, `raster_by_magick`). Rejected: its result depends on ImageMagick and the device. It also needs the full matrix in the `Heatmap` object and redoes the colour mapping per cell, where the resampling here is done once and tested. (2) Each column's legend through ComplexHeatmap's heatmap legends. Rejected: 60–120 legends pile up in one block away from their columns; deeptools put a bar under each column. (3) `read_matrix` (a numeric matrix) plus `sort_rows`. Kept for the other scripts, but it holds the values two to three times over during the read and sort. (4) Computing z limits in the heatmap script. Rejected: it would repeat the percentile pass `computing_matrix_scales` already makes, and the two could drift. (5) Reproducing deeptools' `blockStart` value in the sorted BED. Rejected: it is a bug, and nothing reads the file. Under `heatmaps_scales: default`: (a) one scale over the whole matrix, as plotHeatmap chose it. Rejected: the `all` heatmap mixes mC percentages, ChIP log2 ratios and read counts, so one range left all but one kind of column a single colour (on chr21 the ChIP and RNA columns were solid; the range ran to ~30,000 because the mC columns' missing values switch the percentiles to min/max). (b) mC vs the rest. Rejected: RAMPAGE and sRNA still disappeared against ChIP and RNA-seq. RAMPAGE gets its own type, `RNA_RAMPAGE`, rather than a scale split by mark, so the per-type rule stays the one rule and the theme still finds it under `RNA`. A flat column (zMin = zMax) drawn at the ramp's low end, as matplotlib does, was rejected: on a diverging map that reads as strong depletion, where there is no variation at all (an sRNA size class with no reads).

### Heatmap colours by mark, a shared-scale mode, and no translation of the old deeptools plot options

**Decision** (review of cahnlab/EPICC#125):
- **Colours by mark:** `heatmap_colors` / `heatmap_interpolation` entries may name a single mark: an IP_target such as `H3K9me2`, `RAMPAGE`, or `sRNA_24nt`. A mark's own entry wins over its data type's, and a mark with no entry takes its type's. The mark is the column key's track without `_plus`/`_minus` (`column_theme_marks`).
  - `epicc run/validate/output --heatmap-colors KEY=MAP|C1:C2,…` sets the entries for one run.
  - `plot_theme_spec` checks every entry at startup.
  - An entry that names no theme type and no mark of the run gets a warning, not an error. Its columns keep their type's colours.
- **RAMPAGE colours:** RAMPAGE gets its own default map, `PRGn`. Superseded: seismic, with an entry of its own ("Builder wording for new users", below).
- **`heatmaps_scales: shared`:** one automatic range for every column. For heatmaps this is `default_zlim` over the whole matrix; for profiles it is one `default_ylim` over every curve. It is the deeptools look, so it is now chosen on purpose rather than being what `default` did.
- **Old deeptools options removed:** `heatmaps_plot_params`, `profiles_plot_params` and `heatmap_sort_mc_after_others` stop the run, and the error names each one's replacement. The translation layer (`legacy_plot_params`, `R_DRAWN_PLOT_FAMILIES`) is gone.

**Rationale**:
- The colour lookup works by mark, while scale groups stay per data type. That way, colouring H3K9me2 apart from H3K27me3 does not change their `default` range.
- A typo in a mark name only costs a colour, so a warning is enough. Requiring an entry for every mark would make the option all-or-nothing.
- Translating the old flags kept an option surface that had no future. The options file and builder no longer write those options, and a run that stops with the replacement named is clearer than a silent translation.

**Alternatives considered**:
1. Make the display table's `type` per mark (`ChIP_H3K9me2`). Rejected: the type also groups columns for `heatmaps_scales: default`, which would then become per mark, almost the same as `type`.
2. A colour column in the sample sheet. Rejected: colours are about how the output looks, and a sheet column would put them into the analysis keys' source.
3. Fail on an unknown key. Rejected as too strict for a cosmetic setting.

### Heatmaps and profiles of a full run are chosen by matrix kind

**Decision**: `plot_heatmaps` and `plot_profiles` list the matrix kinds (`regions`, `tss`, `tes`) whose heatmaps and metaplots a full run draws. The default is all three, and `[]` draws none. `epicc run/validate` take `--heatmaps` / `--profiles` (`all`, `none`, or a comma list), and the builder has a checkbox per kind. Only `define_final_combined_output` reads them, so `epicc output` can still make any single plot.

**Rationale**: #130: computing the matrices over all genes and TEs is slow, and these plots aren't always wanted. Matrices are only pulled in by plot targets, so dropping a plot also drops its `computeMatrix` work, and with no heatmap of a kind the `all` join and the scales go too. Jon listed four designs. Per-family lists cover the case that matters most (no heatmaps/profiles) and the partial ones (TSS profiles only) without reworking `full_analysis`.

**Alternatives considered**: (1) One yes/no for both. Rejected: heatmaps and profiles cost and serve differently. (2) Two yes/no toggles. Rejected: a single matrix kind is a common want, and the list costs no more to use. (3) A tiered `plot_output` replacing `full_analysis`, with switches for UpSet, browser and PCA too. Deferred: a larger change to a long-standing option, and those plots are cheap next to the matrices. The lists fit under such a tier's `custom` mode if it comes.

### Heatmap and profile targets: comment lines dropped, region groups from separate files

**Decision**: Every matrix target drops comment lines (`#…`, UCSC `track` and `browser` lines) wherever they are, and a first remaining line that isn't BED is its header (`target_regions.py`, which `has_header`, `is_stranded` and the matrix rule share). Region groups of one heatmap or profile come from separate files: `heatmap_target_file` may be a list, and `epicc output --input-file a.bed,b.bed` passes one for `heatmap` and `metaplot`. Each file is one computeMatrix `-R` per strand pass, its group named `g1`, `g2`, … there; `merging_matrix` puts the groups back in the order given, each followed by its nostrand group, and renames them to their region labels: `heatmap_target_labels` (`epicc output --region-labels`) when given, else the target's name for a single file (so nothing changes for one) and each file's name for several. A file with no stranded region at all keeps its own name (a TE file of `.` beside a stranded gene file is `TEs`, not `TEs_nostrand`). Two groups of one name, or a name equal to another's `<label>_nostrand`, are refused, when a target needs the groups rather than at startup, so a run that never draws the heatmap target isn't stopped by its files. A file whose every region has 12 columns keeps them (BED12 blocks, for `--metagene`); others are written as BED6. Each group is sorted on its own, as before. Passes run only when they have regions.

**Rationale**: deeptools 3 read a `#` line as the end of a region group; deeptools 4 panics on it, and on `track` lines. Before this, an unstranded target with such lines failed in computeMatrix, and a stranded one lost its groups without a word (the strand split's `awk` dropped the lines). Files are what deeptools 4 itself groups by, a group's name comes for free from its file, and one region set can be reused in several plots without editing it. Running only the passes with regions also fixes a target of `+` regions alone, whose empty minus pass made computeMatrix panic. Naming groups only at the merge keeps labels cosmetic: computeMatrix, the slow step, never sees one, so renaming a group redraws the plots and reruns only the merge (a stream over the matrix).

**Alternatives considered**: (1) Keeping deeptools 3's `#` convention by splitting on those lines. Rejected (user's choice): files are simpler to make and reuse, and a `#` line in someone else's BED is far more often a header or a note than a group separator. (2) Concatenating the files into one BED. Rejected: computeMatrix would make one group of them. (3) Relabelling in each pass's matrix after the file or label, as the first version of this change did. Rejected: a label change then reran computeMatrix, and two files of one name had to be renamed on disk. (4) Stopping the run on a strand check it can't read (the review's first fix). Rejected (user's choice): the check is cheap to work out again from the file, so a check older than its file is rerun by Snakemake and one holding an old verdict is recomputed in place.

### Line profiles: colour names the sample, dash the mark; rows of panels per mark or sample

**Decision**: In `Profile_pergroup__` the colour is the sample's and the dash pattern is tied to the mark (with the assay where it varies, and the strand half), the same pattern for a mark in every sample, with two legends (`sample`, `mark`). `Profile__` draws a row of panels per mark, or per sample under `plot_order.group_by: sample`, wrapped at the theme's `profile_panels_per_row` (6). A new `Profile_permark__` draws a panel per mark (every mark of `all` on its own), a line per sample, region groups by dash. The theme's `dash_cycle` has ten patterns; past ten, patterns repeat and the log names the values sharing one. Under `plot_allreps`, a genome of at most 10 samples gives each sample a tab10 hue and each replicate a lightness step of it, kept only when every shade stays nearer its own sample's colour than any other sample's (CIE76 ΔE), the step narrowing per sample until it does; otherwise replicates share their sample's colour and the replicate joins the dash, so no two lines of a panel share both.

**Rationale**: The dash used to be a rank among the lines of one colour, which matched the mark only when every sample had every mark: a sample without one mark drew its next mark in the first pattern, so two marks looked alike. Rows per mark put the samples of a mark side by side, which is what the eye compares, and follow the order the user chose for the columns. The per-mark plot sits between the per-group plot (everything in one panel) and the per-column one (one sample per panel). tab20, the default palette, pairs a dark and a light half of one hue for neighbouring samples, so shading replicates on it would drift into the next sample; tab10 gives each sample a hue of its own.

**Alternatives considered**: (1) `facet_grid(mark ~ sample)`. Rejected: it can't give each panel its own y axis (`heatmaps_scales: sample` and `default` need one) and leaves empty cells in an incomplete design; separate row plots stacked with patchwork do neither. (2) Rows of panels per data type in `Profile_pergroup__` to keep the number of marks per panel low. Not done (user's choice); ten dash patterns instead. (3) Point markers on the curves past six marks. Rejected: on a hundred bins they clutter more than they tell apart. (4) Replicates by dash pattern. Rejected: the dash belongs to the mark.

### Fixed plot ranges are set per plot and per kind of plot, by `epicc output`

**Decision**: `epicc output` fixes the range of the columns of a data type or mark (looked up as `heatmap_colors` is) with three flags, each `KEY=MIN:MAX,…`: `--heatmap-plot-range` (a heatmap's colour scale), `--profile-plot-range` (a metaplot's y axes and the profiles above a heatmap's columns) and `--browser-plot-range` (a browser's track y axes); a flag given with another plot type is refused. They reach only the plot rules, through the display tables. `epicc run` and `validate` refuse an options file that sets `plot_ranges`. A curve beyond its panel's range runs along the edge. A panel of several columns spans the ranges given joined with the range its other columns take, so a range set for one mark doesn't flatten the others against an edge; a key that names no data type or mark of the run gets a warning, as a `heatmap_colors` entry does. `--no-heatmap-profile` (a theme key, `heatmap_profile`, on run, validate and output) leaves out the profiles above the heatmap columns.

**Rationale**: A range is chosen after looking at one plot, for one set of regions; one range per type over a whole run would rarely fit genes, TEs and peaks alike. A heatmap carries two scales, colours over the region values and the average profile above them, which seldom share a range, so one flag per kind of plot says which it sets. Resolving them in Python into the display table keeps the data rules untouched, so a range never reruns a matrix or a browser extraction. ggplot widens a facet's axis for any data beyond it, so a narrower range needs the curve clamped.

**Alternatives considered**: (1) A theme key usable from the options file. Rejected (user's choice) for the reason above. (2) Naming it `--heatmap-scales`. Rejected: too close to the existing `--heatmaps-scales`, which picks the scaling mode. (3) Applying the browser range in `prep_browser_on_region`. Rejected: that rule extracts the data, and a range would rerun it. (4) One `--plot-range` for every plot type (the first version of this change). Rejected (user's choice): on a heatmap it was unclear whether it set the colours or the profiles above them.

---

## Plots: UpSet and PCA

### UpSet plots compute only what they draw: the 30 largest intersections

**Decision**: `upset_common.R` gains `upset_shown`, `upset_type_queries` and `upset_set_sizes`, used by all three UpSet scripts. The shown intersections (the `n_intersections = 30` largest exclusive intersections, ties at the cutoff kept) are found from the data. Colour queries are made for those alone. `upset()` is given only their rows, and the set-size bars are drawn from totals over every row, as a `geom_col` layer with its own data keyed through ComplexUpset's set-name encoding (read from its exported `upset_data()`). The rule moves from the 1 GB to the 8 GB profile tier.

**Rationale**: #132 reported `plotting_upset_regions` running out of 64 GB with 30 sRNA samples. Two causes, both growing far faster than the plot. (1) One `upset_query` per combination of a type's sample columns, `2^k - 1`. sRNA types are size classes, each with a column per sample, so 30 samples meant over a billion queries. The script's guard only compared each `choose(k, j)` with the integer limit, which 30 passes; the peaks and TSS scripts had no guard. (2) ComplexUpset builds matrices of rows x observed exclusive intersections before keeping 30, which reached 19 GB at 30 samples x 60k clusters even with (1) fixed. With both fixed, synthetic sRNA data with realistic sharing (genotype groups of three replicates) peaks at 0.66 GB for 30 samples x 60k clusters, 1.6 GB at 200k, and 2.6 GB for 60 samples x 200k. Renders are byte-identical to the old code's at 200 dpi (sRNA, 12 samples; ChIP-like peaks, 12 replicates over 3 marks).

**Alternatives considered**: (1) Passing the shown intersections as `upset(intersections = ...)`. Rejected: for an explicit list ComplexUpset enumerates every possible intersection of all sets (`all_intersections_matrix`), 2^180 for 30 sRNA samples. (2) A bigger memory request only. Rejected: the growth is exponential in samples per type, so no request keeps up. (3) `encode_sets = FALSE`, so the bar layer could use plain set names. Rejected: the encoding exists so a `-` in a label can't split ComplexUpset's intersection ids. (4) Fewer queries but every row still given to `upset()`. Not enough: cause (2) alone still reached 19 GB at 30 samples.

### sRNA cluster UpSet plots: a page per size class, sets per library or sample

**Decision**: `R_Upset_plot_clusters.R` draws every size class together (the old plot), one page per size class with the clusters found only as that class, and one with the clusters found as several classes, dots coloured by class. Its sets follow a new option, `srna_upset_allreps` (default `true`): one set per library; `false` gives one per sample, replicates pooled, with `srna_upset_require_all_reps` asking every replicate to have the cluster as that class (a cluster found in some replicates only drops out of the sample's sets, and is drawn as `{sample}_Not consistent` on the mixed page only). `upset_allreps` keeps its meaning and default (`false`) for the peak and TSS plots. `upset_n_intersections` (default 30, at most 500) sets the intersections drawn per page in all three UpSet scripts. A cluster's size class always comes from every library. The rule passes the replicate grouping as a `library label=sample label` map. The options are parsed as booleans, so a quoted `"false"` (truthy before) means false.

**Rationale**: With many libraries the size classes compete for the same intersections on one page; a page per class shows how each class is shared between samples. Separate switches because the defaults differ: merged peaks are the usual view for ChIP, while per library keeps a single sRNA sample's replicates comparable. The grouping can't come from the ids: in the pipeline they are mapped names (`{Sample_ID}__{Genome}`). The 500 cap keeps the page (0.25 in per intersection) within PDF viewers' size limit.

The peak and TSS plots, until then two near-identical scripts, are one, `R_Upset_plot_regions.R` (its wording from the env, its region column read from the file), drawn in the same style as the sRNA pages from helpers in `upset_common.R`: title and subtitle, sets ordered by mark then natural label order, one band per sample, dotted column guides, page height from the matrix rows.

**Alternatives considered**: (1) One `upset_allreps` for every UpSet plot. Rejected: no single default suits both. (2) Inferring replicate groups in R from the labels. Rejected as above; kept only as a fallback when the script is run by hand. (3) Hard-coding 30 intersections. Rejected: class pages often have fewer sets, and large studies want more.

### PCA from the replicate coverage tracks, log2

**Decision**: The ChIP and ATAC PCAs summarize the replicates' coverage bigwigs with `multiBigwigSummary`, as mC already did, instead of the BAMs with `multiBamSummary`, and `plotPCA` gets `--log2` (not for mC). A `plotPCA` failure fails the job. `PCA__all_chip__` is drawn only when a genome has both ChIP and ATAC.

**Rationale**: `multiBamSummary` writes raw read counts, so library depth made the components: on pombe the WCE, the deepest library, took 96% of PC1 alone. The coverage tracks are CPM by default, need no BAM (released under `keep_final_bams: false`), and are always kept. On the same pombe data, CPM-normalized `multiBamSummary` counts with `--log2` (tried by hand, not the coverage tracks this rule reads) split by mark and genotype instead (PC1 52% H3K4me3, PC2 38% WT H3K9me3); the PCA from the tracks has not been drawn on pombe yet. The old error branch printed "insufficient data" for any failure and wrote an empty PDF; it had hidden for every run that deeptools 4 removed `--transpose`.

**Alternatives considered**: (1) CPM-normalizing the `multiBamSummary` counts in a script. Rejected: an extra step for what the tracks already hold, and it still needs the BAMs. (2) Keeping the placeholder for runs with too few samples. Rejected: the targets already ask for a PCA only with three samples or more.

---

## Sample Sheet and Options Builder

### epicc-builder as a self-contained, offline HTML5 application

**Decision**: The sample sheet and options file builder is a single HTML file (`tools/epicc-builder.html`) that can be opened directly in any modern browser without a server, internet connection, or Python environment. It is also deployed to GitHub Pages for users who prefer not to download the file.

**Rationale**: The original epicc-builder was a Streamlit web application that required a running Python server and became broken when the hosting environment changed. A self-contained HTML file has no runtime dependencies, works on air-gapped HPC login nodes, and can be committed to the repository and versioned alongside the pipeline code it describes. Tabulator (a JavaScript library that can be bundled into a single file) provides the interactive table functionality.

**Alternatives considered**: Rebuilding as a Streamlit or Flask app. Rejected because server-side apps require deployment infrastructure and introduce a runtime dependency that can fail independently of the pipeline. A CLI tool was also considered but rejected because tabular data entry is substantially more usable with a graphical interface.

### Commented samples in the builder

**Decision**: `tools/epicc-builder.html` classifies a `#` line the way `read_sample_sheet` skips it (first non-whitespace character `#`). After the header, a `#` line with at least as many tab-separated fields as the required columns, and not a commented-out header, becomes a commented sample row: the prefix (`#`, `# `, `  ## `, …) is stored and the row is greyed out but editable. Every other `#` line, and every blank line, is a note kept verbatim: before the header in `sheetPreamble`, after the last row in `sheetTrailer`, otherwise on the row that follows it. Commented rows skip all validation and are left out of the cross-row checks, with two exceptions: an active row whose `Control` names a commented sample is an error, and a commented row sharing an active row's `Sample_ID` is a warning. A commented row's `Levels` is written back verbatim unless its factor cells were edited, and the sheet's factors come from active rows first (issue #65).

**Rationale**: The pipeline never sees a commented row, so errors on it would block export for nothing. The Control case is an error, not a warning: `samplefile_validation.py` rejects a Control that matches no Sample_ID, and a commented control is exactly that. Keeping the prefix and the notes is what makes import→export byte-identical. A parked row may come from an earlier design with different factors, so rebuilding its Levels from the current factor columns would silently drop or blank some of them.

**Alternatives considered**: (1) Treating every `#` line after the header as a sample. Rejected: section headings and other prose would become broken rows. (2) Dropping non-sample comment lines on import. Rejected: the round trip would lose them. (3) A warning for an active row pointing at a commented control. Rejected because the pipeline refuses that sheet. (4) Writing notes in "Copy as command". Not done: its printf format needs a fixed number of columns, so only Export TSV writes notes; commented rows are written by both.

### Builder wording for new users; RAMPAGE seismic, no TF colour type

**Decision** (cahnlab/EPICC#128, comment of 2026-12-01): the options form speaks to someone with little pipeline background.
- **Two tiers:** "Required Parameters" and "Optional Parameters" are larger headings than the sections, and a note under the second says every section after it, the advanced panels included, has a default.
- **Folders:** a Folders section holds the results folder (`output_dir`, new to the form; blank is not exported, so the pipeline's `results` applies, and the help says where that is in a clone and in a conda install) the EPICC folder (`repo_folder`, reworded as "the folder that holds EPICC itself, not your data") and the temporary-folder toggle (`use_node_tmpdir`), which is about where files go rather than what is produced.
- **Plain help** on the JASPAR file (with a link to JASPAR's downloads), the TMPDIR toggle ("if unsure, leave this off"), SEACR's `non`, heatmap scales, heatmap sort, profile average (`profiles_scale`, relabelled), browser scales and fingerprint samples.
- **SEACR `norm` by default, `non` kept as a choice:** `non` is SEACR's own keyword, so it stays as the option's value (not renamed to `none`), and the menu shows "non (no normalisation)". `buildSelectRow` takes `[value, label]` pairs for this. The help and the options-file comment now give SEACR's own advice (`norm` unless target and control are already normalised to each other, and EPICC passes raw coverage) instead of the old "`non` with an IgG control"; the default becomes `norm` (options file, builder and the rules' fallback); an options file that sets `non` keeps it.
- **One caller's settings per peak-calling job:** `calling_peaks_pe`/`_se` call MACS2, epic2 and SEACR peaks, choosing the tool in the shell. They used to take every caller's settings as fixed params (`chip_macs2_params`, `cut_macs2_params_*`, `epic2_params`, `seacr_norm`, `seacr_threshold`), so changing any one of them reran every peak call and everything downstream, ChIP-seq MACS2 included. One `caller_args` param (`peak_caller_args` in `ChIPseq.smk`) now holds only the job's own caller's settings: the MACS2 string for its assay and layout, `epic2_params`, or `"<norm> <threshold>"` for SEACR. The shell change reruns every peak call once; after that a setting reruns only its caller's jobs.
- **`epicc clean` follows `output_dir`:** with the results folder now in the form, `clean --tmp` / `--intermediates` resolve the output directory as `epicc cache` does (`--output-dir`, the `--options` file's `output_dir`, `results`), where they used to look only at `--output-dir` or `results/`.
- **Heatmap colours:** no `TF` row and no `TF` theme type; RAMPAGE's row reads RAMPAGE (its key stays `RNA_RAMPAGE`) and its default is seismic; a mark's placeholder names the type it falls back to ("as ChIP"); any mark can be typed under "Add a mark"; the rows follow edits to the sRNA heatmap sizes.

**Rationale**: The builder is the prescribed way to write sheets and options, so its wording is the documentation most users read. The TF data type has had no columns since the TF env was folded into ChIP: a TF mark is a ChIP mark, takes ChIP's colours, and gets a range of its own under `type` like any IP target; the row only suggested a distinction that does not exist. RAMPAGE's `PRGn` came from a misread request; seismic matches the other tracks. It keeps an entry of its own rather than falling back to `RNA`, so colouring RNA-seq doesn't recolour RAMPAGE, which sits on a range of its own. Typed marks let an options file be written before, or without, its sample sheet.

**Alternatives considered**: (1) Renaming SEACR's `non` to `none` in the options file. Rejected: SEACR takes `non` on its command line, so the pipeline would have to translate it, and older options files would need both. (2) Keeping the `TF` type for users who set it. Rejected: it colours nothing; an entry naming it now gets the startup warning for an entry matching no type or mark. (3) Dropping RAMPAGE's entry so it falls back to `RNA`. Rejected: an `RNA` colour would then recolour RAMPAGE too. (4) Taking the JASPAR file from a URL picked by taxonomic group. Deferred: it changes how the pipeline gets the file (a download rule, a fallback when JASPAR moves a file), beyond the form. Since done: see "One JASPAR database per genome" below.

---

## Performance and Disk Usage

### Configurable intermediate file retention with tiered presets

**Decision**: The `keep_intermediates` options key accepts four tiers: `none`, `standard`, `all`, and `custom`. The default is `standard`, which keeps per-replicate final BAMs and deletes trimmed FASTQs, merged BAMs, ATAC shifted BAMs, and bisulfite CX reports. A `maybe_temp()` helper in the Snakefile conditionally wraps output paths with Snakemake's `temp()` based on the resolved tier.

**Rationale**: Large intermediate files (trimmed FASTQs can reach 50 GB each; merged BAMs are also substantial) accumulate quickly in multi-sample experiments. Snakemake's `temp()` mechanism handles automatic deletion after downstream rules consume the file, but it was previously all-or-nothing. Users running on NFS-backed HPC storage have strong incentives to minimize disk footprint, while users doing exploratory analysis may want to retain intermediates for inspection. Tiered presets provide sensible defaults without requiring per-file configuration.

**Per-file defaults rationale**:
- Trimmed FASTQs deleted by default: re-trimming from raw data is fast; raw FASTQs are the authoritative inputs and are typically archived separately.
- Per-replicate final BAMs kept by default: these are frequently loaded in IGV or used for custom downstream analysis outside the pipeline.
- Merged BAMs and shifted ATAC BAMs deleted by default: consumed entirely by downstream bigwig/peak rules; large and easily regenerated.

**Alternatives considered**: A single boolean `keep_all_intermediates`. Rejected because it provides no middle ground — the most common need (keep BAMs, discard FASTQs) cannot be expressed.

### Processed reads are temp by default, kept on request

**Decision** (cahnlab/EPICC#159, #161): the trimmed reads, and for sRNA the deduplicated and depleted ones, stay temp under every `keep_intermediates` tier but `all`. `keep_trimmed_fastqs` keeps all of them, sRNA's included. The builder's retention help tells users who expect to add a reference genome or change alignment settings to choose `all`, or `custom` with that toggle on.

**Rationale**: Disk space matters more by default than compute repeated after a reconfiguration. A genome added in a later run needs the temp reads made again, and Snakemake reruns every job whose input a running job makes, so the steps of the genomes already done rerun with it (`ancient()` does not help: it skips the propagation only when the input exists, which a temp file does not). That cost falls only on runs that are reconfigured, and users who expect to reconfigure can say so with one option, which then covers every env alike.

**Alternatives considered**: (1) Keeping sRNA's starting reads always (a hard-linked copy, briefly on #161). Rejected: it made sRNA the one env that keeps processed reads by default, against the disk-space default every other env follows. (2) An input function that omits the reads when a job's outputs exist. Rejected: a code-triggered rerun of that job would then run without its reads.

### SAM-to-disk eliminated in ChIP and ATAC mapping

**Decision**: The `bowtie2_map` and `filter_chip` rules were merged into single piped shell commands. Bowtie2 writes to stdout, which is piped through `samtools view`, `samtools fixmate`, and `samtools sort` before producing the first BAM written to disk.

**Rationale**: SAM format is uncompressed and roughly 3-5x larger than an equivalent BAM. Writing a SAM to NFS storage and immediately reading it back for conversion is wasteful in both I/O and disk space. On high-latency NFS mounts, eliminating this round-trip provides a measurable speedup. The piped approach also reduces the number of intermediate BAMs from three to one.

**Alternatives considered**: Keeping separate rules but marking the SAM output as `temp()`. Rejected because the SAM file would still be written and read through NFS storage; the file simply gets deleted afterward. Piping avoids the I/O entirely.

### Merge rules pipe `samtools merge -u` into `samtools sort`

**Decision**: BAM merging rules for ChIP and RNA-seq pipe uncompressed merge output directly into sort, eliminating a temporary merged BAM on disk.

**Rationale**: Intermediate unsorted merged BAMs are large (sum of all replicate BAM sizes) and immediately consumed by sort. Writing them to disk provides no benefit and doubles the transient disk footprint of the merge operation.

---

## Testing Strategy

### S. pombe as the primary integration test organism

**Decision**: A full multi-assay integration test uses publicly available S. pombe data (18 samples: ChIP-seq H3K9me2/me3/H3K4me3, RNA-seq, sRNA-seq) rather than a synthetic or downsampled A. thaliana dataset.

**Rationale**: S. pombe has a small genome (~12.5 Mb, 3 chromosomes) that makes full end-to-end pipeline runs practical on a laptop or single workstation in approximately 70 minutes. Using real published data from established labs (Kim et al. 2024 GSE156069, Ekwall lab GSE280066, Chang et al. 2017 GSE97746, Martienssen 2025 GSE278839) ensures the test exercises realistic data characteristics — mapping rates, peak shapes, differential expression patterns — rather than idealized synthetic data.

**Alternatives considered**: Subsetting an Arabidopsis dataset to a single chromosome. Rejected because chromosome-subset data introduces edge cases in reference genome indexing and annotation processing that do not reflect normal usage, and the Arabidopsis genome is larger enough that even a single chromosome produces a slower test than the complete pombe genome.

### Three-tier test structure: unit / dry-run / post-run

**Decision**: Tests are organized into unit tests (`tests/unit/`), integration dry-run tests (`tests/integration/test_pombe_dryrun.py`), and post-run validation tests (`tests/integration/test_pombe_postrun.py`). Post-run tests are marked `@slow` and auto-skip when no completed pipeline run is present.

**Rationale**: Dry-run tests (Snakemake DAG resolution without executing rules) catch the majority of configuration and wiring errors quickly without requiring compute resources or data downloads. Unit tests for `sample_sheet.py` functions catch logic errors in the parsing and validation layer without invoking Snakemake. Post-run tests verify output file existence, format integrity, and expected content after a real execution. Separating these tiers allows rapid iteration during development while preserving thorough validation for release.

### Rule command tests use synthetic SAM data

**Decision**: `tests/unit/test_rule_commands.py` constructs minimal synthetic SAM records in memory, runs the actual samtools pipeline commands extracted from rule shell blocks, and validates the BAM output.

**Rationale**: The most failure-prone rules after the SAM-to-disk elimination are the piped alignment rules (filter_chip_pe, filter_chip_se, filter_rna_se). These are difficult to test via dry-run because Snakemake cannot verify that a shell pipeline produces correctly sorted, filtered output. Testing the shell commands directly on synthetic data catches samtools flag errors, sort order issues, and pipe failures without requiring a real alignment run.
