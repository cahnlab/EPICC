# CLAUDE.md

EPICC (Epigenetic Pipeline for Integrative Chromatin Characterization) — Snakemake pipeline for ChIP-seq, RNA-seq, small RNA-seq, bisulfite methylC-seq, and direct methylation from long-read sequencing.

## Running the Pipeline

```bash
conda create -n epicc -y -c conda-forge -c bioconda --file config/epicc-env.txt && conda activate epicc
epicc run --samples your_samples.tsv --cores 12              # local
epicc run --samples your_samples.tsv --profile profiles/slurm # SLURM cluster
epicc validate --samples your_samples.tsv                     # config check + dry-run
epicc validate --build-envs --samples your_samples.tsv        # pre-create rule conda envs
                                                              # (run from a login/dev node
                                                              # before sbatch-wrapped runs
                                                              # on clusters where conda
                                                              # env create fails inside a
                                                              # SLURM allocation)
```

`epicc` is a thin argparse wrapper around snakemake; subcommands are `run`, `validate`, `output`, `unlock`, `register`, `cache`, `perf`, `clean`, `init-profile`. Anything after `--` is forwarded to snakemake, except that `--config key=value` (or `-C`) entries there are merged into `epicc`'s own single `--config` block (`_split_passthrough_config`, used by `run`/`validate` and `output`): Snakemake keeps only the last `--config`, so a second block would silently drop `epicc`'s keys. Raw `snakemake ...` invocations still work but bypass `epicc`'s placeholder-detection and TMPDIR routing.

`validate` and `output` take the same data options as `run`. Flags, profiles and `epicc output`: `.claude/rules/epicc-cli.md`.

## Development Stage

EPICC is in development and has no release yet. Until the conda package ships:
- Reruns caused by changing the pipeline's code don't matter. A PR may edit a rule's shell text, params or outputs, or a script, even when that reruns jobs of existing results trees; the note in `.claude/rules/small-rna.md` on editing `build_structural_rna_db`'s shell only when needed (each edit reruns cmscan for every genome) is not a reason to hold back a change that needs it edited.
- There is no backward compatibility, for the same reason: nothing in the code, the messages, the docs or the tests is there for old options, sample sheets, rule names, output paths or results trees. A renamed or removed option gets no check of its own: like a typo, it is an unknown option, which stops the run, named with the file to edit.
- Each PR still aims at a finished design, so that what it touches, rules above all, needs no further edit: settle names, paths, params and shell text before it merges, and fix in the same PR (comments included) what a later one would otherwise reword.
- What does matter now is the pipeline's own behaviour for users: a *setting* change (plot order, labels, theme, a caller's options) reruns only the steps it affects. That is design, not compatibility, and stays.

From release 1.0 on, backward compatibility is kept: options files, sample sheets and results of a 1.x version keep working in the next ones, and reruns caused by code changes count. This section is to be revised then.

## Topic files

The details of each area are in `.claude/rules/`. Claude Code loads one by itself when a file it covers is opened with Read, Edit, Write or a plain `cat`. A `grep`, a `sed -i` or a script doesn't trigger that, so **read the topic file before changing its area**, and for `workflow/Snakefile`, which touches every area, the ones your change concerns. Reviewing a diff or a PR opens no file either: read the topic file of each changed file first.

| File | Read it before changing |
|---|---|
| `epicc-cli.md` | `epicc` subcommands and flags, path arguments, profiles and per-rule resources, `epicc output`, `epicc clean` |
| `options.md` | any option, its default, checks or error message; target files, labels and names; TMPDIR routing |
| `sample-sheet.md` | sheet columns and their checks, Sample_IDs, output file names |
| `chip-atac.md` | ChIP, CUT&RUN, CUT&Tag, ATAC: merged controls, pseudo-replicates, peak callers, IDR, aligners, motifs and JASPAR, MAnorm |
| `rnaseq-deg.md` | gene counts, RPKM, edgeR for RNA and sRNA, GO |
| `small-rna.md` | structural RNA depletion, Rfam, NEXTflex, ShortStack |
| `methylation.md` | Bismark, CX reports, conversion controls, DMRs, dmC (modBAM, bedMethyl) |
| `sample-cache.md` | sample registration and UIDs, the cache tree and its digests, `temp()` and kept files, per-replicate tracks, BAM inputs |
| `genome-prep.md` | genome files, downloads and retries, gene and TE BEDs, bedGraph to bigwig |
| `plot-matrices.md` | computeMatrix, heatmaps, profiles, their scales and memory, deeptools versions |
| `plot-style.md` | plot labels, order, sample colors, themes, browsers, UpSet, PCA |
| `builder.md` | `tools/epicc-builder.html` |
| `user-docs.md` | the pages of `docs/` |
| `dev-tools.md` | the log profiler, the test-data script |

Write what a change teaches in the topic file it belongs to, in the same PR. This file is only for what every session needs, and it should stay short. A new source file goes into the `paths:` of its topic (`tests/unit/test_topic_files.py` checks).

## Architecture

### Snakemake Structure

- `workflow/Snakefile` - Main orchestrator; loads config, parses sample metadata, includes rule modules
- `workflow/rules/` - Modular rule files:
  - `environment_setup.smk` - Reference genome preparation (FASTA, annotation, TE files, Rfam and JASPAR databases)
  - `sample_tree.smk` - Per-sample work in the sample cache: download, trimming, FastQC, alignment, gene counts, methylation calls, sRNA depletion and ShortStack, BAM and dmC inputs
  - `sample_tracks.smk` - Per-replicate bigwigs in the sample cache
  - `ChIPseq.smk` - Aligner indices, merged replicates, fold-change tracks, peak calling, IDR, motifs, differential peaks
  - `ATACseq.smk` - ATAC-seq shifted BAMs, peak calling, merged tracks (shares ChIP conda env)
  - `RNAseq.smk` - STAR index, merged tracks, differential expression (edgeR), GO, RAMPAGE TSS
  - `mC.smk` - Merged CX reports and tracks, DMR analysis (metilene or DMRcaller), methylation stats
  - `smallRNA.smk` - Structural RNA indices, joint ShortStack run, differential clusters
  - `combined_analysis.smk` - Cross-datatype heatmaps, metaplots, browsers, UpSet plots, PCA
- `workflow/scripts/` - R and Python scripts for statistical analysis, plotting, and sample-sheet utilities
- `workflow/envs/` - Conda environment YAML files per analysis type

### Sample Sheet and Naming

Sample metadata is a TSV file with 10 columns:

`Assay | Genome | Levels | Replicate_ID | Read_files | Read_layout | IP_target | Control | Peak_type | Comments`

- **Sample_ID** is derived, never a column: `{level values}_{tag}_{Replicate_ID}` (`WT_ChIP_H3K9me2_rep1`).
- Up to and including trimming, files are named by the bare `Sample_ID`. From alignment on, by `mapped_name` = `{Sample_ID}__{Genome}`.
- Merged replicates (analysis samples) are `{Assay}__{levels_label}__{IP_target}__{Genome}` (`ChIP_broad__WT__H3K9me2__Spombe`).
- `__` separates fields of output paths, so no name may contain it (`config_validation.name_problem`).
- Assays: `ChIP`, `CUT_RUN`, `CUT_TAG`, `ATAC`, `RNAseq`, `RAMPAGE`, `sRNA`, `WGBS`, `WGBS_nd`, `PBAT`, `EMseq`, `dmC`. Env mapping: `ChIP`/`CUT_RUN`/`CUT_TAG` → `ChIP`, `ATAC` → `ATAC`, `RNAseq`/`RAMPAGE` → `RNA`, `sRNA` → `sRNA`, `WGBS`/`WGBS_nd`/`PBAT`/`EMseq`/`dmC` → `mC`. Inside, `Assay` and `Peak_type` are folded into one token (`ChIP_broad`).

Central sample-sheet logic lives in `workflow/scripts/sample_sheet.py`.

### Results and Sample Cache

- Snakemake 9.0+. Results go to `{output_dir}/{env}/` (`ChIP`, `ATAC`, `RNA`, `sRNA`, `mC`, `combined`); genomes to `{genome_dir}/{ref_genome}/`. Both directories default to `results` and `genomes` respectively, configurable via `output_dir`/`genome_dir` config keys or `epicc --output-dir`/`--genome-dir` CLI flags.
- In Python context (input/output/params), paths use `RESULTS_DIR`/`GENOMES_DIR` variables. In shell blocks, paths use `{config[output_dir]}`/`{config[genome_dir]}` Snakemake substitution.
- Per-sample work (reads, alignments, counts, calls, tracks) runs once in `{output_dir}/sample_cache/{uid}/…`, in directories named by a digest of the settings that change their bytes. The UID comes from the sample's inputs, never its name. The results tree links to it under the sample's names.
- Checkpoint files in `{output_dir}/*/chkpts/` control re-running analyses; delete to force rerun.

### Configuration

- `config/epicc-options.yaml` - Main options file. Genomes are under `genomes:`, read in rules as `config["genomes"][ref_genome][field]`, an optional field with `.get(field, "")`.
- `config/example_samples.tsv` - Documented sample-sheet template (copy and edit; pass to epicc via `--samples`)
- `profiles/slurm/config.yaml` - SLURM executor settings

## Rules That Apply Everywhere

**Reruns.** Snakemake reruns a job when its params, inputs or shell text change.
- A label, color, theme or plot order never goes into the params of a rule that computes data: only plot rules take them.
- The scripts are named in the rules' shell text (`{SCRIPTS_FOLDER}/<script>`, or a constant), never as params or inputs, so a moved clone, or a new version installed in another environment, reruns nothing. A script chosen by a setting is a param by its file name only (`{SCRIPTS_FOLDER}/{params.script}`); a shipped data file is a param as the options file gives it, its place a resource (`create_GO_database`). No output, log included, joins `REPO_FOLDER`: an installed EPICC's own folder may be read-only. `tests/unit/test_packaging.py` checks both.
- Cache rules take params only from the UID and digest tables, never a Sample_ID. A setting that changes a step's bytes goes into its digest.
- Never make a cache file `temp()` if a link points to it.
- Changing an env YAML reruns every rule that uses it. New plotting packages go in `epibutton_plots.yaml`, not `epibutton.yaml`. Name a new env file `epibutton…`.

**Options.** An unknown option, sheet column or profile rule stops the run. A new option needs, in the same PR: `config/epicc-options.yaml`, `KNOWN_OPTIONS` and a value check in `config_validation.py`, a field in the builder (or a line in `NO_FIELD` of `tests/unit/test_builder_all_options.py`), and the user docs. A name (analysis, genome, label) never goes through `--config`, which turns `2024.10` into a number, but through the merged options file.

**Main process and jobs.** Cluster jobs parse the Snakefile again. Only the main process (`workflow.is_main_process`) may query the network, write `.epicc/` records or give startup warnings; jobs read what it recorded.

**Shell.**
- `shell.prefix` must keep `set -euo pipefail` at its head: registering a prefix turns Snakemake's strict mode off, and rule bodies end in `| tee`.
- Only what bash 3.2 has, as macOS ships it: no `mapfile`, `declare -A` or `${x,,}`; an array that can be empty is `${a[@]+"${a[@]}"}`; a block with a `trap … EXIT` is `( … ) | tee`, not `{{ … }}`, whose trap never runs there (`tests/unit/test_bash_version.py`).
- Scratch goes in `$TMPDIR`, never `/tmp`; the large scratch of STAR and Bismark goes in a `work.*` folder beside the outputs in the cache.
- `samtools sort -T` goes under `$TMPDIR` or a fresh `work.*` folder: with a prefix already in use it exits 0 with reads missing.
- Never glob on an open sample name (`PE__{name}*`): `X__ColCEN` is a prefix of `X__ColCEN_v2`.
- User text (paths, URLs) never goes into a printf format: `printf "%s\n" "$src"` (`tests/unit/test_printf_formats.py`).
- Don't stop a producer early with `samtools view | head` under `pipefail`.
- Split BED, GFF and tables on tabs only (`awk -F"\t"`): names hold spaces and quotes.
- A bedGraph becomes a bigwig only through `workflow/scripts/bedgraph_to_bigwig.sh`.
- Downloads with no fallback use `CURL_RETRY`, with `-o` to a file (except the TE, GO and JASPAR ones: `genome-prep.md`).

**R and pandas.**
- R scripts read names (levels, samples, genes, regions, chromosomes) as text: `colClasses` on their columns, `na.strings = character(0)` where NA can be one, `quote = ""` for gene and region IDs. `read.delim` alone makes `01` 1, `1.10` 1.1, `T` TRUE and `NA` a missing value (`tests/unit/test_names_read_by_r.py`). As text, numbers sort 0, 10, 5: the statistics plots order names with `name_factor` (`name_order.R`), by number when every one is a number, else alphabetically.
- Never read the sample sheet with `read_csv` or the `csv` module with quoting on; use `read_sample_sheet`.

**TE files.** Go through `te_bed_for` / `te_target_for` / `te_suffix_from_target`, never a literal `__TE_file.bed` or `all_TEs`.

## Testing

```bash
# Unit tests (tests/README.md lists every test file, grouped)
pytest tests/unit/ -v

# Integration tests — S. pombe dry-run (no cluster needed)
pytest tests/integration/test_pombe_dryrun.py -v

# Full pombe validation (dry-run + postrun checks)
scripts/validate_pombe.sh --all
```

- `tests/README.md` - Every unit and integration test file, one line each, and the tools each one looks for
- `tests/unit/test_sample_sheet.py` - Tests for `sample_sheet.py` functions
- `tests/unit/test_rule_commands.py` - Tests samtools pipelines on synthetic SAM data (requires samtools)
- `tests/unit/test_known_options.py` - Unknown options, columns and rules stop the run; the list of known options kept in step with the code
- `tests/unit/test_validate_dmc_input.py` - Tests dmC input validation (modBAM MM/ML tags, bedMethyl format)
- `tests/integration/test_pombe_dryrun.py` - Snakemake dry-run validation with S. pombe test data
- `tests/integration/test_pombe_postrun.py` - Post-run output checks (requires completed pipeline run)
- `tests/integration/data/test_samples_pombe.tsv` - S. pombe test sample sheet (17 samples: ChIP, RNAseq, sRNA)
- `tests/integration/data/test_samples_hg38_chr21.tsv` - Human chr21 test sample sheet (33 samples: ChIP, RNAseq, RAMPAGE, sRNA, WGBS, dmC)
- `tests/integration/data/test_samples_colcen.tsv` - A. thaliana ColCEN test sample sheet (40 samples: ChIP, CUT_RUN, ATAC, RNAseq, sRNA, WGBS, EMseq, PBAT, dmC)
- `tests/integration/data/test_options_colcen.yaml` - ColCEN test options (GitHub URLs for genome, SRA/URL inputs)

## Design Decisions

`dev/docs/design-decisions.md` records why things are built the way they are, one `###` entry per decision (**Decision**, **Rationale**, **Alternatives considered**). Entries are grouped by topic (sample sheet, sample cache, small RNA, plots, …), listed in the file's contents: add a new entry at the end of the section it belongs to, never at the end of the file, so PRs on different topics don't conflict there. Add a section only when none fits, and add it to the contents too.

Commit messages, `dev/docs/TODO.md` and `CHANGELOG.md`: see Conventions in `dev/docs/README.md`.

## User Documentation

The user documentation, https://epicc-documentation.readthedocs.io, is built by Sphinx from `docs/source/`. It is written for beginners in bioinformatics first. (`dev/docs/` holds the developer notes.)

Every PR keeps the docs in step, in the same PR, as it does the README. Anything a user could notice or use goes in: columns, options and defaults, `epicc` flags, output files, plots, setup, error messages, behaviour changes. `grep -rn <name> docs/source/` for every other place the change makes wrong. `.claude/rules/user-docs.md` says how to write and build the pages; say in the PR's Testing section whether they were built.
