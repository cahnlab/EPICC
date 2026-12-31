# EPICC Test Suite

## Quick Start

```bash
conda activate epicc

# Unit tests
pytest tests/unit/ -v

# Integration dry-run (S. pombe)
pytest tests/integration/test_pombe_dryrun.py -v

# Full pombe validation (dry-run + pipeline execution + output checks)
scripts/validate_pombe.sh --all
```

The `epicc` env has Snakemake, pytest and samtools (see `dev/docs/README.md`,
"Environment setup"). Many unit tests also run R scripts, deeptools, bedtools
or the UCSC tools, and skip, naming what they need, when those are not on
PATH; `dev/docs/README.md` ("Side env for the R and deeptools tests") gives
the env that provides them. A skipped test is reported as skipped (`-ra` is on
in `pytest.ini`), never as passing.

## Directory Structure

```
tests/
├── README.md               # This file
├── conftest.py             # Shared pytest fixtures
├── unit/                   # Unit tests, one file per module or feature
│   └── js/                 #   Builder test suites, run in node by test_builder_*.py
│                           #   and test_plot_order_builder.py
└── integration/            # Snakemake dry-run, sample-cache and post-run tests
    ├── conftest.py         #   Shared fixtures (the dry-run harness, _run_planning)
    └── data/
        ├── test_samples_<assay>.tsv, test_options_<assay>.yaml
        │                   #   Mock sheets for the per-assay dry-runs
        │                   #   (ATAC, ChIP, CUT, RNA, sRNA, mC)
        ├── mock_inputs/    #   Mock genome (FASTA, GFF3, GTF, structural RNAs) and dmC
        │                   #   inputs (modBAMs, bedMethyl), committed; the FASTQs the
        │                   #   sheets name are staged by integration/conftest.py
        │                   #   (gitignored), each holding its own path
        ├── test_samples_pombe.tsv, test_options_pombe.yaml
        ├── Spombe/         #   S. pombe reference genome
        ├── pombe_design.md
        ├── test_samples_hg38_chr21.tsv, test_options_hg38_chr21.yaml
        ├── hg38_chr21/     #   Human chr21 reference and data prep scripts
        ├── hg38_chr21_design.md
        ├── test_samples_colcen.tsv, test_options_colcen.yaml
        └── colcen_design.md
```

## Unit Tests

One line per file, grouped by area. Each file's docstring says more.

### Sample sheet and options

| File | What it tests |
|------|---------------|
| `test_sample_sheet.py` | `sample_sheet.py`: parsing, analysis names, factors and levels, URL and accession detection |
| `test_samplefile_validation.py` | `samplefile_validation.py`: existence checks of local Read_files and genome files |
| `test_comments_column.py` | The free-text Comments column stays optional and inert |
| `test_genome_split.py` | Multi-genome rows and `mapped_name`: one download and trim, one alignment per genome |
| `test_chip_targets.py` | ChIP peak targets: orphan controls and IPs without a Control are not peak-called |
| `test_s3_read_files.py` | Public `s3://` Read_files translated to HTTPS at `get_seq_id_and_path` |
| `test_config_param_quotes.py` | Quoted tool-parameter strings refused at startup |
| `test_known_options.py` | An unknown option, sheet column or profile rule stops the run, named with where it was given; options left empty and blocks without their lines; sheets saved by a spreadsheet program; the list of options kept in step with the options file and the code; option values checked at startup |
| `test_names_and_files.py` | Names that end up in file names (genomes, analysis, labels, folders), genome entries, what `Read_files` may hold for each assay, and rows that repeat reads, mix layouts or name a control on another genome, in the pipeline and in the builder alike |
| `test_example_target_files.py` | The example target files of `data/` are valid for their options and right for ColCEN |

### `epicc` CLI

| File | What it tests |
|------|---------------|
| `test_epicc_analysis_name.py` | `--analysis-name` on `run` / `validate`, carried to the unlock call |
| `test_epicc_auto_unlock.py` | `run --auto-unlock`, and `validate` accepting the flag without unlocking |
| `test_epicc_interrupt.py` | Ctrl-C: `epicc` waits until Snakemake has stopped its jobs and unlocked the folder |
| `test_epicc_config_merge.py` | Passthrough `--config` merged into epicc's single `--config` block |
| `test_epicc_cwd_paths.py` | Relative path arguments resolved against the caller's directory |
| `test_epicc_missing_files.py` | A sample sheet or options file that is missing or a folder stops each subcommand with one line |
| `test_epicc_jaspar_options.py` | `--jaspar-db` and `--[no-]jaspar-pin-release` through the merged options file |
| `test_epicc_local_memory.py` | The memory limit (`--resources mem_mb`) given to a run without a cluster profile |
| `test_epicc_output.py` | `epicc output` helpers |
| `test_epicc_placeholders.py` | The profile placeholder check skips commented-out examples |
| `test_epicc_plot_cli.py` | Plot-range flags, `--[no-]heatmap-profile`, several `--input-file` BEDs as region groups |
| `test_epicc_plot_options.py` | `--heatmap-colors` and `--heatmaps-scales` |
| `test_epicc_tmp_reclaim.py` | `epicc clean --tmp` and its two safety gates |
| `test_epicc_version_guard.py` | The Snakemake version guard |
| `test_packaging.py` | `epicc --version`, and the conda recipe: its version and dependencies, the files it installs, and that a run neither writes in them nor depends on where they are |
| `test_epicc_validate_run_options.py` | `validate` taking `--target`, `--until`, `--forcerun`, `--no-rerun-incomplete` into its dry-run and `--build-envs`; targets after `--` not read as rules to force; what the options file leaves out is the shipped value in `validate` and `register` |
| `test_profile_rule_resources.py` | A user profile's per-rule `set-resources` / `set-threads` merged into the workflow profile; an entry for an unknown rule |
| `test_uge_profile.py` | The UGE/SGE profile's `qsub` command: a job is sent with its memory per slot, has its log folder, and runs |
| `test_log_profiler.py` | The log profiler (`epicc perf`): every rule that does work has a phase, every phase a colour |
| `test_browser_tracks_and_genome.py` | Browser extra tracks, `--te-file` and `--ref-genome` |

### Builder (`tools/epicc-builder.html`)

The behavioural suites run in node (`tests/unit/js/*.js`) and skip where node is absent.

| File | What it tests |
|------|---------------|
| `test_builder_all_options.py` | Every option of `config/epicc-options.yaml` has a builder field with its default, or is listed as having none; import then export loses nothing, and a value the pipeline refuses is named |
| `test_builder_commented_rows.py` | `#` sample lines imported as commented rows and exported unchanged |
| `test_builder_conversion_controls.py` | The conversion-control chromosome field, checked against `config_validation` |
| `test_builder_genome_picker.py` | The multi-select Genome editor |
| `test_builder_levels.py` | `=` refused in Levels, as `samplefile_validation.py` does |
| `test_builder_options.py` | Options-form helpers and assay-keyed fastp settings |
| `test_builder_peaktype_and_order.py` | Peak_type optional on control-only rows; row order kept through import and export |
| `test_builder_sample_id.py` | Sample_ID derived from the other columns, with builder parity on every shipped sheet |
| `test_builder_undo.py` | Ctrl+Z and Ctrl+Y: one step of the sample table, only while it is shown |
| `test_plot_order_builder.py` | The Plot order block and its preview, against the pipeline's order |

### Sample registration, sample cache and rule shells

| File | What it tests |
|------|---------------|
| `test_sample_registry.py` | Sample UIDs from input data, the manifest, probes and their failures (no network) |
| `test_uid_rename.py` | Renaming the UID tree on a new `uid_prefix_length`: the plan, whole-word substitution, links, Snakemake's job records (other working directories too), locks (only those naming the output directory), paths reached through links, write access checked first, folders left with a note, `no_exec` flags and abbreviations, `repoint`, `repoint_moved` |
| `test_sample_cache.py` | The UID tree's digests, the `epicc cache status` report, and `release_cached` (BAMs and CX reports released once no link points at them) |
| `test_dmc_cache_rules.py` | dmC cache rules: no checkout path as param or input; `prepare_modbam` on synthetic BAMs |
| `test_srna_cache_rules.py` | sRNA cache rules (`map_srna` with a stub ShortStack, NEXTflex deduplication, depletion of a genome without structural RNA) and the size stats |
| `test_track_cache_rules.py` | Per-replicate track rules give the same tracks as the rules for merged replicates |
| `test_atac_shift.py` | `atac_shift.sh`: reads moved onto the Tn5 cut sites, single-end and pairs |
| `test_sample_name_globs.py` | No `rm`/`cp` in a rule globs on an open sample name |
| `test_name_report.py` | `name_report.py`: copies of cache reports with the sample's names in; the report rules copy, not link |
| `test_sort_temp_isolation.py` | `samtools sort` temp files go in the per-job `$TMPDIR` |
| `test_read_source.py` | ENA or SRA first: the timing against a local server, the choice, and the fallback each way |
| `test_download_retries.py` | Download retries: `ena_download.sh` against a local server, and `CURL_RETRY` |
| `test_rule_commands.py` | samtools pipelines of `align_chip` and `align_rna` on synthetic SAM data |
| `test_aligned_input.py` | BAM inputs: `aligned_input.py`, the fetch and import rules' shells, their checks and stats |
| `test_sort_memory.py` | `align_chip`'s sort threads and memory stay within what the aligner leaves |

### Reference genomes, annotations and motifs

| File | What it tests |
|------|---------------|
| `test_jaspar.py` | `jaspar.py`: each genome's JASPAR database (auto, group, URL, path) and the release pin |
| `test_rfam_classes.py` | Rfam class selection for structural-RNA depletion |
| `test_rfam_release.py` | `rfam_release.py`: the pinned or recorded Rfam release, and the rules that use it |
| `test_cmscan_split.py` | `build_structural_rna_db`'s cmscan runs (stub cmscan): order, threads within memory and the job's cores, `cmscan_slots.awk`, merged hits |
| `test_region_beds.py` | `region_beds.py`: the gene and TE BED files made from an annotation; the annotation of regions, those on a sequence without genes included |
| `test_te_files.py` | `te_files.py`: an alternative TE annotation never shares files with `te_file` |
| `test_motif_settings.py` | `motif_params` and the `motifs` / `motifs_allreps` switches |
| `test_motif_target_file.py` | `define_chipseq_target_file`: a motif input known only by the names the pipeline gives |
| `test_bash_version.py` | The rules and scripts use nothing that bash 3.2, which macOS ships, lacks or does otherwise |
| `test_printf_formats.py` | No rule puts text a user gives (a path, a URL) in the format of `printf` |
| `test_region_files.py` | Region files with comments, blank lines, a header, names with spaces or gzipped: the lines a browser is asked for, and the browser and motif shells that read them |

### ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq

| File | What it tests |
|------|---------------|
| `test_min_mapq.py` | `min_mapq` of the mapping strategies |
| `test_idr_peaks.py` | The two IDR rules: regions reproducible in every pair of replicates, after a stopped try too, and `select_idr_peaks`, the last replicate's peaks in them; the selected peaks, found in both pseudo-replicates |
| `test_convert_peaks.py` | SEACR / epic2 output converted to broadPeak / narrowPeak |
| `test_peaks_of_an_earlier_caller.py` | No file of MACS2 stays beside the peaks when another caller makes them |
| `test_diffpeaks.py` | MAnorm on paired-end and mixed pairs, and the differential-peak summary |
| `test_pseudorep_control.py` | `pseudorep_control`, its flag, and `match_control_depth.sh` |
| `test_mapping_stats.py` | Mapping statistics of a ChIP or ATAC replicate, from bowtie2's or chromap's report, trimmed by EPICC or not |

### RNA-seq

| File | What it tests |
|------|---------------|
| `test_deg_counts_naming.py` | Per-replicate count tables addressed by `mapped_name` |
| `test_deg_inputs.py` | `count_rna`'s `counts.tab` (stub featureCounts) and `deg_inputs.py`, the files of an earlier comparison it removes included |
| `test_deg_options.py` | `deg_options` / `srna_deg_options`, their flags, and the edgeR helpers in `deg_common.R` |
| `test_names_read_by_r.py` | Names that look like numbers, logicals or missing values stay text in the R scripts, and numbers go by number in the statistics plots; one colour per sample; the sRNA DEG log |
| `test_gene_expression_rpkm.py` | `R_gene_expression_rpkm.R` and the DEG scripts' counts-column selection |
| `test_normalize_gtf.py` | `normalize_gtf.py`: exons without a `gene_id`, Ensembl's `gene:` names, and the check before the STAR index |
| `test_rna_dedup_mode.py` | `rna_deduplicate` modes and the flag |
| `test_go_gene_names.py` | `R_GO_analysis.R`: gene names of the annotation, gene lists with or without a header, every GO term of a gene, analyses with no enriched term or one, no file left from an earlier run, a user's list with no gene of the background (or an empty background, or every gene of it) stopping with a message naming both files |

### Small RNA

| File | What it tests |
|------|---------------|
| `test_shortstack_min_depth.py` | ShortStack's cluster cutoff kept at 1 or more (`shortstack_mincov.py`) |
| `test_shortstack_settings.py` | `shortstack_params` and the Dicer range it sets |
| `test_srna_shortstack_key.py` | The joint ShortStack run keyed on genome, target and library set |
| `test_srna_size_settings.py` | sRNA read, track and heatmap size bounds, and NEXTflex gating |

### DNA methylation

| File | What it tests |
|------|---------------|
| `test_validate_dmc_input.py` | `validate_dmc_input.py`: modBAM MM/ML tags and bedMethyl format |
| `test_bedmethyl_to_cx_report.py` | A dmC sample with no call in a listed context stops at conversion |
| `test_mc_stats.py` | `mc_stats.awk` and the conversion-control chromosomes |
| `test_merge_cx_reports.py` | `merge_cx_reports.sh`: side-by-side sum and its sort + bedtools fallback |
| `test_dmr_scripts.py` | The DMR scripts on made-up methylation: replicates with other cytosines, joined or pooled, chromosomes in other orders, a sweep with DMRs in one direction |
| `test_cache_mc_context.py` | `R_cache_mc_replicate_for_context.R` writes `readBismark`'s object byte for byte |
| `test_bedgraph_to_bigwig.py` | `bedgraph_to_bigwig.sh`: block ordering, sort fallback, zero padding |

### Matrices and target regions

| File | What it tests |
|------|---------------|
| `test_target_regions.py` | `target_regions.py`: comment lines, headers, strand classes, passes, region groups |
| `test_is_stranded.py` | A few `.` rows don't make a whole annotation unstranded |
| `test_strand_partition.py` | The plus / minus / nostrand passes partition a target file exactly |
| `test_stranded_matrix_merge.py` | The matrix rules give the region groups the plots expect |
| `test_matrix_io.py` | `matrix_io.R` against deeptools' summaries and row order |
| `test_matrix_join_all.py` | `matrix_join_all.py`: the `all` matrix joined from `most` and mC |
| `test_plot_toggles.py` | `plot_heatmaps` / `plot_profiles`: which heatmaps and profiles a run draws |

### Plots

| File | What it tests |
|------|---------------|
| `test_heatmap.py` | `R_heatmap.R` / `plot_heatmap.R`: resampling, row order, z limits, region groups |
| `test_heatmap_memory.py` | `heatmap_memory.py`: the heatmap rule's matrix-sized `mem_mb` |
| `test_genome_memory.py` | `genome_memory.py`: `mem_mb` by genome size for the index, alignment and DMR steps, and the Bismark instances it has room for |
| `test_profile.py` | `R_profile.R` / `plot_profile.R`: panel ranges and lines of the profiles |
| `test_plot_scales.py` | `plot_scales.R`: heatmap and profile limits per column |
| `test_config_validation_plot_ranges.py` | `plot_ranges_spec` and `range_for` |
| `test_plot_theme.py` | `plot_theme.R` and `plot_theme_spec` |
| `test_plot_labels.py` | Plot labels show a component only where it varies, and stay unique |
| `test_cosmetic_plot_labels.py` | Labels and colours reach plotting rules only |
| `test_plot_order.py` | `plot_order`: sort keys, the display table, and R's `order_samples` |
| `test_plot_colours.py` | `plot_colours.py`: replicate shades under `plot_allreps` |
| `test_browser_colors.py` | `browser_colors`: parsing, track colours, palettes, the flag and the builder's R colour table |
| `test_browser_extra_tracks_render.py` | Extra browser tracks drawn on the plot's chromosome |
| `test_upset_axes.py` | UpSet distance axis and one annotation row per region |
| `test_upset_clusters_by_size.py` | sRNA UpSet pages by size class |
| `test_upset_label_types.py` | UpSet columns assigned to their type by the label map |
| `test_upset_memory.py` | UpSet memory bounded by the intersections drawn |

### The integration tests themselves

| File | What it tests |
|------|---------------|
| `test_integration_skips.py` | Without Snakemake every integration test that needs it skips |

### Notes for Claude Code

| File | What it tests |
|------|---------------|
| `test_topic_files.py` | Every file of `workflow/`, `tools/` and `profiles/`, and `epicc`, is in the `paths:` of a topic file of `.claude/rules/`, and every path there matches a file |

### Tools the unit tests look for

| Tool | Tests that skip without it |
|------|----------------------------|
| `samtools` | `test_rule_commands.py`, `test_dmc_cache_rules.py`, `test_srna_cache_rules.py`, `test_track_cache_rules.py`, `test_shortstack_min_depth.py`, `test_sort_temp_isolation.py`, `test_cmscan_split.py`, `test_aligned_input.py`, `test_atac_shift.py`, `test_pseudorep_control.py` |
| `node` | `test_builder_*.py`, `test_plot_order_builder.py`, and parts of `test_names_and_files.py` and `test_aligned_input.py` |
| `Rscript` with R packages | the heatmap, profile, matrix, scale, theme, label, order, UpSet, browser and DEG/RPKM tests, and `test_names_read_by_r.py` |
| deeptools (`computeMatrix`, `computeMatrixOperations`, `plotHeatmap`, `plotProfile`, `bamCoverage`, `multiBigwigSummary`) | the tests that run deeptools or compare with it: `test_stranded_matrix_merge.py` (whole file), and parts of `test_matrix_io.py`, `test_matrix_join_all.py`, `test_heatmap.py`, `test_region_files.py`, `test_rule_commands.py`, `test_track_cache_rules.py`; `alignmentSieve` also `test_atac_shift.py` |
| `bedtools`, `pigz` | `test_merge_cx_reports.py`; `bedtools` also `test_atac_shift.py`, `test_browser_tracks_and_genome.py`, `test_idr_peaks.py`, `test_region_beds.py`, `test_region_files.py` and `test_cmscan_split.py::test_every_chunks_hits_are_merged`; `pigz` also `test_aligned_input.py`, `test_dmc_cache_rules.py`, `test_region_files.py` and the depletion tests of `test_srna_cache_rules.py` |
| `curl` | the downloads of `test_aligned_input.py` and `test_region_files.py` |
| `bedGraphToBigWig`, `bigWigToBedGraph` | `test_bedgraph_to_bigwig.py`, `test_matrix_join_all.py`, `test_region_files.py`, `test_stranded_matrix_merge.py`, `test_track_cache_rules.py` |
| `STAR`, `ShortTracks`, `bedSort` | `test_track_cache_rules.py` (RNA and sRNA tracks) |
| `seqkit` | `test_srna_cache_rules.py` (NEXTflex deduplication) |
| a conda env with MAnorm under `.snakemake/conda/` | `test_diffpeaks.py::test_manorm_counts_paired_reads_only_with_pe` |
| a conda env with DMRcaller and pigz under `.snakemake/conda/`, here or in the main checkout (`workflow/envs/epibutton_mc.yaml`) | `test_cache_mc_context.py`, `test_dmr_scripts.py` |

## Integration Tests

### Per-assay dry-runs

Each plans a dry-run of the workflow over a mock sheet (`data/test_samples_<assay>.tsv`
with `data/mock_inputs/`) or the pombe sheet, and reads back the planned jobs. They need
`snakemake` on PATH.

| File | What it validates |
|------|-------------------|
| `test_pombe_dryrun.py` | S. pombe DAG: rule selection, wildcards, control linking, replicates, checkpoints |
| `test_ChIP_dryrun.py` | ChIP broad PE and narrow SE: controls, merging, IDR, differential peaks, caller arguments |
| `test_CUT_dryrun.py` | CUT&RUN / CUT&Tag broad and narrow: default callers (epic2, SEACR) and the MACS2 override |
| `test_ATAC_dryrun.py` | ATAC PE: Tn5 shift, peak calling, merging, differential peaks |
| `test_RNA_dryrun.py` | RNA-seq and RAMPAGE: alignment, stranded tracks, DEGs, TSS calling; no comparison, RNA or sRNA, without a replicate, and none left of an earlier run |
| `test_sRNA_dryrun.py` | sRNA SE: structural RNA depletion, ShortStack, size classes |
| `test_mC_dryrun.py` | WGBS, WGBS_nd, PBAT, EMseq, dmC modBAM and bedMethyl |
| `test_jaspar_dryrun.py` | One JASPAR database per genome, group downloads shared |
| `test_per_sample_rules.py` | Per-sample rules on sheets mapped to two genomes |

### Sample registration and sample cache

Each plans a test sheet with local inputs or with registration off, so no test needs the network.

| File | What it validates |
|------|-------------------|
| `test_sample_registration.py` | Registration in the Snakefile's main process: `on`, `offline`, `off` |
| `test_uid_prefix_rename.py` | A new `uid_prefix_length` renames the UID tree with nothing rerun (a small workflow run for real); a pombe dry-run or listing only reports it, a real pombe run does it; a moved dmC input's kept link is repointed; the network hint only on probe errors |
| `test_sample_tree.py` | ChIP and RNA work in the UID tree; a renamed sample plans only link jobs |
| `test_mc_sample_cache.py` | Bisulfite alignment and extraction as two cache jobs; `keep_cx_reports: false` |
| `test_dmc_sample_cache.py` | dmC input fetched once per UID, then modBAM / bedMethyl, pileup and CX report per digest |
| `test_srna_sample_cache.py` | sRNA deduplication, depletion and ShortStack in the cache |
| `test_track_cache.py` | Per-replicate bigwigs in the cache, linked into `results/<env>/tracks/` |
| `test_aligned_bams.py` | BAM inputs, used as they are or re-aligned (`force_bam_realign`), and the refusals |

### Options

| File | What it validates |
|------|-------------------|
| `test_unknown_options.py` | Raw `snakemake` runs stop on unknown options and values, wherever they were given; a switch set to `false` on the command line is off; an option left empty has its shipped value, a genome's setting left empty or `<auto>` is worked out by the jobs; a sheet without samples stops the run |
| `test_odd_inputs.py` | `epicc` on sheets with stray spaces or errors, browser regions after comments, and GO on a genome without its settings: planned right, or stopped with the message alone |

### Shell

| File | What it validates |
|------|-------------------|
| `test_shell_prefix_strict_mode.py` | The TMPDIR `shell.prefix` keeps `set -euo pipefail` |

### Post-run

These need a completed run and skip without one.

| File | What it validates |
|------|-------------------|
| `test_pombe_postrun.py` | Outputs of a pombe run: BAMs, bigwigs, peaks, DEG tables, reports (`-m slow`); the results folder is the pombe options' `output_dir`, or `EPICC_POMBE_RESULTS` for a run under another `--output-dir` |
| `test_colcen_postrun.py` | The per-genome GO package of a ColCEN run |

## Test Data Sets

### S. pombe (primary)

17 samples: ChIP (7 broad, 3 narrow), RNAseq (4) and sRNA (3). The reference
genome is small enough to store in the repo. See `tests/integration/data/pombe_design.md`.

```bash
# Dry-run only
pytest tests/integration/test_pombe_dryrun.py -v

# Full validation cycle
scripts/validate_pombe.sh --all    # dry-run → full run → output checks
```

### Human chr21 (multi-omics)

33 samples of six assays: ChIP (8 broad, 6 narrow), RNAseq, RAMPAGE, sRNA, WGBS
and dmC. EN-TEx stomach vs colon comparison with donors as biological
replicates, plus ONT Open Data HG002 for dmC. All data subsetted to
chromosome 21.

See `tests/integration/data/hg38_chr21_design.md` for the complete design rationale, ENCODE accessions, and known considerations.

**Data preparation** (one-time, requires SLURM and data prep tools — see `dev/docs/README.md`, "Environment setup"):

```bash
# 1. Download the full hg38 reference (~3 GB), extract chr21, and download
#    the known human miRNAs
bash tests/integration/data/hg38_chr21/prepare_reference.sh

# 2. Subset SRA data to chr21 (submits ~36 SLURM jobs)
bash scripts/subset_test_data.sh \
    tests/integration/data/hg38_chr21/prep_manifest.tsv chr21 \
    --outdir tests/integration/data/hg38_chr21/reads

# 3. Dry-run validation (needs the reference and reads of steps 1-2:
#    the sheet's Read_files are local files under hg38_chr21/reads/)
epicc validate --options tests/integration/data/test_options_hg38_chr21.yaml
```

### A. thaliana ColCEN (multi-assay)

40 samples of nine assays: ChIP (12 broad: CenH3, H3K9me2 and their Inputs;
4 narrow: SUVH1 and its Input), CUT_RUN (3), ATAC (4), RNAseq (6), sRNA (3),
WGBS (3), EMseq (2), PBAT (2) and dmC (1). Uses the full Col-CEN v1.2 T2T
genome downloaded from GitHub at runtime; reads from SRA and DDBJ, dmC
modBAMs from labshare.cshl.edu.

See `tests/integration/data/colcen_design.md` for the design rationale and accession numbers.

```bash
# Dry-run validation: downloads no reads, but sample registration queries ENA
# for each SRA run (add --registration off to skip it offline)
epicc validate --options tests/integration/data/test_options_colcen.yaml
```

This config sets `GO: true`, so a full run builds and installs the per-genome
GO package `genomes_test_colcen/ColCEN/GO/org.Athaliana.eg.db` (the only
integration coverage of `create_GO_database`). After a completed run, validate the
GO database with the post-run tests:

```bash
pytest tests/integration/test_colcen_postrun.py -v -m slow
```

## Running Tests

```bash
conda activate epicc

# All unit tests
pytest tests/unit/ -v

# All integration tests
pytest tests/integration/ -v

# Stop on first failure
pytest tests/unit/ -x

# Run last failed tests only
pytest tests/unit/ --lf

# Single test class or function
pytest tests/unit/test_sample_sheet.py::TestLevelsToLabel -v

# Coverage report (needs pytest-cov)
pytest tests/unit/ --cov=workflow/scripts --cov-report=term-missing
```

## Profiling Pipeline Runs

After a completed pipeline run:

```bash
python dev/profile_snakemake_log.py                         # aggregate latest run
python dev/profile_snakemake_log.py --html r.html           # HTML with Gantt chart
python dev/profile_snakemake_log.py --single                # newest log only
```

The default mode aggregates all `.snakemake/log/*.snakemake.log` files belonging
to the same resumed run (identified by output_dir + analysis_name wildcards
extracted from log content), so a pipeline that took multiple `snakemake`
invocations to complete is reported as one profile.
