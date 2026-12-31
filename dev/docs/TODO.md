# Big Refactor TODO

A finished item is removed from this file, and gets a short line in `CHANGELOG.md`, in the pull request that finishes it.

## Pending

### Performance/Resource Usage

* [ ] Do a full code review of the complete workflow with parallel subagents, and identify any potential inefficiencies for all sample type analysis rules and the combined analysis. (Either)
  - Stays open until every other Pending item is done, except the Bioconda distribution; then do a final full review.

### Distribution (Evan)

* [~] **High priority** Prepare for bioconda distribution - sticking point: snakemake execution profiles, investigate snakemake default search paths for these profiles, update README with information on how users can adapt to their cluster. **Done**: Added `epicc init-profile TYPE [NAME]` subcommand (copies bundled profile template to `~/.config/snakemake/<name>/config.yaml`, the XDG path Snakemake searches when `--profile <name>` is used). `find_repo_root()` now detects conda-installed layout (`$PREFIX/share/epicc/`); all command handlers skip `os.chdir(repo)` in installed mode and inject `--snakefile` so Snakemake finds the workflow without needing CWD = repo root. `check_profile_placeholders()` resolves XDG-named profiles. README cluster-setup section updated with both setup paths (init-profile and in-place edit). Packaging infrastructure: `pyproject.toml` (metadata + note on pip-install gap), `conda-recipe/meta.yaml` (Bioconda-ready recipe skeleton). Remaining gap: pip wheel install requires renaming `epicc` → `epicc.py` for `console_scripts`; deferred until Bioconda submission is confirmed working.
  - The recipe builds, passes its tests and `bioconda-utils lint`, and installs from a local channel. Left, in this order:
    1. The final full code review (above), on the release branch: from 1.0 on, option names, sheet columns and results have to stay compatible.
    2. A short SLURM run from a package built of the final code. The S. pombe test ran to the end from the package, its folder read-only too, with local jobs, and a 12-sample ColCEN run on SLURM, but from a build older than the last fixes.
    3. Prepare the commit to tag, since the release has the files as they are there: give the changelog's "Unreleased (1.0)" its date, remove the "not out yet" notes of `README.md` and `docs/source/installation.rst`, and revise "Development Stage" in `CLAUDE.md`.
    4. Tag that commit `v1.0.0` (the version is in `epicc`, `pyproject.toml` and the recipe; a test keeps them equal).
    5. Submit a copy of the recipe to `bioconda/bioconda-recipes`, with the `sha256` of the tag's tarball in place of the zeros.

## Deferred

### Distribution

* [ ] **Defer until after 1.0** (large, and it changes how EPICC installs) Lift the Snakemake-internal conda env dependencies (`workflow/envs/*.yaml`: `epibutton`, `epibutton_chip`, `epibutton_idr`, `epibutton_mc`, `epibutton_plots`, `epibutton_rnaseq`) into top-level `run:` dependencies of the conda package, so the bioinformatics tools install with `epicc` instead of being built per rule on first use. Open questions: the envs deliberately conflict (macs2/deeptools in chip, `numpy<=1.19` for idr, the `setuptools<71` pin for epic2), so they likely can't collapse into one solve and may need to stay separate; the ~32 GiB footprint; whether bioconda accepts the resulting dependency set; and what replaces `epicc validate --build-envs` and the `--sdm conda` rule envs.

### Testing

#### H. sapiens test case

* [ ] **Defer** Fill the two data gaps of the hg38 chr21 test (Evan). The test runs, and the ColCEN test already covers both routes, so human data would mainly check that the results make biological sense:
  * **sRNA**: no true miRNA-seq library. The EN-TEx ones are rRNA-depleted total RNA, mostly 32-33 nt tRNA fragments, so de novo miRNA discovery is off (`shortstack_dn_mirna: false`). It needs public miRNA-seq, ideally from stomach and colon: look in ENCODE first, since TCGA's raw reads are controlled-access. chr21 holds few miRNA loci, so expect few hits even then.
  * **dmC**: the only sample (HG002) is a bedMethyl, so the modkit route is not run on human data. It needs the chr21 reads of an HG002 modBAM: look in ONT Open Data first, where the bedMethyl came from.

### Documentation

* [ ] **Defer** Update README continuously after each additional modifications.

### Analysis

#### Differential analysis design and reference

* [ ] **Defer** Adding the option for the user to define a design for sample comparisons instead of all pairwise comparisons possible. This would include allowing more complex designs (2 factors, covariates, G + E + GxE, batch effect, ...). This requires proper design: choice of experimental design definition UI, making sure it’s robust to changes after an initial run, etc..

* [ ] **Defer** Potentially included in the more complex point above, give the user the possibility to choose a reference sample (a single combination of levels, or one per level). By default, it could be "WT" or "control" (or "0"?) so that samples are shown vs WT instead of the possible control vs samp that can occur in alphabetical order.

#### UMI handling (quantitative sequencing)

* [ ] **Defer** (important functionality gap; can close big-refactor without it) The pipeline does not extract or use UMIs (unique molecular identifiers). This matters for any quantitative protocol that carries them — UMI-based RNA-seq/RAMPAGE, and dedup-dependent assays — where PCR/optical duplicates should be collapsed *by UMI*, not by coordinate. Until this lands, mRNA-seq read deduplication is OFF by default (`rna_deduplicate: none`; values `none`/`pe`/`all`), because coordinate-based dedup without UMIs biases quantification (drops genuine high-expression reads). Scope: an optional sample-sheet UMI spec (location/length, or a separate index read), UMI extraction at the trimming step (e.g. `umi_tools extract` / fastp `--umi`), and UMI-aware dedup post-alignment (e.g. `umi_tools dedup` or `picard UmiAwareMarkDuplicatesWithMateCigar`). RAMPAGE currently follows ENCODE coordinate+Mate2basesN dedup (no true UMI), which would also be revisited.

#### (Differential) splicing analysis for RNAseq

* [ ] **deferred for future PR** heavy pipeline. Here is what was used in my MBD paper:
To look for novel splicing changes that occurred within the mC reader mutants, the reads were mapped with STAR (Dobin et al. 2013) were processed by StringTie and merged together (Pertea et al. 2015) into a master novel transcriptome comprising splicing events from TAIR10 and ones uniquely identified withinthis study. Then reads underwent lightweight alignment using Salmon version 1.4.0 (Patro et al. 2017) against the novel transcriptome from StringTie. Novel and known transcripts belonging to the same genewere analysed for splicing events by SUPPA2 (Trincado et al. 2018). Differential alternative splicing (DAS)was calculated for each event based on abundance of transcripts with and without inclusion of those eventsby SUPPA2 (Trincado et al. 2018).

#### Generic pre-computed bedMethyl input support

* [ ] **Defer** Support bedMethyl as a pre-computed methylation input for any mC assay (WGBS, EMseq), not just dmC. The scripts (`validate_dmc_input.py`, `bedmethyl_to_cx_report.py`) don't depend on the assay; only the rule routing does.
  * **Current state**: a sample with `Assay: WGBS` and `Read_files: /path/to/precomputed.bed.gz` fails, since only the assays of `DIRECT_ASSAYS` (Snakefile: dmC) take the bedMethyl route; the others go to trimming and Bismark.
  * **Approach**: route by input kind (`dmc_input_kind`) rather than by assay, reusing `fetch_dmc_input` → `import_bedmethyl` → `convert_dmc_cx`.
  * **Alternative**: Add an optional `Input_format` column (FASTQ/BAM/bedMethyl) to separate assay type from input format. More flexible but larger change.

#### SRA Original Format downloads (Requester Pays S3)

* [ ] **Defer** (from issue #60, closed) Fetch SRA's "Original Format" files, the files as submitted, which for an ONT/PacBio run is the only form that keeps the MM/ML base-modification tags the dmC route needs: the bare accession goes through fasterq-dump, whose FASTQ drops them. These files sit in the `sra-pub-src-*` buckets, which are Requester Pays and refuse anonymous requests (403 AccessDenied), unlike the public `sra-pub-run-odp` that fasterq-dump reads. Needs: AWS credentials (the standard chain; EPICC has no credential handling), SigV4 signing with `x-amz-request-payer: requester` on every request (the `aws` CLI or boto3 as a dependency, not hand-rolled signing), and an explicit opt-in option with documentation, since the user's AWS account pays the egress (an ONT BAM is about 10 GB). Open choice: take an accession plus an "original format" flag and resolve the object key through the SDL/eutils API, or require the full `s3://sra-pub-src-N/<acc>/<file>` URI. Already done in #56: SRA's `.<digits>` version suffix (`…Nanopore.bam.1`) is stripped when reading the input's kind.

#### ATAC-seq input sample support

* [ ] **Defer** Support calling ATAC peaks with Input

#### CUT&RUN/CUT&Tag follow-ups

* [ ] **Defer for later PR** Spike-in normalization for CUT&RUN (E. coli) and CUT&Tag (Drosophila). Requires a second alignment to the spike-in genome and a scale-factor injection into bigwig generation; useful for cross-sample normalization but not strictly necessary when using IgG-aware peak callers (SEACR with its control + stringent threshold, epic2 with control input).

* [ ] **Defer for later PR** CUT&RUN fragment-size splitting. The original Skene & Henikoff CUT&RUN protocol distinguishes TF/short-fragment peaks (<120bp) from histone/long-fragment peaks (>150bp) by filtering BEDPE intervals before bedgraph generation. Currently the entire fragment-size distribution is used. A flag like `cut_callpeaks.fragment_filter: short|long|all` could expose this for narrow-mark TF analyses.

* [ ] **Defer** CUT&Tag and CUT&RUN narrow (TF) ColCEN integration test data — currently only CUT_RUN_broad H3K27me3 from GSE123602 is in the test sheet. Identify a comparable public Arabidopsis CUT&Tag dataset (candidates: GSE201962 Ouyang 2022, PRJNA940156 Zhao 2023) and a CUT&RUN narrow/TF dataset.

#### mC contexts and analyses

* [ ] **defer** Add options to analyze subcontexts (e.g. CAG, CAA). This would require expanding the mC contexts options, sorting the cx-report based on the new patterns (potentially checking early that the pattern exists), allowing specific base nomenclature (W, N), checking whether DMRcaller works with custom contexts, and adapting the correct parameters for the corresponding type (e.g. CAA based on CHH parameters, CAG based on CHG).
 
* [ ] **defer** Rework the track_merged_mc to only have named output files matching the required contexts, without placeholders files for not necessary contexts (i.e. CHG and CHH if only ["CG"] present in the context list). This is better snakemake practice, and would allow sub-contexts bigwig files to be generated as well. This should still be done in a single rule however, to limit the number of time cx-report needs to be read, and filter each required contexts with the same awk line.

* [ ] **defer** Related to the configuration fileset above, the parameters for DMR analysis should be more easily customizable, to allow for different . While the custom script allows this, being able to pass the DMR parameters more explicitly could be useful, including as a list of different combinations of values to try (e.g. 50, 100, 150bp windows; min_c cutoff: 3,5,10; diff_cutoff: 0.1, 0.2). To do this, these parameters should either be top-levels in epicc-options (and allow for lists of parameters), or potentially managed through a specific CLI argument --DMR_parameters.

* [ ] **defer** A modkit DMR caller for dmC against dmC comparisons (`modkit dmr`, HMM segmentation on the bedMethyl pileups, which may suit long-read patterns better). There was a `dmc_dmr_method` option (`dmrcaller` / experimental `modkit`) in the shipped options and `configuration.rst`, but no rule read it: dmC DMRs follow `dmr_caller` like every mC sample. #190 removed the key and its docs; adding a modkit route would need its own option, the rule, and a decision on mixed dmC/Bismark pairs, which it can't call.

#### Differential peaks

* [ ] **defer** Replace MAnorm with more recent approaches (DiffBind) which can incorporate replicates and adapt the code to use them appropriately. Provide a toggle to choose beteen using selected peaks, idr peaks or replicated peaks for differential analysis.

#### Both narrow and broad peak-type option

* [ ] **defer** Add the option "both" in the Peak_type column to allow both narrow and broad peak calling for the same sample. Check for efficiency (for example when using --broad in MACS2 it adds a step after finding narrow peaks; is there a way to simply extract intermediate files) but keep all output consistent with individual broad and narrow peak calling (e.g. run motifs if option chosen on the narrow peaks of these samples too). Design decision to settle: whether to include both peak sets in upset plots or not.

### UI/UX

#### custom adapter handling

* [ ] **defer for later PR** Sequencing adapters could vary on a per-sample basis. Maybe there should be an optional sample file column for custom adapters and we remove the global params from epicc-options.yaml.

#### Explicitly handle repeats vs coding gene annotations?

* [ ] **Defer for later consideration** Do we currently have a way to specify whether one or the other or both should be used in the analysis? Answer: Analysis over genes is part of `full_analysis`, and the `te_analysis` toggle adds the TE plots and the sRNA analysis on TEs, with `full_analysis: false` too, so that pair of settings gives a TE-only analysis. Do we want to change this behavior into `full_analysis`=gene+TE (if TE file given), `gene_analysis_only`, `te_analysis_only` (if TE file given) and `no_analysis` options?

### Plotting

N.B. we'll work on plotting improvements in a separate branch after the Big Refactor is complete

* [ ] **Defer** See if we can improve browser plot sample label readability

* [ ] **Defer** Expression plot of the top 100 unique DEGs rather than the first 100. `plot_expression__…__unique_DEGs.pdf` draws the first 100 genes of `unique_DEGs__…txt`, which lists them by sample, so a first sample with more than 100 unique DEGs fills the plot alone. That file holds only `GID`, `Sample` and `DEG`: `R_call_DEGs.R` would carry each gene's best FDR and |logFC| over the pairwise tests that make it unique as extra columns (GO reads the file by column name, so they do no harm), and `R_plot_expression_level.R` would sort on them, drop a gene listed twice (unique UP in one sample and DOWN in another) and take 100. "Top" to settle first: lowest FDR overall, largest |logFC| overall, or lowest FDR shared out over the samples so each one shows (preferred when last discussed, #190). Reruns only the DEG call and the plot; a unit test on synthetic counts and the `output.rst` entry go with it.

* [ ] **Defer** Heatmap colour range for sparse columns. Under `heatmaps_scales: type`, zMin/zMax are the 10th/90th percentiles of a mark's values (deeptools `dataRange`), and a mark whose range comes out 0..0 falls back to 0..0.005 (`.z_fallback` in `plot_scales.R`, same as the old deeptools rule). Columns that are zero over most regions hit that fallback: on the hg38 chr21 test, sRNA 21/22/24 nt (signal in ~5-8% of genes) and RAMPAGE. Any signal then saturates to solid red and the colour bar says nothing. Kept as is to match deeptools; alternatives previewed on the chr21 TSS heatmap: zMax = non-zero 90th percentile (0..490-890, dominated by a few miRNA loci, nearly everything navy: worse) and zMax = non-zero median (0..17-27, graded signal, readable). Other candidates: a log colour scale for count tracks, or a per-data-type theme switch. A change would alter the scales `test_plot_scales.py` expects for any column on the fallback, and needs a `design-decisions.md` entry.

* [ ] **Defer** In Plot Expression script, DOWN/UP color coding is based on "unique DEGS", i.e. genes differentially expressed in one sample vs all others, but does not show pairwise comparisons. Could be good to implement pairwise t-test with p-value/significance showing between all pairs of samples instead (or as a toggle option).

* [ ] **Defer** The peak stats table and plot show the first two replicates only (`make_peak_stats`: `Peaks_in_Rep1`, `Peaks_in_Rep2`). Show every replicate, and the peaks of each pairwise IDR; needs the way the stats are compiled reworked.

* [ ] **Defer** Consider adding correlation matrix of coverage or pairwise plots between selected samples for more QC output

* [ ] **Defer** Add helper script, epicc command or a specific argument in epicc ouput to help generate input files for the different plot-type of epicc output from different output files of epicc run. For example, to make a files for --plot-type browser (bed-like with optional highlights) of the 24nt clusters DEG in one sample. Might be tricky to fully generalize, but should be relatively easy to do from main output (DMRs, peaks, RNAseq DEGs, sRNA clusters).

* [ ]  **Defer** Improve cutomization of plots (colors, number of metaplots per line, tick labels, etc..) through CLI parameters; maybe exclusively for epicc output; mimicking all/most/some deeptools options (colors may be done through exisitng define_key_for_plots), adding options to pass deeptools parameters directly to epicc command (e.g. epicc output --plot-type metaplot --deeptools startLabel=Start endLabel=""). Partly done: heatmaps and profiles are now drawn in R with a theme (`plot_theme`, `plot_theme_overrides`), and `--heatmap-colors`, `--heatmaps-scales`, `--heatmaps` and `--profiles` exist; a pass-through of deeptools options no longer applies.

* [ ] **Defer** Draw the PCA in R. `plot_PCA_correlation` (`combined_analysis.smk`) runs `plotPCA`. Keep it for the maths (`--outFileNameData`), and draw the scatter and the scree plot with ggplot2 and patchwork in `CONDA_ENV_PLOTS`, on `plot_theme.R`, with the labels and colours the rule already has. A failure must still fail the job.

* [ ] **Defer** Give the other R plots the shared theme (`plot_theme`, `plot_theme.R`), which only the heatmaps and profiles read: UpSet plots, mapping, peak and sRNA size stats, expression plots, MDS, DEG heatmaps, browsers (fonts through Gviz `displayPars`). Each script takes the theme JSON as its last argument, a param of plot rules only, so a theme change reruns plots only. The fixed category colours (Brewer `Paired` in the stats plots, the UpSet distance categories) become theme keys.

* [ ] **Defer** Same sample colours in the DEG plots as in every other plot. The MDS and DEG heatmap plots (`R_call_DEGs.R`, `R_call_srna_DEGs.R`) number the samples and take the Brewer palettes in turn, so a genotype has another colour there than in the heatmaps, profiles and browsers (one colour per Levels in the genome, `colour_order`). Colours must stay out of the edgeR step's params, or a colour change reruns the tests: draw these plots in a job of their own. `heatmap.2` could become ComplexHeatmap in the same change.

* [ ] **Defer** Draw the fingerprint plot in R: `plotFingerprint --outRawCounts` in `make_fingerprint_plot` (ChIP env, which has no R), then a rule in `CONDA_ENV_PLOTS` draws it with the theme. The file name changes from `.png` to `.pdf`, so update the targets, the tests and `docs/source/output.rst`.

### Codebase Hygiene

* [ ] **Defer** Improve logging system (naming, concatenating, and cleaning if chosen) - currently lots of redundancy.

* [ ] **Defer** Merging rules to call peaks for ChIP and TSS for RAMPAGE (both macs2), for merging regions (clusters, peaks, TSS)? Check existing conditions.

### Per-sample caching

* [ ] **Defer until after the Bioconda release** (a major release) `epicc merge`: reuse the sample-cache work of other EPICC output directories, so samples from several runs can be analyzed together without downloading, trimming or aligning them again (cahnlab/EPICC#147, which has the design). Every env is in the cache now, replicate tracks included, so the merge covers all of them, not only ChIP and ATAC as the issue says. Points to add to the issue's list:
  - Hard links (`cp -al`) when the source is on the same filesystem: no extra disk, as with a move, and the source run stays intact, as with a copy; cache links stay relative. Copy otherwise.
  - Keep file times (`cp -p`), or copied outputs come out newer than what was built from them and rerun.
  - Leave out the source's `linked` markers, or `onsuccess` (`release_cached`) could delete a merged BAM or CX report before this run has linked it.
  - Temp reads deleted in the source aren't there to copy. Nothing reruns for that, but a later setting change that needs them downloads them again.
  - Merging sources with a different `uid_prefix_length`: rename the source's tree to this one's length first (`uid_rename.py`), or refuse.

* [ ] **Defer** An integrity check of the sample cache (`epicc cache verify`): nothing detects a damaged or truncated file there once a run has finished. It needs a checksum of each kept file, recorded when it is made, and the time to read the files again. Local inputs are already hashed at registration; downloaded reads are not (cluster jobs cannot write the manifest).

* [ ] **Defer** Help to free space in the sample cache. Nothing is removed automatically, on purpose: a sheet that no longer lists a sample doesn't mean its work is not wanted, and an old folder may belong to a project between two rounds of analysis. `epicc cache status` only reports sizes and users. If the cache grows too large in practice, consider a command that removes what the user names (a sample, a UID, a genome or settings no longer used), with the links pointing to it, never a rule based on age or on the current sheet.

### Performance/Resource Usage

* [ ] **Defer until after 1.0** Test ColCEN datasets on different clusters (Elzar, Genotoul) to extract and compare performance (Jon).

#### Default behavior adapted to number of samples

* [ ] **Defer** For all analysis or plotting which can include many samples, impose a threshold over which not to perform this analysis by default (which could still be forced with a specific flag). For example, do not perform heatmaps/metaplots on all genes if there are more than 20 samples in total. Suggest the list of analyses/plots to gate this way and a number of samples based on intensity of computation requirements for validation before installing these limitations.   

#### Faster metilene

* [ ] **Defer** Fix metilene's slow segmentation, report it upstream, then raise or drop the CHH cap (`dmr_thresholds.maxseg`).
  * **Cause**: in `src/metseg.c`, `calcSingleDiffZabs` and `findMaxZ` fill and scan an N x N table of scores for a segment of N sites, and `segmenterSTK` does it again on what is left after each piece it sets aside.
  * **Fix, tried on 0.2.9**: score from the cumulative sums without the table, and skip blocks of (start, end) whose upper bound is below the best score so far, keeping the first maximum as now. On ColCEN CHH, the output was identical on regions of the five chromosomes at a cap of 1000 (and of 2000 on Chr1), and 20,000 sites took 2 s rather than 15 s at 1000, 4 s rather than 56 s at 2000, and 15 s at 10000. Evan has the patch (80 lines).
  * **Left to do**: a whole-genome run at 10000, CG and CHG, several replicates per group, and tests; then report it to the maintainers of 0.2.9 (https://gitlab.leibniz-fli.de/kriege/metilene) and of metilene3 (https://github.com/zzhu1372/metilene3), which has the same step. metilene is GPL-2.

#### Choosing metilene's p-value correction

* [ ] **Defer** Add an option for metilene's correction for multiple tests (`-c`: 1 Bonferroni, its default and what EPICC uses; 2 Benjamini-Hochberg). `dmr_thresholds.q_value` would then mean the same with both callers, as DMRcaller's is Benjamini-Hochberg. The option goes in `dmr_thresholds`, the checks, the builder and the docs, and the texts that name each caller's correction change with it.

#### Speeding up bigwig conversion

* [ ] **Defer** Investigate faster libraries than UCSC - [bigtools](https://github.com/jackh726/bigtools), others? Should be actively maintained.
