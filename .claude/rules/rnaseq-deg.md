---
paths:
  - "/workflow/rules/RNAseq.smk"
  - "/workflow/scripts/deg_*"
  - "/workflow/scripts/R_call_*DEGs.R"
  - "/workflow/scripts/R_gene_expression_rpkm.R"
  - "/workflow/scripts/R_GO_analysis.R"
  - "/workflow/scripts/gene_list.R"
  - "/tests/unit/test_deg_*.py"
  - "/workflow/envs/epibutton_rnaseq.yaml"
  - "/workflow/scripts/R_build_GO_database.R"
  - "/workflow/scripts/R_plot_expression_level.R"
---

# RNA-seq, RAMPAGE and differential expression

## edgeR options and tests

- `deg_options:` sets the edgeR test and cutoffs for RNA-seq DEGs (`R_call_DEGs.R`); `srna_deg_options:` the same for differential sRNA clusters (`R_call_srna_DEGs.R`), each key it leaves out following `deg_options` (`workflow/scripts/deg_options.py`, resolved and checked at startup into `DEG_ARGS_RNA`/`DEG_ARGS_SRNA`, passed as the scripts' last arguments, so a change reruns only the two DEG rules). `test`: `qlf` (default; `estimateDisp` + `glmQLFit(robust=TRUE)` + `glmQLFTest`, then |logFC| ≥ `min_log2fc`), `treat` (`glmTreat(lfc = min_log2fc)`, FDR only — the test already holds the cutoff) or `exact` (classic `estimateCommonDisp`/`estimateTagwiseDisp` + `exactTest`). `fdr` default 0.05, `min_log2fc` default 1, `prior_count` default 2 (the `predFC` shrinkage on volcano x axes only; FC/DEG tables keep the tested logFC).
- `srna_deg_options.normalization` (sRNA only, the script's 13th argument): `tmm` (default) or `mapped_reads`, for siRNA mutants, where TMM's "most features don't change" fails. The counts stay raw: `mapped_reads` gives `DGEList` its `lib.size` (and `deg_filter` its CPM) and skips `calcNormFactors`. The totals come from `count_mapped_srna_reads` (temp, per library; `SRNA_COUNT_READS`, as the tracks count them), planned with that setting only, and are the `Mapped_reads` column of `samples_for_edgeR.txt`.
- The testing lives in `workflow/scripts/deg_common.R`, which both scripts source: one fit for every pair, a contrast by group name, logFC = sample1 vs sample2.
- Each pair also writes `RNA/plots/Volcano__{analysis}__{genome}__{s1}_vs_{s2}.pdf` (sRNA: `sRNA/plots/Volcano__{analysis}__{genome}__on_{target}__{s1}_vs_{s2}.pdf`), undeclared like the FC/DEG tables. What is written only when there is something to show (the DEG heatmaps, sRNA's `unique_DEGs.txt`, the topGO tables and treemaps: `clearGO`) is removed when its script starts, so a rerun never keeps an earlier result.
- When the samples are not compared (below), every file of an earlier comparison under the same analysis name (tables, plots, GO of the unique DEGs, checkpoints) is removed by `deg_inputs.clear_comparison`, called where the counts are gathered (`prep_files_for_DEGs`, `collect_srna_target_results`), which every run with other libraries does, a full one that then runs no edgeR included; a new output of the comparison goes in its list.
- STAR gets the mates of every library in their own order, RAMPAGE included: mate 1 has the 5' end that `call_rampage_TSS` reads (on ENCODE data 14% of mate-1 ends are within 50 bp of an annotated TSS on the same strand, against 2% with the mates swapped).
- `deg_filter` keeps the features above 1 CPM in two libraries, and stops, naming them, on libraries without a count, or when nothing is left.
- edgeR learns the dispersion from replicates, so samples are compared only when there are two and at least one has a replicate; otherwise the comparison is skipped with a warning, and there is no option for an assumed dispersion. Both sides decide alike: a full run doesn't ask for the DEGs, their plots or their GO (`compared` in `RNAseq.smk`, on `deg_inputs.comparable`; RNA keeps `genes_rpkm`, sRNA its `Counts.txt`), and the two scripts, for a target asked for alone, stop after the MDS plot (`deg_comparable`), `R_call_DEGs.R` with a header-only `unique_DEGs` and the `.RData` the expression plots need.
- `ReadyToPlot__{analysis}__{genome}.RData` is kept, not `temp()`: `epicc output --plot-type rnaseq-histogram` reads it, and as a temp file it was gone after the run, so a plot of a few genes reran edgeR for the whole analysis. It is a few hundred kB (386 kB for 19,232 genes over 6 libraries), and `clear_comparison` lists it, so a dropped comparison takes it away.
- Samples take their colours from `deg_sample_colors` (`deg_common.R`), one of its own for any number of samples. The MDS plots are pages of one PDF (`deg_mds_pages` in `deg_common.R`: dimensions 1–2 with points, then replicate labels, then 2–3 the same two ways, those two only with four libraries or more; with two libraries, or fewer than three regions, where `plotMDS` stops, one page saying so), declared by the DEG rules as `combined/plots/MDS_RNAseq_{analysis}_{genome}.pdf` and `MDS_sRNA_{analysis}_{genome}__on_{target}.pdf`.
- The edgeR inputs of both come from `workflow/scripts/deg_inputs.py` (`prep_files_for_DEGs`, `prep_files_for_differential_srna_clusters`): `edger_samples` writes the samples table (Replicate = `{levels_label}__{replicate}`, Sample, Color) and maps each Replicate to its `mapped_name`, the counts columns are named by Replicate (ShortStack's `clean__{mapped_name}_condensed` renamed by `srna_counts`), and both R scripts take them by exact name in the samples table's order (`deg_counts` in `deg_common.R`; a missing one stops the job), never by position or pattern; both tables are written by `write_table`, without quoting, since the R scripts read an ID as it is written (`quote = ""`).

## Counts and RPKM

- `count_rna` writes, after STAR's three count columns, the annotation featureCounts counted on: chromosome, start (0-based), end and strand of the gene's exons (distinct values comma-joined) and its `Length` (exons, overlaps merged); `N_` rows have `.` there. `prep_files_for_DEGs` (`rna_tables`) turns it into `RNA/DEG/genes__{analysis}__{genome}.txt` (temp; `GID Chr Start Stop Strand Length`, the libraries must agree), which `R_call_DEGs.R` takes for the FC/DEG tables' coordinates (so every counted gene has them) and `gather_gene_expression_rpkm` (`R_gene_expression_rpkm.R`, arguments counts, samples, genes, output) for `RNA/DEG/genes_rpkm__{analysis}__{genome}.txt` (`GID`, `Sample`, `RPKM`): each library's count / (Length in kb) / (library size in millions), then the mean over the sample's libraries. The library size is the library's summed gene counts (`N_` rows dropped: reads, or fragments for PE, assigned to a gene, after `--ignoreDup`), not mapped reads and not TMM. An unknown `rna_tracks.RNAseq.strandedness` stops the prep. Tests: `tests/unit/test_deg_inputs.py` (count_rna's shell on a stub featureCounts), `tests/unit/test_gene_expression_rpkm.py`.

## GO

- GO database name is auto-derived as `org.<G><species>.eg.db` (e.g. `org.Athaliana.eg.db`) — matches AnnotationForge's strict `org.<G><species>.eg.db` package-name format. To keep multiple reference genomes of the same species (e.g. ColCEN + TAIR10) from colliding in the conda env's shared R library, each genome's GO package is installed into and loaded from `genomes/<refgenome>/GO/` via per-call `lib=` / prepended `.libPaths()`.
