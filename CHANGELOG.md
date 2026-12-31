# Changelog

The main changes of each EPICC version, in short.

## Unreleased (1.0)

Changes since 0.9.0.

### Sample sheet

- `Sample_ID` is built from the other columns and is not a column of the sheet.
- `Peak_type` (broad or narrow) is a column of its own, apart from `Assay`.
- One sample can be mapped to several genomes (`B73,W22`).
- A sample can be both a control and a sample with its own control.
- A column the sheet format doesn't have stops the run, named.
- Sheets saved by a spreadsheet program are read right, by the pipeline and by the builder: quoted cells, empty lines and extra tabs.
- Optional `Comments` column for free notes.
- `Read_files` takes public `s3://` files.
- Error messages give the row's number in the sheet, and spaces around a value are ignored.
- A `dmC` row given an SRA run or a FASTQ file stops the run at the start.
- Two different samples whose levels give one name (`WT_a` + `b`, `WT` + `a_b`) stop the run instead of being merged.
- Names take letters, digits, `.`, `-` and `_` only, and can't start with `-`.
- The Control of a RAMPAGE sample can be an RNA-seq sample with other levels.
- With `--ref-genome`, a Control that is only on other genomes is named as such, not as missing from the sheet.
- Levels, samples and genes named like a number or a logical (`01`, `1.10`, `T`) keep their name in every plot and table.
- A run or file given twice in one row, other reads for the same sample on another genome, and a Control that isn't mapped to its sample's genome stop the run at the start.
- A factor given twice in `Levels` stops the run: different samples were merged as replicates.

### Reads and per-sample cache

- Each sample is identified by its input files, and its work is kept in `sample_cache/`: renaming a sample, changing the analysis name or adding samples doesn't redo alignments.
- Reports in the results folder carry the sample's name.
- BAM files are accepted for every assay, used as they are or aligned again from their reads (`--force-bam-realign`).
- Local files are recognised by their content, so a moved file reruns nothing.
- Chromosomes over 512 Mb (wheat, barley) are supported: BAM indexes are `.csi` files, and the index builds and alignments ask for memory by genome size.
- Local BAM files whose names were swapped, or reused for other data, keep to their own samples.
- Interrupted or refused downloads are tried again.
- A download that ENA cut is no longer damaged when it is resumed.
- SRA reads come from the faster of ENA and SRA, timed when the run starts, and from the other one if it fails (`sra_source`).
- An SRA run whose layout contradicts the sheet, or a sample without reads, stops the run with a clear message.
- Trimming settings can be given per assay.
- An empty adapter stops the run instead of leaving the adapters in the reads, and the builder leaves a cleared trimming field out.
- FastQC runs on every set of reads.

### ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq

- Merged samples are compared with exactly the controls their replicates name.
- Choice of the control used for pseudo-replicates (`pseudorep_control`).
- Differential peaks work on paired-end data, with a summary table of all pairs.
- Mapping strategies have a `min_mapq` value, and a `custom` strategy takes your own Bowtie2 options.
- SEACR normalises the control by default.
- When another program calls the CUT&RUN or CUT&Tag peaks, the extra files MACS2 wrote beside the earlier ones are removed.
- The strongest epic2 peaks (a p-value of 0) are written as the most significant, not as peaks without a p-value.
- epic2 counts a read pair once, not twice, and keeps the multi-mapping reads that the mapping strategy keeps.
- ATAC-seq peaks follow the peak type set in the options.
- ATAC-seq peaks are centred on the open sites (`--shift -75`), and its adapters are the ones found in the reads.
- Single-end ATAC-seq samples give peaks and tracks.
- The coverage tracks of ChIP replicates are normalised for sequencing depth, and so is their PCA.
- The selected peaks of a merged sample are those found in both pseudo-replicates.
- Motifs are looked for around the middle of peaks that have no summit, and in peaks at the end of a sequence.
- An IDR job stopped and tried again lists each region once.
- Mapping statistics work for reads given already trimmed and aligned with chromap.
- `chip_fingerprint_plots: false` makes no fingerprint plot.

### RNA-seq and RAMPAGE

- `epicc output --plot-type rnaseq-histogram` no longer reruns the whole differential expression analysis: the file it reads is kept with the other results.
- Genes are counted with featureCounts, after duplicates are marked.
- Genes with coding sequences but no exon in the GFF are counted, and annotations of NCBI (exons without a gene, `?` strands) and Ensembl (`gene:` before the names) work.
- RAMPAGE reads are aligned with their mates in the right order, so transcription start sites are at the 5' ends.
- The plot of the expression of a gene list names the genes it doesn't know and leaves them out.
- Duplicate removal is `none`, `pe` or `all`, single-end reads included.
- Choice of the edgeR test and cutoffs (`deg_options`), and a volcano plot for each pair.
- Gene RPKM values are normalised by library size.
- When no sample has a replicate, the differential analysis (small RNA too) is skipped with a warning, and the run finishes.
- MDS plots are pages of one file.
- Every sample has its own colour in the MDS plots and DEG heatmaps, past 74 samples too.
- GO results are named after the analysis and the genome.
- GO enrichment uses every GO term of a gene, and GO tables are written only when a term is enriched.
- GO enrichment works on your own lists of genes.
- A new run that finds no DEG or GO term, or has no replicates left, leaves no table or plot of the run before it.
- GO gene lists can be plain lists, with or without a header, and gene names ending in `_1` are kept whole.

### Small RNA

- Choice of the structural RNA classes to remove (`structural_rna_classes`).
- The Rfam release is fixed by default (`rfam_pin_release`).
- NEXTflex deduplication removes only true PCR copies.
- One Dicer size range for every ShortStack run and plot.
- Libraries with few reads give proper clusters.
- Merged tracks are right when one strand has no reads.
- Tracks are in reads per million mapped reads of all sizes, not of their own size: the loss of a size class shows, and sizes compare.
- Differential analysis works on a file of one or two regions; repeated names and libraries without reads are named.
- A new analysis name reuses the ShortStack run made on all samples.
- Test and cutoffs of differential clusters can be set apart from RNA-seq (`srna_deg_options`).
- Differential clusters can be scaled by all mapped reads instead of TMM, for mutants that lose most of their siRNAs (`srna_deg_options.normalization: mapped_reads`, `--srna-deg-normalization`).

### DNA methylation

- Bismark 3.
- False-positive rate of each sample, from chromosomes you choose (`conversion_control_chroms`).
- Direct methylation data follow the same `methylation_contexts` as the other assays, with a clear message when a context is missing.
- Merging replicates and making tracks are much faster on large genomes.
- A modBAM that is unaligned, or aligned to another genome or version of it, is aligned again.
- A bedMethyl file is checked for the columns EPICC needs, whatever chromosomes come first.
- Positions of a bedMethyl file where the genome has no C are left out.
- DMRs work on chromosomes with `#` in their name (`B73#0#chr1`).
- DMR calling with metilene takes less memory, and the methylation steps ask for memory by genome size.
- DMRcaller works on long-read samples with replicates, and keeps the cytosines that one of them lacks.
- The automatic DMR threshold (`min_diff: auto`) is right whatever the order of the chromosomes.
- `combine_mods: false` gives 5mC alone, and modkit is installed with the other tools.
- CHH DMRs are called with metilene on segments of at most 1,000 cytosines (`dmr_thresholds.maxseg`), down from 10,000: samples with few differences took days. About a quarter of the CHH DMRs change, mostly in their boundaries; their number stays about the same.

### Plots

- Heatmaps and profiles are drawn in R, with a common look (`plot_theme`).
- One heatmap and one profile gather every data type.
- New profile plot with one panel per mark.
- Choice of the sample and mark order (`plot_order`).
- Choice of heatmap colours, browser track colours, and value ranges.
- Several region files can be drawn as groups in one heatmap or profile.
- Heatmaps and profiles work when no region of one strand has signal.
- Choice of the heatmaps and profiles of a full run (`plot_heatmaps`, `plot_profiles`).
- Sample labels show only what differs between samples, and changing a label redraws plots only.
- With all replicates shown, each has its own shade.
- Browsers take extra annotation tracks and any number of highlights.
- A change of the browser's colors or order draws it again from the values already extracted.
- Peaks and clusters on a chromosome without genes are marked `No_gene`.
- UpSet plots of single replicates take each one's own peaks, single-end or paired-end.
- UpSet plots share one style, use little memory, and are drawn per size class for small RNAs, however many sizes there are.
- PCA is made from the coverage tracks, one point per replicate.
- Browser pages start with a short title strip instead of a blank band, and a highlighted region inside a larger one stays visible.
- Whole-chromosome browsers draw the number of genes and TEs per bin.
- Autoscaled methylation tracks of the browser stop at 100 %.
- The sRNA size zoom is in reads per million, the samples side by side on one axis.
- Up to 10 samples get 10 distinct colours, and the per-mark profiles of all data types name each sample once.

### Command line

- `epicc register` and `epicc cache status` show the samples and what is stored for each.
- `epicc --version` shows the version and, in a clone, the commit.
- `epicc clean --tmp` removes temporary folders left by killed jobs, and `--conda-envs` the software environments no step uses any more.
- `Ctrl-C` waits until Snakemake has stopped its jobs and unlocked the folder.
- `--ref-genome`, `--analysis-name` and `--te-file` for a run.
- Relative paths are read from the folder the command is run in.
- `epicc validate` takes the same options as `epicc run`, and reports a leftover lock.
- `--set-resources` and `--set-threads` after `--` change only the steps they name.
- A step's memory given as `mem` (`mem=20GB`), in a profile or after `--`, replaces its default `mem_mb` instead of stopping the run.
- A sample sheet or options file that is missing, or a folder given for one, stops every subcommand with a one-line message.
- `epicc output --background` sets the background genes of a GO analysis.
- A list of genes can't be labelled `UP_in_...` or `DOWN_in_...`, the names of the GO files of EPICC's own DEGs.
- `epicc output` takes every option of `epicc run` that changes how data is computed.
- An unknown option, or a rule EPICC doesn't have in a cluster profile, stops the run; the message names it and says which file to edit.
- An options file with nothing set gives the default values, and a file that isn't UTF-8 text is named.
- A value an option doesn't take (a misspelt word, `0,01` for a number) stops the run at the start; every such option is named, with what it takes.
- EPICC can be installed with conda (`conda create -n epicc -c conda-forge -c bioconda epicc`) and run from any folder.
- An installed EPICC finds its default options file, and works whatever the folder it is started from holds and whichever Python comes first.
- An installed EPICC writes its logs in the results folder, not in the folder it is installed in.
- A new version of EPICC installed in another environment, or a clone moved to another folder, reruns nothing because of its new place.
- An option left empty in the options file keeps its default value; a genome's setting left empty or set to `"<auto>"` is worked out by the pipeline.
- `--te-file` and `--ref-genome` take the ColCEN genome that comes with EPICC without an entry of its own in your options file.
- `--no-full-analysis`, `--no-te-analysis` and `--no-go` take effect.
- Example target files for `epicc output` come with EPICC.
- Target files can be compressed and hold comments, and names with spaces are kept whole.
- A genome, analysis or label name that can't be part of a file name stops the run at the start, and so does a folder name the tools can't take.
- Names that look like numbers (`2024.10`) are kept as written; in the options file, put them in quotes.
- `epicc perf` counts every job.

### Builder

- Every option has a field, and an imported file is exported with all its options; names EPICC doesn't know are dropped and listed.
- An imported value that EPICC doesn't take is listed, and an import starts from the default settings.
- One library can have a row per genome, and the mixed-layout warning is given for the replicates of a sample only.
- Clearer texts for beginners, with required and optional sections.
- Rows can be commented out or duplicated as a block, with undo and redo buttons; Ctrl+Z undoes one change of the sample table, and only while it is shown.
- The sheet can be copied as a command to paste on a cluster.
- Every factor of an imported sheet is kept, changing a row's assay clears what the new one doesn't take, and an emptied number is reported.
- Factors can be reordered, and several genomes picked for one sample.
- Previews of the heatmap colours, browser colours and plot order.

### Reference genomes, GO and motifs

- The JASPAR motifs are downloaded for each genome's group of species (`jaspar_db`), with a fixed release by default.
- Motif analysis is faster, and a new motif database reruns only the comparison.
- The GTF file of a genome can be a URL, as its other files.
- Another transposon file can be used for one run without replacing the first one's results.
- GO works with a genome folder given as a full path.
- A GO analysis of a gene list none of whose genes is in the background stops with a message, instead of ending without a result.
- GO files can be given as URLs, and genome files can end in `.fna`.
- Genes on a chromosome the FASTA doesn't have are left out with a warning, and annotations with spaces in a column are read whole.
- The file of protein-coding genes holds the genes with a coding sequence, whatever the annotation calls them.
- TE files in BED format can have extra columns, text scores and header lines.

### Clusters, profiles and tests

- Memory and time of a rule can be set in your own cluster profile.
- The UGE/SGE profile sends jobs with the memory of each step, and keeps their logs.
- Each job has its own temporary folder, on the project disk or on the node.
- Jobs lost with a node are restarted by SLURM only.
- Local runs keep within the memory of the machine.
- Lower memory reservations for downloads and light steps.
- Motif analysis has 24 hours on a cluster instead of 8, for large peak sets.
- Snakemake older than version 9 is refused at the start, and version 10 is not installed.
- The aligners, peak callers, counting tools and statistics packages have fixed versions, those EPICC was tested with, so two installations of one release give the same results.

### Documentation

- The user documentation is part of this repository, and is updated with each change.
- Shorter README, a FAQ, and a page for contributors.
- New figures from a full ColCEN run, one for each kind of plot, and examples of the plot options.
- The output page shows its own example where it sent the reader to another data type: the RNA-seq and mC mapping stats, the sRNA differential clusters, the ChIP and ATAC UpSet plot and the mC PCA (some from a *Nematostella vectensis* run).
- Each example figure of the output page names the study its data come from, with a link to the list of these studies on the credits page.
- The repository moved to `cahnlab/EPICC`.

## 0.9.0

- `epicc` command: `run`, `validate`, `output`, `perf`, `unlock`, `clean` and `init-profile`.
- New sample sheet, with factors, named controls and full checks before a run.
- New builder, a single HTML file opened in a browser.
- CUT&RUN, CUT&Tag, non-directional WGBS and PBAT.
- Metilene for DMRs, with thresholds that can be set or estimated from the data.
- `methylation_contexts` to analyse CG only, for example in animals.
- fastp for trimming, ENA for downloads, and Chromap as an optional aligner.
- Annotation in GTF, genome size, taxonomy ID, structural RNAs and GO database are made automatically.
- Choice of the output and genome folders, and of the intermediate files to keep.
- Fewer software environments, and cluster settings apart from the settings of each step.
- Test datasets for fission yeast, *Arabidopsis* and human.
- MIT license.
