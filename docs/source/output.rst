======
Output 
======


.. _ref-output-structure:

Output Structure
================

::

	EPICC/
	├── config/			# Main options file and recommended location for sample files and target files
	├── data/			# Test material and examples (e.g. zm_structural_RNAs.fa.gz)
	├── profiles/
	│	├── default/		# Workflow-level per-rule resource/thread defaults
	│	├── slurm/		# Template to run the pipeline on a SLURM cluster
	│	└── uge/		# Template to run the pipeline on a UGE cluster (qsub)
	├── tools/
	│	└── epicc-builder.html	# Self-contained HTML5 sample file and options file builder
	├── workflow/
	│	├── envs/		# Conda environment YAML files per analysis type
	│	├── rules/		# Snakemake rule files by data type
	│	├── scripts/		# R and Python scripts for analysis and plotting
	│	└── Snakefile		# Main Snakefile
	├── genomes/			# Genome directories created upon run
	│	├── {ref_genome}/	# Reference genome directories with sequence, annotation and indexes
	│	└── JASPAR/		# JASPAR motif databases downloaded for tomtom, shared by all genomes
	└── results/			# Results directories created upon run
		├── .epicc/		# Sample registration manifest (keep it with the results)
		├── .tmp/		# Per-job TMPDIR scratch space (auto-cleaned after each job)
		├── sample_cache/	# Per-sample downloads, trimming, alignments and tracks, by sample UID; results/<env>/ links into it
		├── combined/		# Combined analysis results
		│	├── bedfiles/	# Peak calling results
		│	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
		│	├── logs/	# Log files
		│	├── matrix/	# Data matrices
		│	├── plots/	# Visualization plots
		│	└── reports/	# Analysis reports
		└── <env>/		# Data type specific directories (ChIP, ATAC, RNA, sRNA, mC)
			├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
			├── logs/	# Log files
			├── mapped/	# Mapped reads (BAM)
			├── plots/	# Data type specific plots
			├── reports/	# QC reports
			├── tracks/	# Track files (bigwigs)
			└── */		# Data-specific directories (e.g. peaks/ for ChIP, DEG/ for RNA, DMRs/ and methylcall/ for mC, clusters/ for sRNA)

The per-sample files (downloads, trimmed reads, alignments, replicate tracks) are kept in ``results/sample_cache/``, one folder per sample, named by its ID in the cache (see :ref:`The per-sample cache <ref-sample-cache>`). The files of ``results/<env>/`` that come from there (``mapped/``, the replicate tracks of ``tracks/``) are links pointing at them, named after the sample; reports are copied, with the sample's name in them.


.. _ref-output-qc:

Quality control
===============

Every sample gets the quality reports below, named after the sample. Paths are under ``results/``, with:

- ``<S>``: the sample's ``Sample_ID``
- ``<G>``: the reference genome
- ``<a>``: the ``analysis_name``
- ``<pe|se>``: the read layout

A sample given as an aligned BAM is either realigned from its reads, and then gets every report of its data type, or used as it is (see :ref:`BAM inputs <ref-bam-inputs>`), the last column.

.. list-table::
   :header-rows: 1
   :widths: 13 15 15 15 15 15 13 14

   * - Step
     - ChIP-seq, CUT&RUN, CUT&Tag
     - ATAC-seq
     - RNA-seq, RAMPAGE
     - sRNA-seq
     - Bisulfite (WGBS, PBAT, EM-seq)
     - dmC (long reads)
     - BAM used as it is
   * - FastQC, raw reads
     - ``ChIP/reports/raw__<S>__<R1|R2|R0>_fastqc.html``
     - ``ATAC/reports/raw__<S>__<R1|R2|R0>_fastqc.html``
     - ``RNA/reports/raw__<S>__<R1|R2|R0>_fastqc.html``
     - ``sRNA/reports/raw__<S>__R0_fastqc.html``
     - ``mC/reports/raw__<S>__<R1|R2|R0>_fastqc.html``
     - none
     - none
   * - Trimming (fastp)
     - ``ChIP/reports/trim_<pe|se>__<S>.json``
     - ``ATAC/reports/trim_<pe|se>__<S>.json``
     - ``RNA/reports/trim_<pe|se>__<S>.json``
     - ``sRNA/reports/trim_se__<S>.json`` and ``.html``
     - ``mC/reports/trim_<pe|se>__<S>.json``
     - none
     - none
   * - FastQC, trimmed reads
     - ``ChIP/reports/trim__<S>__<R1|R2|R0>_fastqc.html``
     - ``ATAC/reports/trim__<S>__<R1|R2|R0>_fastqc.html``
     - ``RNA/reports/trim__<S>__<R1|R2|R0>_fastqc.html``
     - ``sRNA/reports/trim__<S>__R0_fastqc.html``; also after NEXTflex deduplication, ``deduplicated__<S>__R0_fastqc.html``, and after structural-RNA removal, ``filtered__<S>__<G>__R0_fastqc.html``
     - ``mC/reports/trim__<S>__<R1|R2|R0>_fastqc.html``
     - none
     - none
   * - Alignment
     - Bowtie2 or Chromap, duplicates, flagstat: ``ChIP/reports/bt2_<pe|se>__<S>__<G>.txt``, ``markdup_<pe|se>__<S>__<G>.txt``, ``flagstat_<pe|se>__<S>__<G>.txt``
     - Bowtie2 or Chromap, duplicates, flagstat: ``ATAC/reports/bt2_<pe|se>__<S>__<G>.txt``, ``markdup_<pe|se>__<S>__<G>.txt``, ``flagstat_<pe|se>__<S>__<G>.txt``
     - STAR, flagstat: ``RNA/reports/star_<pe|se>__<S>__<G>.txt``, ``flagstat_<pe|se>__<S>__<G>.txt``
     - ShortStack log: ``sRNA/logs/shortstack__<S>__<G>.log``
     - Bismark: ``mC/reports/final_report_<pe|se>__<S>__<G>.html``, ``trim__<S>__<G>__R1_bismark_bt2_<PE|SE>_report.txt``, ``<PE|SE>__<S>__<G>.deduplicated_splitting_report.txt``, ``<PE|SE>__<S>__<G>.deduplicated.M-bias.txt``
     - modkit summary (a note for a bedMethyl): ``mC/dmc/summary__<S>__<G>.txt``
     - its flagstat (not sRNA): ``<env>/reports/flagstat_<pe|se>__<S>__<G>.txt``
   * - Mapping statistics
     - ``ChIP/reports/summary_ChIP_<PE|SE>_mapping_stats_<S>__<G>.txt``; all samples: ``combined/reports/summary_mapping_stats_<a>_ChIP.txt`` and ``combined/plots/mapping_stats_<a>_ChIP.pdf``
     - ``ATAC/reports/summary_ATAC_<PE|SE>_mapping_stats_<S>__<G>.txt``; all samples: ``combined/reports/summary_mapping_stats_<a>_ATAC.txt`` and ``combined/plots/mapping_stats_<a>_ATAC.pdf``
     - ``RNA/reports/summary_RNA_<PE|SE>_mapping_stats_<S>__<G>.txt``; all samples: ``combined/reports/summary_mapping_stats_<a>_RNA.txt`` and ``combined/plots/mapping_stats_<a>_RNA.pdf``
     - reads by size at each step: ``sRNA/reports/sizes_stats__<S>__<G>.txt``; all samples: ``combined/reports/summary_sizes_stats_<a>_sRNA.txt``, ``combined/plots/srna_sizes_stats_<a>_sRNA.pdf`` and ``srna_sizes_stats_zoom_<a>_sRNA.pdf``
     - ``mC/reports/summary_mC_<PE|SE>_mapping_stats_<S>__<G>.txt``; all samples: ``combined/reports/summary_mapping_stats_<a>_mC.txt`` and ``combined/plots/mapping_stats_<a>_mC.pdf``
     - ``mC/reports/summary_mC_SE_mapping_stats_<S>__<G>.txt``, always in the mC table, and in its plot only for a modBAM: a bedMethyl has no reads to count, so its row holds ``NA``
     - counted from the BAM, in its data type's table and plot, marked ``*``
   * - Conversion control
     - none
     - none
     - none
     - none
     - bisulfite or enzymatic non-conversion rate, in the mapping statistics
     - estimated, when the genome lists control chromosomes
     - as its data type
   * - Fingerprint
     - ``ChIP/plots/Fingerprint__final__<S>__<G>.png``
     - none
     - none
     - none
     - none
     - none
     - as its data type
   * - Peak statistics
     - ``ChIP/reports/summary_ChIP_peak_stats_<S>__<G>.txt``; all samples: ``combined/reports/summary_peak_stats_<a>_ChIP.txt`` and ``combined/plots/peak_stats_<a>_ChIP.pdf``
     - ``ATAC/reports/summary_ATAC_peak_stats_<S>__<G>.txt``; all samples: ``combined/reports/summary_peak_stats_<a>_ATAC.txt`` and ``combined/plots/peak_stats_<a>_ATAC.pdf``
     - none
     - none
     - none
     - none
     - as its data type
   * - Replicates agree
     - IDR: ``ChIP/plots/idr_peaks_<pe|se>__<sample>__<S1>__<G>_vs_<S2>__<G>_peaks.<narrow|broad>Peak.png``; PCA: ``combined/plots/PCA__ChIP__<a>__<G>.pdf``
     - IDR: ``ATAC/plots/idr_peaks_atac__<sample>__<S1>__<G>_vs_<S2>__<G>_peaks.<narrow|broad>Peak.png``; PCA: ``combined/plots/PCA__ATAC__<a>__<G>.pdf``
     - edgeR: ``combined/plots/BCV_RNAseq_<a>_<G>.pdf`` and ``MDS_RNAseq_<a>_<G>.pdf``
     - edgeR, per target: ``combined/plots/BCV_sRNA_<a>_<G>__on_<target>.pdf`` and ``MDS_sRNA_<a>_<G>__on_<target>.pdf``
     - PCA: ``combined/plots/PCA__<mCG|mCHG|mCHH>__<a>__<G>.pdf``
     - PCA, with the bisulfite samples
     - as its data type

**Notes on the table**

- **FastQC**: ``R1`` and ``R2`` are the mates of paired-end reads, ``R0`` single-end reads. With ``trimmed_fastqs: true`` there is no raw report, fastp does not run and its reports are empty.
- **Trimming**: for the data types other than sRNA, fastp's HTML page stays in the sample's cache folder (``sample_cache/<uid>/<trim folder>/trim_<pe|se>.html``).
- **A BAM used as it is**: every read it holds counts as passing filtering, reads it holds unmapped count as unmapped, and reads are multi-mapped when they have a secondary alignment or an ``NH`` tag above 1; the table's ``Input`` column says ``pre-aligned BAM``. In the sRNA size plot, its reads are split by size into mapped and unmapped.
- **Fingerprints** are drawn for every ChIP-seq, CUT&RUN and CUT&Tag sample with a control (``chip_fingerprint_plots``); the IDR plots need two replicates or more, and the PCA three.

**Methylation false-positive rate.** For mC samples, the ``False_positive_rate`` column of the mapping stats is the percentage of methylated calls on the genome's conversion-control chromosomes, whose cytosines are unmethylated: the chloroplast of a plant, or a lambda or pUC19 spike-in added to the library (add its sequence to the reference FASTA). They are set per genome with ``conversion_control_chroms`` (default ``[Pt, ChrC, chrC]``; ``[]`` for none), named as in the FASTA and matched exactly. The next column, ``False_positive_source``, says how the rate was measured and from which chromosomes: ``bisulfite non-conversion rate from ChrC`` (``enzymatic non-conversion rate`` for EM-seq, ``estimated`` for dmC). When none of the chromosomes has a call, the rate is ``NA`` and the source ``not applicable``; if chromosomes were listed, the log ``results/mC/logs/mapping_stats_<PE|SE|dmC>__<Sample_ID>__<ref_genome>.log`` also warns that no conversion control was found. That includes the default names on a genome without a plastid: set ``conversion_control_chroms: []`` and the rate is ``NA`` without a warning. dmC samples get the rate only when the genome sets the key.


.. _ref-output-chip:

ChIP-seq, CUT&RUN, and CUT&Tag
===============================

ChIP-seq (histone marks and transcription factors), CUT&RUN, and CUT&Tag all share the ``ChIP/`` output directory. Samples with Assay ``ChIP``, ``CUT_RUN`` or ``CUT_TAG`` all route here. In analysis-level file and sample names the assay is combined with the ``Peak_type`` (e.g. ``ChIP_broad__WT__H3K9me2__Spombe``).

From alignment onward the reference genome is part of the name, so per-replicate files use ``<Sample_ID>__<ref_genome>`` (e.g. ``final__WT_ChIP_H3K9me2_rep1__ColCEN.bam``); this is what lets one sample be mapped to several genomes without collisions. Where a path below shows ``<Sample_ID>`` for a post-alignment file, read it as ``<Sample_ID>__<ref_genome>``.


Output tree
+++++++++++

::

	ChIP/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── logs/	# Log files
	├── mapped/	# Mapped reads (BAM)
	├── peaks/	# Peak files for each replicate, pseudo-replicate, and merged biological replicates; includes selected peaks (shared by merged and both pseudo-replicates) and, with two replicates or more, the peaks reproducible between them (IDR)
	├── plots/	# Fingerprints (IP vs control for each IP sample); IDR plots if at least two biological replicates
	├── reports/	# QC reports (fastp, FastQC) and summary of mapping statistics and peak statistics
	└── tracks/	# Bigwigs: coverage of each replicate (coverage__<Sample_ID>__<ref_genome>.bw), and log2FC of IP/Input for each replicate and merged if at least 2 biological replicates

The peak files have the standard columns of the ``narrowPeak`` and ``broadPeak`` formats. Columns 8 and 9 are the p-value and the q-value as -log10: the higher, the more significant. ``-1`` means that the peak caller gives none, as SEACR. ``324`` marks the strongest epic2 peaks, whose p-value is too small to be told from 0.


Mapping metrics
+++++++++++++++

- Data for each sample::

	results/ChIP/reports/summary_ChIP_<Read_layout>_mapping_stats_<Sample_ID>__<ref_genome>.txt

- Summary table::

	results/combined/reports/summary_mapping_stats_<analysis_name>_ChIP.txt

- Plot::

	results/combined/plots/mapping_stats_<analysis_name>_ChIP.pdf

.. _fig-mapping-stats:

- Example:

.. figure:: images/mapping_stats_suvhs_ChIP.png
   :alt: mapping_stats_suvhs_ChIP
   :align: center

   Mapping metrics of the ChIP-seq samples of a run: the share of reads mapped uniquely, mapped to several places, unmapped and filtered out (top), and their numbers in millions (bottom), one bar per replicate

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)


Peak metrics
++++++++++++

- Data for each sample::

	results/ChIP/reports/summary_ChIP_peak_stats_<Sample_ID>__<ref_genome>.txt

- Summary table::

	results/combined/reports/summary_peak_stats_<analysis_name>_ChIP.txt

- Plot::

	results/combined/plots/peak_stats_<analysis_name>_ChIP.pdf

.. _fig-peak-stats:

- Example:

.. figure:: images/peak_stats_suvhs_ChIP.png
   :alt: peak_stats_suvhs_ChIP
   :align: center

   Peak metrics of the ChIP-seq samples of a run

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)


Fingerprints
++++++++++++

Performed with deeptools.

- Plot for each biological replicate::

	results/ChIP/plots/Fingerprint__final__<Sample_ID>__<ref_genome>.png

.. _fig-fingerprint:

- Example:

.. figure:: images/Fingerprint__final__WT_ChIP_SUVH1_Rep1__ColCEN.png
   :alt: Fingerprint__final__WT_ChIP_SUVH1_Rep1__ColCEN
   :align: center

   Fingerprint plot comparing an IP to its control

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`


Irreproducible Discovery Rate
++++++++++++++++++++++++++++++

Performed with IDR.

- Peaks reproducible in every pair of biological replicates: the regions, and the last replicate's peaks that overlap them, with the peak caller's columns::

	results/ChIP/peaks/idr_peaks__<Assay>_<Peak_type>__<levels_label>__<IP_target>__<ref_genome>.bed
	results/ChIP/peaks/idr_peaks__<Assay>_<Peak_type>__<levels_label>__<IP_target>__<ref_genome>.<narrow|broad>Peak

- Plot for pairs of biological replicates::

	results/ChIP/plots/idr_peaks_<pe|se>__<Assay>_<Peak_type>__<levels_label>__<IP_target>__<ref_genome>__<Sample_ID_1>__<ref_genome>_vs_<Sample_ID_2>__<ref_genome>_peaks.<narrow|broad>Peak.png

.. _fig-idr:

- Example:

.. figure:: images/idr_peaks_se__ChIP_narrow__WT__SUVH1__ColCEN__WT_ChIP_SUVH1_Rep1__ColCEN_vs_WT_ChIP_SUVH1_Rep2__ColCEN_peaks.narrowPeak.png
   :alt: idr_peaks_se__ChIP_narrow__WT__SUVH1__ColCEN__WT_ChIP_SUVH1_Rep1__ColCEN_vs_WT_ChIP_SUVH1_Rep2__ColCEN_peaks.narrowPeak
   :align: center

   Plot of Irreproducible Discovery Rate for two biological replicates

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

.. _ref-motifs-analysis:

Motifs
++++++

Performed with the MEME suite. Available for narrow-peak assays: ``ChIP``, ``CUT_RUN`` and ``CUT_TAG`` samples with ``Peak_type`` ``narrow`` (e.g. TF peaks), and ATAC. Enabled by default (``motifs: true``).

- Full output from selected peaks (and IDR peaks if available) for each sample::

	results/ChIP/motifs/selected_peaks__<Assay>_<Peak_type>__<levels_label>__<IP_target>__<ref_genome>/meme/

- HTML summary of the motifs found by MEME::

	results/ChIP/motifs/selected_peaks__<Assay>_<Peak_type>__<levels_label>__<IP_target>__<ref_genome>/meme/meme_out/meme.html

- Example:

.. figure:: images/meme.png
   :alt: meme
   :align: center

   Top of the HTML output from MEME, for the SUVH1 peaks: the motifs found, each with its logo, its E-value (the smaller, the less likely to be found by chance) and the number of sites it was found at

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

- HTML summary of the motifs of both programs, MEME and STREME, similar ones grouped together::

	results/ChIP/motifs/selected_peaks__<Assay>_<Peak_type>__<levels_label>__<IP_target>__<ref_genome>/meme/meme-chip.html

- Example:

.. figure:: images/meme_chip.png
   :alt: meme_chip
   :align: center
   :width: 80%

   Top of the combined HTML output, for the same SUVH1 peaks: the first groups of motifs, from the smallest E-value, with the program that found each. MEME stops at three motifs by default (``meme_nmotifs``); STREME adds every other one it finds significant

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual outputs are in HTML format, among others)


Upset Plot
++++++++++

Performed with ComplexUpset.

- Table of combined peaks for all ChIP samples in the analysis::

	results/combined/bedfiles/combined_peaks__ChIP__<analysis_name>__<ref_genome>.bed

- Annotated by closest gene::

	results/combined/bedfiles/annotated__combined_peaks__ChIP__<analysis_name>__<ref_genome>.bed

  Its ``Category`` column says where the peak is from that gene: ``Gene_body`` (it overlaps the gene), ``Promoter`` (up to 2 kb before its start), ``Terminator`` (up to 2 kb after its end), ``Distal_upstream`` and ``Distal_downstream`` (further away), or ``No_gene`` (no gene on that chromosome). The tables of clusters and TSS below have the same columns.

- Upset plot::

	results/combined/plots/Upset_combined_peaks__ChIP__<analysis_name>__<ref_genome>.pdf

.. _fig-upset-peaks:

- Example:

.. figure:: images/Upset_combined_peaks__ChIP__suvhs__ColCEN.png
   :alt: Upset_combined_peaks__ChIP__suvhs__ColCEN
   :align: center

   UpSet plot of the peaks of the ChIP-seq samples of a run. Each column is a set of peaks found in the samples whose dots are joined below it, and in no other. The bars give their number and where they lie from the closest gene, and the violins above their distance to it.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)


RNA-seq
=======


Output tree
+++++++++++

::

	RNA/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── DEG/	# Differential expression analysis results: count tables, DEG lists for all pairwise comparisons and expression tables
	├── GO/		# Gene Ontology analysis results (optional): GO terms enriched in DEGs uniquely UP- or DOWN-regulated in each sample, and in additional GO analyses
	├── logs/	# Log files
	├── mapped/	# Mapped reads (BAM)
	├── plots/	# Expression and GO analysis plots (optional)
	├── reports/	# QC reports (fastp, FastQC) and summary of mapping statistics (STAR, samtools)
	├── tracks/	# Bigwigs: plus and minus strand CPM values for each replicate and merged replicates per sample
	└── TSS/	# Transcription start sites (RAMPAGE samples)


Mapping metrics
+++++++++++++++

- Data for each sample::

	results/RNA/reports/summary_RNA_<Read_layout>_mapping_stats_<Sample_ID>__<ref_genome>.txt

- Summary table::

	results/combined/reports/summary_mapping_stats_<analysis_name>_RNA.txt

- Plot::

	results/combined/plots/mapping_stats_<analysis_name>_RNA.pdf

- Example:

.. figure:: images/mapping_stats_suvhs_RNA.png
   :alt: mapping_stats_suvhs_RNA
   :align: center

   Mapping metrics of the RNA-seq samples of a run, two samples with three replicates each, one panel per sample: the share of reads mapped uniquely, mapped to several places, unmapped and filtered out (top), and their numbers in millions (bottom)

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)


Differential Expression analysis
++++++++++++++++++++++++++++++++

Counts from featureCounts (run on the final BAM, after duplicate marking when ``rna_deduplicate`` is set); analysis performed with edgeR. The test and cutoffs are set by ``deg_options`` (see :ref:`Configuration <configuration>`). When no sample has a replicate, samples can't be compared: only the counts and the ``genes_rpkm`` table below are made, and the results of an earlier comparison under the same analysis name are removed.

- Count data for each RNAseq sample::

	results/RNA/DEG/counts__<Sample_ID>__<ref_genome>.tab

- Summary table for all RNAseq samples used for the analysis::
	
	results/RNA/DEG/genes_rpkm__<analysis_name>__<ref_genome>.txt # Table of gene expression values for all genes in all samples in Reads per Kilobase Million (RPKM)

  In ``genes_rpkm`` (columns ``GID``, ``Sample``, ``RPKM``), each library's count is divided by the gene's length in kb (its exons, overlaps counted once) and by the library's size in millions, the reads (fragments for paired-end) assigned to a gene; ``RPKM`` is the mean over the sample's libraries. There is no TMM normalisation between samples: for that, use the expression plots (``epicc output --plot-type rnaseq-histogram``).

- Output tables of differentially expressed genes (DEG) for each pairwise comparison::
	
	results/RNA/DEG/FC_<analysis_name>__<ref_genome>__<levels_label_1>_vs_<levels_label_2>.txt # all genes in logFC sample1/sample2 and their differential statistics
	results/RNA/DEG/DEG_<analysis_name>__<ref_genome>__<levels_label_1>_vs_<levels_label_2>.txt # only DEGs

  Both tables give each gene's chromosome, start (0-based), end and strand, from its exons as featureCounts counted them. The DEG table is written for every pair, with only its header when the pair has no DEG.

  Each ``<levels_label>`` is the values of the sample file's ``Levels`` column,
  joined with ``_`` (e.g. ``Col0_seedling`` for ``genotype:Col0,tissue:seedling``).

- Output summary tables of DEGs for all pairwise comparisons::

	results/RNA/DEG/summary_DEG_stats__<analysis_name>__<ref_genome>.txt # number of differential expressed genes in all pairwise comparisons and uniquely regulated in each sample
	results/RNA/DEG/unique_DEGs__<analysis_name>__<ref_genome>.txt # list of genes uniquely regulated in each sample
	results/RNA/DEG/ReadyToPlot__<analysis_name>__<ref_genome>.RData # the analysis in R form, read by the expression plots of `epicc output --plot-type rnaseq-histogram`

- Global output from the differential analysis::

	results/combined/plots/BCV_RNAseq_<analysis_name>_<ref_genome>.pdf # Biological Coefficient of Variation of all genes
	results/combined/plots/MDS_RNAseq_<analysis_name>_<ref_genome>.pdf # Multidimensional scaling of all the samples, one page per view

  The MDS PDF has four pages: dimensions 1 and 2 with points, the same with
  replicate labels, then dimensions 2 and 3 the same two ways. With three
  libraries only the first two pages are drawn. With two libraries, one page
  says that an MDS plot needs at least three.

.. _fig-bcv-deg:

- Examples:

.. figure:: images/BCV_RNAseq_suvhs_ColCEN.png
   :alt: BCV_RNAseq_suvhs_ColCEN
   :align: center

   BCV plot for all genes

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

.. figure:: images/MDS_RNAseq_suvhs_ColCEN.png
   :alt: MDS_RNAseq_suvhs_ColCEN
   :align: center

   MDS plot of the RNA-seq libraries of two samples, three replicates each (second page: dimensions 1 and 2, replicates labelled)

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

- Volcano plot for each pairwise comparison::

	results/RNA/plots/Volcano__<analysis_name>__<ref_genome>__<levels_label_1>_vs_<levels_label_2>.pdf

  The x axis is the log2 fold change shrunk with ``deg_options.prior_count``;
  the tables keep the tested fold change.

- Example:

.. figure:: images/Volcano__suvhs__ColCEN__WT_vs_suvh1_3.png
   :alt: Volcano__suvhs__ColCEN__WT_vs_suvh1_3
   :align: center
   :width: 70%

   Volcano plot of one pair of samples: each dot is a gene, coloured when it is differentially expressed (higher in the first sample, ``up``, or lower, ``down``). The dashed lines are the cutoffs of ``deg_options``.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)

- Heatmap of all DEGs across all samples::
	
	results/combined/plots/Heatmap_RNAseq_cpm__<analysis_name>__<ref_genome>.pdf # all gene expression normalized by count per million
	results/combined/plots/Heatmap_RNAseq_zscore__<analysis_name>__<ref_genome>.pdf # each gene normalized by Z-score

- Example:

.. figure:: images/Heatmap_RNAseq_cpm__suvhs__ColCEN.png
   :alt: Heatmap_RNAseq_cpm__suvhs__ColCEN
   :width: 60%
   :align: center

   Heatmap of expression (CPM) in all samples for all the differentially expressed genes in this analysis

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)

- Plots of expression level in all samples for the first 100 genes of ``unique_DEGs`` (listed by sample, not by significance), if there are any::
	
	results/RNA/plots/plot_expression__<analysis_name>__<ref_genome>__unique_DEGs.pdf

.. _fig-rna-exp-level:

- Example:

.. figure:: images/plot_expression__suvhs__ColCEN__usecase_genes.png
   :alt: plot_expression__suvhs__ColCEN__usecase_genes
   :align: center
   :width: 60%

   Expression of one gene (ROS1) in counts per million (CPM) in each sample: one cross per biological replicate, the bar at their mean. The colour says whether the gene is differentially expressed in that sample.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

.. _ref-go-analysis:

Gene Ontology analysis
++++++++++++++++++++++

Performed with rrvgo and TopGO.

- List of Gene Ontology (GO) terms and corresponding Gene IDs (GIDs) enriched in the DEGs uniquely UP- and DOWN-regulated in each sample::

	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__DOWN_in_<levels_label>__BP_GOs.txt # Biological Process (BP) GO terms enriched in genes only DOWN-regulated in this sample 
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__DOWN_in_<levels_label>__BP_GIDs.txt # genes in the Biological Process (BP) GO terms enriched in genes only DOWN-regulated in this sample 
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__DOWN_in_<levels_label>__MF_GOs.txt # Molecular Function (MF) GO terms enriched in genes only DOWN-regulated in this sample
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__DOWN_in_<levels_label>__MF_GIDs.txt # genes in the Molecular Function (MF) GO terms enriched in genes only DOWN-regulated in this sample
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__UP_in_<levels_label>__BP_GOs.txt # Biological Process (BP) GO terms enriched in genes only UP-regulated in this sample
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__UP_in_<levels_label>__BP_GIDs.txt # genes in the Biological Process (BP) GO terms enriched in genes only UP-regulated in this sample 
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__UP_in_<levels_label>__MF_GOs.txt # Molecular Function (MF) GO terms enriched in genes only UP-regulated in this sample
	results/RNA/GO/topGO__<analysis_name>__<ref_genome>__UP_in_<levels_label>__MF_GIDs.txt # genes in the Molecular Function (MF) GO terms enriched in genes only UP-regulated in this sample
	
- Corresponding plots::

	results/RNA/plots/topGO__<analysis_name>__<ref_genome>__DOWN_in_<levels_label>__BP_treemap.pdf # Treemap of simplified BP terms in DOWN-regulated genes in this sample
	results/RNA/plots/topGO__<analysis_name>__<ref_genome>__DOWN_in_<levels_label>__MF_treemap.pdf # Treemap of simplified MF terms in DOWN-regulated genes in this sample
	results/RNA/plots/topGO__<analysis_name>__<ref_genome>__UP_in_<levels_label>__BP_treemap.pdf # Treemap of simplified BP terms in UP-regulated genes in this sample
	results/RNA/plots/topGO__<analysis_name>__<ref_genome>__UP_in_<levels_label>__MF_treemap.pdf # Treemap of simplified MF terms in UP-regulated genes in this sample

The tables are written only when at least one term is enriched (p-value of 0.01 or less), and the plots only when there are enough of them.

- Example:

.. figure:: images/topGO__suvhs__ColCEN__DOWN_in_suvh1_3__BP_treemap.png
   :alt: topGO__suvhs__ColCEN__DOWN_in_suvh1_3__BP_treemap
   :align: center
   :width: 70%

   Treemap of the Gene Ontology terms of the Biological Process class enriched in the genes found only DOWN-regulated in one sample. Similar terms share a colour, and each box is sized by its score.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

(the actual output is in pdf format)

.. _ref-output-tss:

Transcription start sites (RAMPAGE)
+++++++++++++++++++++++++++++++++++

RAMPAGE reads start where transcription starts. Their peaks are the transcription start sites (TSS), called with MACS2 against an RNA-seq sample (see :ref:`the Control of a RAMPAGE sample <ref-rampage-control>`).

- TSS of each replicate, and of each sample (its replicates merged), in MACS2's narrowPeak format::

	results/RNA/TSS/TSS__final__<Sample_ID>__<ref_genome>_peaks.narrowPeak
	results/RNA/TSS/TSS__merged__RAMPAGE__<levels_label>__<ref_genome>_peaks.narrowPeak

- With two RAMPAGE samples or more, the table of the TSS of all samples, the same annotated by closest gene, and their UpSet plot (drawn as :ref:`the one of the peaks <fig-upset-peaks>`)::

	results/combined/bedfiles/combined_TSS__RAMPAGE__<analysis_name>__<ref_genome>.bed
	results/combined/bedfiles/annotated__combined_TSS__RAMPAGE__<analysis_name>__<ref_genome>.bed
	results/combined/plots/Upset_combined_TSS__RAMPAGE__<analysis_name>__<ref_genome>.pdf


small RNA-seq
=============


Output tree
+++++++++++

::

	sRNA/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── clusters/	# Counts and differential analysis for all samples together: de novo clusters, all genes, and all TEs (optional)
	├── shortstack/	# Joint ShortStack runs over all libraries of a genome
	├── logs/	# Log files
	├── mapped/	# Each replicate's condensed BAM and ShortStack output
	├── reports/	# QC reports (fastp, FastQC) and size statistics
	└── tracks/	# Bigwigs: plus and minus strand for each replicate and merged replicates per sample, for each size class (default, 21, 22, 23, 24 nt), in reads per million mapped reads of all sizes, so sizes and samples compare


Mapping statistics
++++++++++++++++++

- Data for each sample::

	results/sRNA/reports/sizes_stats__<Sample_ID>__<ref_genome>.txt

- Summary table::
	
	results/combined/reports/summary_sizes_stats_<analysis_name>_sRNA.txt

- Plot::
	
	results/combined/plots/srna_sizes_stats_<analysis_name>_sRNA.pdf # all read sizes after trimming
	results/combined/plots/srna_sizes_stats_zoom_<analysis_name>_sRNA.pdf # zoom to the sizes of the tracks (default 21 to 24 nt), in reads per million, samples side by side

- Example:

.. figure:: images/srna_sizes_stats_suvhs_sRNA.png
   :alt: srna_sizes_stats_suvhs_sRNA
   :align: center

   Number of reads of each size in each small RNA library, after trimming: those removed as structural RNAs (rRNA, tRNA, ...), those not mapped, and those mapped

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

.. figure:: images/srna_sizes_stats_zoom_suvhs_sRNA.png
   :alt: srna_sizes_stats_zoom_suvhs_sRNA
   :align: center

   The same, zoomed on the sizes of the tracks (21 to 24 nt by default), in reads per million of each sample's trimmed reads (all sizes), so samples of different depths compare, side by side on one axis

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

.. _ref-cluster-diff-expression:

Cluster and Differential Expression analysis
++++++++++++++++++++++++++++++++++++++++++++

Counts from ShortStack; analysis performed with edgeR. For mutants that lose most of their siRNAs, set ``srna_deg_options.normalization`` to ``mapped_reads`` (see :ref:`Configuration <configuration>`).

- ShortStack analysis on each replicate::

	results/sRNA/mapped/<Sample_ID>__<ref_genome>/clean__<Sample_ID>__<ref_genome>_condensed.bam   # alignment (with its index)
	results/sRNA/mapped/<Sample_ID>__<ref_genome>/Results.txt    # clusters found in this library
	results/sRNA/mapped/<Sample_ID>__<ref_genome>/shortstack/    # the rest of ShortStack's output (MIRNAs/, Results.gff3, strucVis plots)
	results/sRNA/mapped/<Sample_ID>__<ref_genome>/clusters.bed   # simplified BED file of clusters for downstream analyses

  The files in ``shortstack/`` are named after the sample's cache ID rather
  than its name.

- For all samples in the analysis, ShortStack runs once per target over all the libraries of the genome: on new (*de novo*) clusters, on all genes, and, with the optional TE analysis, on all TEs. The full ShortStack output is in::

	results/sRNA/shortstack/<ref_genome>__on_new_clusters__<key>/   # identifying small RNA clusters, normalizing across all samples
	results/sRNA/shortstack/<ref_genome>__on_all_genes__<key>/      # limiting mapping to all genes, normalizing across all samples
	results/sRNA/shortstack/<ref_genome>__on_all_TEs__<key>/        # limiting mapping to all TEs, normalizing across all samples (optional)

  ``<key>`` is a short code for the set of libraries. A new ``analysis_name``
  over the same samples reuses these runs. ShortStack reruns only when the
  libraries, the target loci file or the Dicer range change.

- The counts and the edgeR analysis are in these folders, with the same files in each::

	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_all_genes/
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_all_TEs/   # optional

- Each of these folders (e.g. on new clusters) also contains the files required for edgeR analysis and output from the differential analysis, following the same pattern as for DEG analysis of RNAseq::

	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/counts_for_edgeR.txt # Count data for edgeR analysis
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/samples_for_edgeR.txt # Table of samples information for edgeR analysis
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/FC_<levels_label_1>_vs_<levels_label_2>.txt # log Fold Change between each pairs of samples at all clusters
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/DEG_<levels_label_1>_vs_<levels_label_2>.txt # only differentially regulated clusters between each pair of samples
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/unique_DEGs.txt # list of clusters uniquely regulated in each sample

  When no sample has a replicate, only the counts are made, and the results of an earlier comparison are removed. As for RNA-seq, the ``DEG_`` table of every pair, and the summary below, are written with only their header when no cluster is called; ``unique_DEGs.txt`` is written only when a cluster is uniquely regulated, and the heatmaps only with two differential clusters or more.

- For each differential analysis (e.g. on new clusters), output similar to that of the RNAseq DEGs is generated, following the naming pattern ``sRNA_<analysis_name>_<ref_genome>__on_new_clusters``. It includes::
	
	results/sRNA/reports/summary_DEG_stats__<analysis_name>__<ref_genome>__on_new_clusters.txt # number of differential regulated clusters in all pairwise comparisons and uniquely regulated in each sample
	results/combined/plots/BCV_sRNA_<analysis_name>_<ref_genome>__on_new_clusters.pdf # Biological Coefficient of Variation of all clusters
	results/combined/plots/MDS_sRNA_<analysis_name>_<ref_genome>__on_new_clusters.pdf # Multidimensional scaling, one PDF with several pages (as for RNA-seq)
	results/sRNA/plots/Volcano__<analysis_name>__<ref_genome>__on_new_clusters__<levels_label_1>_vs_<levels_label_2>.pdf # volcano plot for each pair of samples
	results/combined/plots/Heatmap_sRNA_<cpm|zscore>__<analysis_name>__<ref_genome>__on_new_clusters.pdf # expression values across all differentially regulated clusters by count per million and zscore

- Examples, on the new clusters of a run with three samples (WT with two replicates, polIV and polV with one each):

.. figure:: images/BCV_sRNA_suvhs_ColCEN__on_new_clusters.png
   :alt: BCV_sRNA_suvhs_ColCEN__on_new_clusters
   :align: center

   BCV plot for all clusters

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

.. figure:: images/MDS_sRNA_suvhs_ColCEN__on_new_clusters.png
   :alt: MDS_sRNA_suvhs_ColCEN__on_new_clusters
   :align: center

   MDS plot of the sRNA libraries (second page: dimensions 1 and 2, replicates labelled)

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

.. figure:: images/Volcano__suvhs__ColCEN__on_new_clusters__WT_vs_polIV.png
   :alt: Volcano__suvhs__ColCEN__on_new_clusters__WT_vs_polIV
   :align: center
   :width: 80%

   Volcano plot of WT against polIV: each point is a cluster, coloured by whether it is more (up) or less (down) expressed in WT than in polIV, or not differential. The cloud is flat on top because this run has four libraries for three samples: no p-value is small enough for the FDR to fall below about 0.01, and every cluster that reaches it is drawn at that value

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

.. figure:: images/Heatmap_sRNA_cpm__suvhs__ColCEN__on_new_clusters.png
   :alt: Heatmap_sRNA_cpm__suvhs__ColCEN__on_new_clusters
   :align: center
   :width: 80%

   Expression (log counts per million) of the differential clusters in each library, clustered by rows and by columns

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

(the actual output is in pdf format)


Upset Plot
++++++++++

Performed with ComplexUpset.

- Table of combined clusters identified in at least one of the small RNA replicates in the analysis, split by chosen sizes::

	results/combined/bedfiles/combined_clusters__sRNA__<analysis_name>__<ref_genome>.bed

- Table of combined clusters annotated based on the closest gene::

	results/combined/bedfiles/annotated__combined_clusters__sRNA__<analysis_name>__<ref_genome>.bed

- Upset plot::

	results/combined/plots/Upset_combined_clusters__sRNA__<analysis_name>__<ref_genome>.pdf

- Example:

.. figure:: images/Upset_combined_clusters__sRNA__suvhs__ColCEN.png
   :alt: Upset_combined_clusters__sRNA__suvhs__ColCEN
   :align: center

   UpSet plot of small RNA clusters, first page (every size class together)

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

.. _fig-upset-srna-24nt:

.. figure:: images/Upset_combined_clusters__sRNA__suvhs__ColCEN_24nt.png
   :alt: Upset_combined_clusters__sRNA__suvhs__ColCEN_24nt
   :align: center

   The page of the clusters found only as 24 nt small RNAs: the polIV mutant has almost none

   Data: :ref:`Choudury et al. 2019 <ref-figure-data>`

The sRNA plot is a multi-page PDF:

- one page with every size class together;
- one page per size class (21, 22, 23 and 24 nt by default, from the Dicer range in ``shortstack_params``), with the clusters found only as that class;
- one page with the clusters found as several size classes, with dots coloured by class.

A cluster's size class always comes from every library. By default every library is its own set (``srna_upset_allreps: true``). With ``srna_upset_allreps: false`` the replicates of a sample are pooled into one set, and ``srna_upset_require_all_reps: true`` then asks for a cluster to be found as that class in every replicate. A sample whose replicates disagree is drawn as a ``Not consistent`` set on the mixed-size page. ``upset_n_intersections`` (default 30, at most 500) sets how many intersections each page draws.


DNA methylation
===============


Output tree
+++++++++++

::

	mC/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── DMRs/	# Differentially methylated regions: DMR lists per context for pairwise comparisons and summary tables
	├── logs/	# Log files
	├── mapped/	# Mapped reads (BAM)
	├── methylcall/	# CX report (Bismark-compatible) of methylation calls per cytosine
	├── reports/	# QC reports (fastp, FastQC) and mapping/methylation statistics (Bismark)
	└── tracks/	# Bigwigs: strand-specific and merged methylation percentage (0–100 %) for each replicate and per-sample merged; one set per active methylation_context


Mapping metrics
+++++++++++++++

- Data for each sample::

	results/mC/reports/summary_mC_<Read_layout>_mapping_stats_<Sample_ID>__<ref_genome>.txt

- Summary table::

	results/combined/reports/summary_mapping_stats_<analysis_name>_mC.txt

- Plot::

	results/combined/plots/mapping_stats_<analysis_name>_mC.pdf

- Example:

.. figure:: images/mapping_stats_nvec_mC.png
   :alt: mapping_stats_nvec_mC
   :align: center

   Mapping metrics of the EM-seq samples of a *Nematostella vectensis* run, four samples with two replicates each. The run also has two dmC samples given as bedMethyl files: they have no reads to count, so their rows of the summary table hold ``NA`` and they get no bar

   Data: :ref:`Xu et al. 2026 <ref-figure-data>`

(the actual output is in pdf format)


Methylation Calls
+++++++++++++++++

Performed with Bismark

- Methylation data for each sample::

	results/mC/reports/final_report_<pe|se>__<Sample_ID>__<ref_genome>.html              # HTML summary from Bismark
	results/mC/reports/<Read_layout>__<Sample_ID>__<ref_genome>.deduplicated.M-bias.txt        # M-bias statistics (Bismark)
	results/mC/reports/<Read_layout>__<Sample_ID>__<ref_genome>.deduplicated_splitting_report.txt  # extraction statistics (Bismark)
	results/mC/methylcall/<Sample_ID>__<ref_genome>.deduplicated.CX_report.txt.gz              # per-cytosine methylation values and coverage


Differentially methylated regions analysis
++++++++++++++++++++++++++++++++++++++++++

Performed with metilene (default) or DMRcaller, selected by ``dmr_caller``. One set of DMR output files is produced for each context listed in ``methylation_contexts`` (default: CG, CHG, CHH; see :ref:`Configuration <configuration>` for details).

- BED files of DMRs in each context for each pairwise comparison::

	results/mC/DMRs/<Assay>__<levels_label_1>__<ref_genome>__vs__<Assay>__<levels_label_2>__<ref_genome>__CG_DMRs.txt   # DMRs in the CG context
	results/mC/DMRs/<Assay>__<levels_label_1>__<ref_genome>__vs__<Assay>__<levels_label_2>__<ref_genome>__CHG_DMRs.txt  # DMRs in the CHG context (if context is active)
	results/mC/DMRs/<Assay>__<levels_label_1>__<ref_genome>__vs__<Assay>__<levels_label_2>__<ref_genome>__CHH_DMRs.txt  # DMRs in the CHH context (if context is active)

- Summary table for each pairwise comparison::

	results/mC/DMRs/summary__<Assay>__<levels_label_1>__<ref_genome>__vs__<Assay>__<levels_label_2>__<ref_genome>__DMRs.txt  # Counts of hyper- and hypo-methylated regions per context


Combined Output
===============


Upset Plot
++++++++++

Performed with ComplexUpset.

- Table of combined peaks for all ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq samples in the analysis (only when the genome has both ChIP and ATAC samples)::

	results/combined/bedfiles/combined_peaks__all_chip__<analysis_name>__<ref_genome>.bed

- The same table annotated based on the closest gene::

	results/combined/bedfiles/annotated__combined_peaks__all_chip__<analysis_name>__<ref_genome>.bed

- Upset plot::

	results/combined/plots/Upset_combined_peaks__all_chip__<analysis_name>__<ref_genome>.pdf

It is drawn as :ref:`the one of the ChIP-seq peaks <fig-upset-peaks>`, the ATAC samples being sets beside the ChIP marks.

- Example:

.. figure:: images/Upset_combined_peaks__all_chip__nvec__Nvec.png
   :alt: Upset_combined_peaks__all_chip__nvec__Nvec
   :align: center

   Peaks of four histone marks (ChIP-seq) and of two ATAC-seq samples of a *Nematostella vectensis* run: the number of peaks in each set (left), in each intersection of sets, split by where they lie relative to the closest gene (middle), and their distance to it (top)

   Data: :ref:`Schwaiger et al. 2014 <ref-figure-data>` (ChIP-seq) and :ref:`Xu et al. 2026 <ref-figure-data>` (ATAC-seq)

(the actual output is in pdf format)

The peak and TSS UpSet plots draw only the largest intersections (``upset_n_intersections``, default 30, at most 500). They have a title with the number of regions and intersections shown, sets grouped by mark, one band per sample (its replicates together), and a page sized to the rows drawn. By default each sample is one set built from its merged-replicate peaks; with ``upset_allreps: true`` each replicate is its own set. The "distance to closest gene" violins use a log scale that starts at 1 bp (a region overlapping a gene).


PCA
+++

- Plots with 3 replicates or more::

	results/combined/plots/PCA__<ChIP|ATAC|all_chip|mCG|mCHG|mCHH>__….pdf

  Each replicate is one point, controls included. ChIP and ATAC use the replicate
  coverage tracks, averaged over ``pca_bs``-bp bins every ``pca_step`` bp and
  log2-transformed, so a deep library (often an Input) does not stand apart for
  its depth alone. mC uses the methylation level of each context as it is.
  ``PCA__all_chip__`` (ChIP and ATAC together) is made only when the genome has
  both.

- Example:

.. figure:: images/PCA__ChIP__suvhs__ColCEN.png
   :alt: PCA__ChIP__suvhs__ColCEN
   :align: center
   :width: 80%

   PCA of the ChIP-seq replicates of a run, controls included (top), and the share of the variation each component explains (bottom)

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

.. figure:: images/PCA__mCG__nvec__Nvec.png
   :alt: PCA__mCG__nvec__Nvec
   :align: center
   :width: 80%

   PCA of the CG methylation of the replicates of a *Nematostella vectensis* run, EM-seq and dmC samples together

   Data: :ref:`Xu et al. 2026 <ref-figure-data>`

(the actual output is in pdf format)


.. _ref-output-heatmaps:

Heatmaps and metaplots
++++++++++++++++++++++

Matrices are computed with deeptools ``computeMatrix``. Heatmaps and metaplots are drawn in R (ComplexHeatmap and ggplot2).

- Each sample is labelled with what tells it apart from the other samples of the plot: its ``Levels`` values, the mark (e.g. ``mCG``), and, where they differ, the assay and the replicate (e.g. ``seedling_mCG_WGBS``). A part that is the same for every sample in the plot is left off. Colours stay keyed on ``Levels``, so samples that differ only in assay share a colour but not a name.

- Heatmaps and metaplots are made on all genes in the reference genome, and on all TEs in the TE file if the optional TE analysis is selected.
- The genes are in ``results/combined/bedfiles/<ref_genome>__all_genes.bed``. The protein-coding ones are also in ``<ref_genome>__protein_coding_genes.bed``, in the same folder, a file you can give to ``epicc output --input-file``. A gene is protein-coding when the annotation gives it a coding sequence (a ``CDS`` line); in an annotation without any, the genes of type ``gene`` and ``protein_coding_gene`` are taken.
- By default, three sets are made with a corresponding prefix, aligning all regions on their Transcription Start Sites (*tss*), Transcription End sites (*tes*) and scaling all regions to the same length (*regions*) (used for examples below). ``plot_heatmaps`` and ``plot_profiles`` choose which of the three a full run draws.
- The ``all`` figures hold every data type. DNA methylation columns are drawn as blocks and the others smoothed.

- Matrices and sorted region files::

	results/combined/matrix/final_matrix_regions__most__<analysis_name>__<ref_genome>__all_genes.gz # matrix scaled by regions for all samples except mC on all genes
	results/combined/matrix/final_matrix_regions__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix scaled by regions for mC samples on all genes
	results/combined/matrix/final_matrix_regions__all__<analysis_name>__<ref_genome>__all_genes.gz # matrix for all samples
	results/combined/matrix/Heatmap__regions__all__<analysis_name>__<ref_genome>__all_genes_sorted_regions.bed # regions in the order drawn

	# the same for tss and tes (final_matrix_tss__..., final_matrix_tes__...)
	#optional: if TE analysis is set to true, the same files will be generated for all regions in the provided TE file

- Heatmaps::

	results/combined/plots/Heatmap__regions__all__<analysis_name>__<ref_genome>__all_genes.pdf # every data type, scaled by regions, sorted by mean on the non-mC columns (default, can be changed in configuration)
	results/combined/plots/Heatmap__tss__all__<analysis_name>__<ref_genome>__all_genes.pdf # regions aligned on TSS
	results/combined/plots/Heatmap__tes__all__<analysis_name>__<ref_genome>__all_genes.pdf # regions aligned on TES

  ``Heatmap__<kind>__most__…`` (all data types except mC) and
  ``Heatmap__<kind>__mC__…`` (mC sorted on itself) can be made on demand with
  ``epicc output --plot-type heatmap --env most`` or ``--env mC``.

.. _fig-heatmap:

- Example:

.. figure:: images/Heatmap__regions__all__suvhs__ColCEN__all_genes.png
   :alt: Heatmap__regions__all__suvhs__ColCEN__all_genes
   :align: center

   Heatmap of all genes, scaled to one length, for every data type of a run (ChIP-seq, RNA-seq, sRNA-seq by size, and DNA methylation by context; RNA-seq and sRNA-seq read on each gene's own strand). Each column is a sample, each row a gene, sorted by the mean of the non-mC columns. Above each column, the profile of its mean; below, its colour scale. Open the image on its own to zoom in.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

- Metaplots::

	results/combined/plots/Profile__regions__all__<analysis_name>__<ref_genome>__all_genes.pdf # one panel per sample, a line per region group; one row of panels per mark
	results/combined/plots/Profile_pergroup__regions__all__<analysis_name>__<ref_genome>__all_genes.pdf # one panel per region group (and per mark for mC and all), a line per sample
	results/combined/plots/Profile_permark__regions__all__<analysis_name>__<ref_genome>__all_genes.pdf # one panel per mark, a line per sample, region groups by dash pattern

	# the same for tss and tes
	#optional: if TE analysis is set to true, the same files will be generated for all regions in the provided TE file

  A full analysis draws the metaplots for ``all`` (every data type), as the
  heatmaps; ``Profile*__<kind>__most__…`` and ``__mC__…`` can be made on demand
  with ``epicc output --plot-type metaplot --env most`` or ``--env mC``.

  Metaplots show the mean across regions (``profiles_scale``), as lines by
  default.

.. _fig-metaplot:

- Examples:

.. figure:: images/Profile__tss__all__suvhs__ColCEN__all_genes.png
   :alt: Profile__tss__all__suvhs__ColCEN__all_genes
   :align: center
   :width: 70%

   ``Profile__``: all genes aligned on their TSS, one panel per sample and one row of panels per mark

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

.. figure:: images/Profile_pergroup__tss__all__suvhs__ColCEN__all_genes.png
   :alt: Profile_pergroup__tss__all__suvhs__ColCEN__all_genes
   :align: center

   ``Profile_pergroup__``: the same, one panel per mark with every sample in it; the colour names the sample and the dash pattern tells apart samples that share a colour

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

.. figure:: images/Profile_permark__tss__all__suvhs__ColCEN__all_genes.png
   :alt: Profile_permark__tss__all__suvhs__ColCEN__all_genes
   :align: center

   ``Profile_permark__``: the same, one panel per mark, a line per sample (with several region groups, one dash pattern per group)

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

(the actual outputs are in pdf format)

- On your own regions, with ``epicc output`` (see :ref:`epicc output <ref-additional-output>`), the same plots are named after the plot label. The examples below take two groups of regions found by a run comparing a mutant (suvh1/3) with the wild type: those that gain H3K9me2 in the mutant, and those that gain CHH methylation.

.. _fig-heatmap-regions:

.. code-block:: bash

   epicc output --plot-type heatmap \
     --input-file h3k9me2_gain.bed,chh_hyper.bed \
     --region-labels H3K9me2_gain,CHH_hyper_DMRs \
     --plot-label usecase \
     --ref-genome ColCEN \
     --env all

.. figure:: images/Heatmap__regions__all__suvhs__ColCEN__usecase.png
   :alt: Heatmap__regions__all__suvhs__ColCEN__usecase
   :align: center

   Heatmap of the two groups of regions (111 and 78 rows), every data type of the run. Open the image on its own to zoom in.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

.. _fig-heatmap-options:

The ChIP-seq samples only, with region labels, a colour map per mark, one scale per sample, H3K9me2 fixed from -2 to 2, the columns grouped by sample with SUVH1 and SUVH3 first, and no profile above the columns:

.. code-block:: bash

   epicc output --plot-type heatmap \
     --input-file h3k9me2_gain.bed,chh_hyper.bed \
     --region-labels "H3K9me2 gain,CHH hyper-DMRs" \
     --plot-label usecase_chip_options \
     --ref-genome ColCEN \
     --env ChIP \
     --heatmap-colors H3K9me2=Reds,H3K27me3=Blues,SUVH1=Greens,SUVH3=Purples \
     --heatmaps-scales sample \
     --heatmap-plot-range H3K9me2=-2:2 \
     --no-heatmap-profile \
     --plot-group-by sample \
     --mark-order SUVH1,SUVH3,H3K9me2,H3K27me3

.. figure:: images/Heatmap__regions__ChIP__suvhs__ColCEN__usecase_chip_options.png
   :alt: Heatmap__regions__ChIP__suvhs__ColCEN__usecase_chip_options
   :align: center

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

.. _fig-heatmap-colors:

Every data type, a colour map per ChIP mark and for RNA-seq, the columns grouped by sample, wild type first:

.. code-block:: bash

   epicc output --plot-type heatmap \
     --input-file h3k9me2_gain.bed,chh_hyper.bed \
     --region-labels H3K9me2_gain,CHH_hyper_DMRs \
     --plot-label usecase_colors \
     --ref-genome ColCEN \
     --env all \
     --heatmap-colors H3K9me2=Reds,H3K27me3=Blues,SUVH1=Greens,SUVH3=Purples,RNAseq=white:darkgreen \
     --plot-group-by sample \
     --sample-order genotype=WT:suvh1_3:ros1:rdd:polIV:polV

.. figure:: images/Heatmap__regions__all__suvhs__ColCEN__usecase_colors.png
   :alt: Heatmap__regions__all__suvhs__ColCEN__usecase_colors
   :align: center

   Open the image on its own to zoom in.

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

.. _fig-profile-regions:

``Profile_permark__`` of the ChIP-seq samples on the two groups of regions, one dash pattern per group:

.. code-block:: bash

   epicc output --plot-type metaplot \
     --input-file h3k9me2_gain.bed,chh_hyper.bed \
     --region-labels "H3K9me2 gain,CHH hyper-DMRs" \
     --plot-label usecase_chip \
     --ref-genome ColCEN \
     --env ChIP

.. figure:: images/Profile_permark__regions__ChIP__suvhs__ColCEN__usecase_chip.png
   :alt: Profile_permark__regions__ChIP__suvhs__ColCEN__usecase_chip
   :align: center

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`

The same with the ``presentation`` theme, a band of one standard error around each curve, every replicate drawn (each a shade of its sample's colour), and the H3K9me2 panel fixed from -1 to 2:

.. code-block:: bash

   epicc output --plot-type metaplot ... --plot-label usecase_chip_style \
     --profile-plot-range H3K9me2=-1:2 \
     -- --config plot_theme=presentation "plot_theme_overrides={profile_type: se}" plot_allreps=True

.. figure:: images/Profile_permark__regions__ChIP__suvhs__ColCEN__usecase_chip_style.png
   :alt: Profile_permark__regions__ChIP__suvhs__ColCEN__usecase_chip_style
   :align: center

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`


Browser screenshots
+++++++++++++++++++

Performed with Gviz.

- Browser shot over whole chromosomes::

	results/combined/plots/Browser_full_chromosomes__all__<analysis_name>__<ref_genome>.pdf # Browser of all the samples on full-length chromosomes, one page per chromosome

- Example:

.. figure:: images/Browser_full_chromosomes__all__suvhs__ColCEN.png
   :alt: Browser_full_chromosomes__all__suvhs__ColCEN
   :align: center
   :width: 70%

   Browser shot of the whole of chromosome 1 (bins of 50 kb): the number of genes and of TEs per bin, then ChIP-seq, RNA-seq and sRNA-seq by strand, then DNA methylation by context

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

- Browser shot over target regions::

	results/combined/plots/Browser_<label>__<env>__<analysis_name>__<ref_genome>.pdf # Browser of all the samples (with --env all) at the target loci (as ``data/example_target_loci.bed``), one page per region

.. _fig-browser-plot:

- Example:

Made with:

.. code-block:: bash

   epicc output --plot-type browser \
     --input-file loci.bed \
     --plot-label loci24 \
     --ref-genome ColCEN \
     --env all \
     -- --config "srna_heatmap_sizes=[24]" fixed_mc_scales=False

.. figure:: images/Browser_loci24__all__suvhs__ColCEN.png
   :alt: Browser_loci24__all__suvhs__ColCEN
   :align: center
   :width: 70%

   Browser shot of a 10 kb region around the gene AT5G56380 (bins of 20 bp), with its promoter highlighted: the SUVH1 peak (red) and, inside it, the CHH DMR where the gene gains methylation in the mutant (blue). Only the 24 nt small RNAs are drawn (``srna_heatmap_sizes``), and each methylation track is scaled to its own data, up to 100 % (``fixed_mc_scales: false``).

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`

.. _fig-browser-custom:

The same with the ``tab10`` palette, H3K9me2 in dark red, the genes and TEs in other colours, the two groups of regions of the :ref:`heatmap examples <fig-heatmap-regions>` as extra tracks, and the mCHH tracks from 0 to 40 %:

.. code-block:: bash

   epicc output --plot-type browser ... --plot-label loci24_custom \
     --browser-colors default=tab10,H3K9me2=darkred,genes=black:grey80,TEs=darkolivegreen3 \
     --extra-tracks h3k9me2_gain.bed,chh_hyper.bed \
     --extra-tracks-labels "H3K9me2 gain,CHH hyper-DMR" \
     --extra-tracks-colors "#b2182b,#2166ac" \
     --browser-plot-range mCHH=0:40 \
     -- --config "srna_heatmap_sizes=[24]"

.. figure:: images/Browser_loci24_custom__all__suvhs__ColCEN.png
   :alt: Browser_loci24_custom__all__suvhs__ColCEN
   :align: center
   :width: 70%

   Data: :ref:`Cahn et al. 2024 <ref-figure-data>`, :ref:`Stroud et al. 2013 <ref-figure-data>`, :ref:`Xiao et al. 2019 <ref-figure-data>` and :ref:`Choudury et al. 2019 <ref-figure-data>`


(the actual output is in pdf format)
