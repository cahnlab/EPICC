======
Output 
======


Output Structure
================

::

	EPICC/
	├── config/			# Main options file and recommended location for sample files and target files
	├── data/			# Test material and examples (e.g. zm_structural_RNAs.fa.gz)
	├── Help/			# Help files (e.g. Structural_RNAs_Rfam.md, Gene_Ontology.md)
	├── profiles/
	│	├── default/		# Workflow-level per-rule resource/thread defaults
	│	├── slurm/		# Template to run the pipeline on a SLURM cluster
	│	└── uge/		# Template to run the pipeline on a UGE cluster (qsub)
	├── tools/
	│	└── epicc-builder.html	# Self-contained HTML5 sample sheet and options builder
	├── workflow/
	│	├── envs/		# Conda environment YAML files per analysis type
	│	├── rules/		# Snakemake rule files by data type
	│	├── scripts/		# R and Python scripts for analysis and plotting
	│	└── Snakefile		# Main Snakefile
	├── genomes/			# Genome directories created upon run
	│	└── {ref_genome}/	# Reference genome directories with sequence, annotation and indexes
	└── results/			# Results directories created upon run
		├── .tmp/		# Per-job TMPDIR scratch space (auto-cleaned after each job)
		├── combined/		# Combined analysis results
		│	├── bedfiles/	# Peak calling results
		│	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
		│	├── logs/	# Log files
		│	├── matrix/	# Data matrices
		│	├── plots/	# Visualization plots
		│	└── reports/	# Analysis reports
		└── <env>/		# Data type specific directories (ChIP, ATAC, RNA, sRNA, mC)
			├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
			├── fastq/	# Processed FASTQ files
			├── logs/	# Log files
			├── mapped/	# Mapped reads (BAM)
			├── plots/	# Data type specific plots
			├── reports/	# QC reports
			├── tracks/	# Track files (bigwigs)
			└── */		# Data-specific directories (e.g. peaks/ for ChIP, DEG/ for RNA, DMRs/ and methylcall/ for mC, clusters/ for sRNA)


ChIP-seq, CUT&RUN, and CUT&Tag
===============================

ChIP-seq (histone marks and transcription factors), CUT&RUN, and CUT&Tag all
share the ``ChIP/`` output directory. Samples with Assay ``ChIP``, ``CUT_RUN``
or ``CUT_TAG`` all route here. In analysis-level file and sample names the
assay is combined with the ``Peak_type`` (e.g. ``ChIP_broad__WT__H3K9me2__Spombe``).

Per-replicate files up to and including trimming are named with the bare
``<Sample_ID>``. From alignment onward the reference genome is part of the name,
so per-replicate files use ``<Sample_ID>__<ref_genome>`` (e.g.
``final__WT_H3K9me2_rep1__ColCEN.bam``); this is what lets one sample be mapped
to several genomes without collisions. Where a path below shows ``<Sample_ID>``
for a post-alignment file, read it as ``<Sample_ID>__<ref_genome>``.


Output tree
+++++++++++

::

	ChIP/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── fastq/	# Processed FASTQ files
	├── logs/	# Log files
	├── mapped/	# Mapped reads (BAM)
	├── peaks/	# Peak files for each replicate, pseudo-replicate, and merged biological replicates; includes selected peaks (shared by merged and both pseudo-replicates)
	├── plots/	# Fingerprints (IP vs control for each IP sample); IDR plots if at least two biological replicates
	├── reports/	# QC reports (Cutadapt/fastp) and summary of mapping statistics and peak statistics
	└── tracks/	# Bigwigs: log2FC of IP/Input for each replicate and merged if at least 2 biological replicates


Mapping metrics
+++++++++++++++

- Data for each sample::

	results/ChIP/reports/summary_ChIP_<Read_layout>_mapping_stats_<Sample_ID>.txt

- Summary table::

	results/combined/reports/summary_mapping_stats_<analysis_name>_ChIP.txt

- Plot::

	results/combined/plots/mapping_stats_<analysis_name>_ChIP.pdf

.. _fig-mapping-stats:

- Example:

.. figure:: images/mapping_stats_epicc_ChIP.png
   :alt: mapping_stats_epicc_ChIP
   :align: center

   Histogram of mapping metrics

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

.. figure:: images/peak_stats_epicc_TF.png
   :alt: peak_stats_epicc_ChIP
   :align: center

   Histogram of peak metrics

(the actual output is in pdf format)


Fingerprints
++++++++++++

Performed with deeptools.

- Plot for each biological replicate::

	results/ChIP/plots/Fingerprint__final__<Sample_ID>.png

.. _fig-fingerprint:

- Example:

.. figure:: images/Fingerprint__final__TF_SUVH1__Col0__suvh1.1__IP__Rep1__ColCEN.png
   :alt: Fingerprint__final__TF_SUVH1__Col0__suvh1.1__IP__Rep1__ColCEN
   :align: center

   Fingerprint plot comparing an IP to its control


Irreproducible Discovery Rate
++++++++++++++++++++++++++++++

Performed with IDR.

- Plot for pairs of biological replicates::

	results/ChIP/plots/idr_<Read_layout>__<Sample_ID>__<ref_genome>.<narrow|broad>Peak.png

.. _fig-idr:

- Example:

.. figure:: images/idr_se__TF_SUVH1__Col0__suvh1.1__IP__Rep1_vs_Rep2__ColCEN_peaks.narrowPeak.png
   :alt: idr_se__TF_SUVH1__Col0__suvh1.1__IP__Rep1_vs_Rep2__ColCEN_peaks.narrowPeak
   :align: center

   Plot of Irreproducible Discovery Rate for two biological replicates

.. _ref-motifs-analysis:

Motifs
++++++

Performed with the MEME suite. Available for narrow-peak assays: ``ChIP``, ``CUT_RUN`` and ``CUT_TAG`` samples with ``Peak_type`` ``narrow`` (e.g. TF peaks), and ATAC. Enabled by default (``motifs: true``).

- Full output from selected peaks (and IDR peaks if available) for each sample::

	results/ChIP/motifs/selected_peaks__<Sample_ID>__<ref_genome>/meme/

- HTML summary::

	results/ChIP/motifs/selected_peaks__<Sample_ID>__<ref_genome>/meme/meme_out/meme.html

- Example:

.. figure:: images/meme.png
   :alt: meme
   :align: center

   Screenshot of HTML output from MEME

(the actual output is in HTML format, among others)


Upset Plot
++++++++++

Performed with ComplexUpset.

- Table of combined peaks for all ChIP samples in the analysis::

	results/combined/bedfiles/combined_peaks__ChIP__<analysis_name>__<ref_genome>.bed

- Annotated by closest gene::

	results/combined/bedfiles/annotated__combined_peaks__ChIP__<analysis_name>__<ref_genome>.bed

- Upset plot::

	results/combined/plots/Upset_combined_peaks__ChIP__<analysis_name>__<ref_genome>.pdf

(see :ref:`Combined Output <fig-upset-peaks>` for an example)


RNA-seq
=======


Output tree
+++++++++++

::

	RNA/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── DEG/	# Differential expression analysis results: count tables, DEG lists for all pairwise comparisons, expression tables, and RData object for expression plotting
	├── fastq/	# Processed FASTQ files
	├── GO/		# Gene Ontology analysis results (optional): GO terms enriched in DEGs uniquely UP- or DOWN-regulated in each sample, and in additional GO analyses
	├── logs/	# Log files
	├── mapped/	# Mapped reads (BAM) and STAR output files
	├── plots/	# Expression and GO analysis plots (optional)
	├── reports/	# QC reports (fastp/Cutadapt) and summary of mapping statistics (STAR, samtools)
	└── tracks/	# Bigwigs: plus and minus strand CPM values for each replicate and merged replicates per sample


Mapping metrics
+++++++++++++++

- Data for each sample::

	results/RNA/reports/summary_RNA_<Read_layout>_mapping_stats_<Sample_ID>.txt

- Summary table::

	results/combined/reports/summary_mapping_stats_<analysis_name>_RNA.txt

- Plot::

	results/combined/plots/mapping_stats_<analysis_name>_RNA.pdf

(see :ref:`histone/TF ChIP-seq <fig-mapping-stats>` for an example) 


Differential Expression analysis
++++++++++++++++++++++++++++++++

Counts from featureCounts (run on the final BAM, after duplicate marking when ``rna_deduplicate`` is set); analysis performed with edgeR. The test and cutoffs are set by ``deg_options`` (see :ref:`Configuration <configuration>`).

- Count data for each RNAseq sample::

	results/RNA/DEG/counts__<Sample_ID>.tab

- Summary tables for all RNAseq samples used for the analysis:: 
	
	results/RNA/DEG/counts__<analysis_name>__<ref_genome>.txt # Count data output by featureCounts
	results/RNA/DEG/samples__<analysis_name>__<ref_genome>.txt # Table of samples information for edgeR analysis
	results/RNA/DEG/genes_rpkm__<analysis_name>__<ref_genome>.txt # Table of gene expression values for all genes in all samples in Reads per Kilobase Million (RPKM)

- Output tables of differentially expressed genes (DEG) for each pairwise comparison:: 
	
	results/RNA/DEG/FC_<analysis_name>__<ref_genome>__<levels_label_1>_vs_<levels_label_2>.txt # all genes in logFC sample1/sample2 and their differential statistics
	results/RNA/DEG/DEG_<analysis_name>__<ref_genome>__<levels_label_1>_vs_<levels_label_2>.txt # only DEGs

  Each ``<levels_label>`` is the ``__``-joined sequence of factor values from the
  sample sheet ``Levels`` column (e.g. ``Col0__seedling`` for
  ``genotype:Col0,tissue:seedling``).

- Output summary tables of DEGs for all pairwise comparisons:: 

	results/RNA/DEG/summary_DEG_stats__<analysis_name>__<ref_genome>.txt # number of differential expressed genes in all pairwise comparisons and uniquely regulated in each sample
	results/RNA/DEG/unique_DEGs__<analysis_name>__<ref_genome>.txt # list of genes uniquely regulated in each sample

- Rdata object for plotting expression levels::

	results/RNA/DEG/ReadyToPlot__<analysis_name>__<ref_genome>.RData

- Global output from the differential analysis::

	results/combined/plots/BCV_RNAseq_<analysis_name>_<ref_genome>.pdf # Biological Coefficient of Variation of all genes
	results/combined/plots/MDS_RNAseq_<analysis_name>_<ref_genome>.pdf # Multidimensional scaling of all the samples, one page per view

.. _fig-bcv-deg:

- Examples:

.. figure:: images/BCV_RNAseq_epicc_ColCEN.png
   :alt: BCV_RNAseq_epicc_ColCEN
   :align: center

   BCV plot for all genes

.. figure:: images/MDS2.png
   :alt: MDS2
   :align: center

   MDS plot for all RNA-seq samples

  The MDS PDF has four pages: dimensions 1 and 2 with points, the same with
  replicate labels, then dimensions 2 and 3 the same two ways. With three
  libraries only the first two pages are drawn. With two libraries, one page
  says that an MDS plot needs at least three.

- Volcano plot for each pairwise comparison::

	results/RNA/plots/Volcano__<analysis_name>__<ref_genome>__<levels_label_1>_vs_<levels_label_2>.pdf

  The x axis is the log2 fold change shrunk with ``deg_options.prior_count``;
  the tables keep the tested fold change.

- Heatmap of all DEGs across all samples::
	
	results/combined/plots/Heatmap_RNAseq_cpm__<analysis_name>__<ref_genome>.pdf # all gene expression normalized by count per million
	results/combined/plots/Heatmap_RNAseq_zscore__<analysis_name>__<ref_genome>.pdf # each gene normalized by Z-score

- Example:

.. figure:: images/Heatmap_RNAseq_cpm__epicc__ColCEN.png
   :alt: Heatmap_RNAseq_cpm__epicc__ColCEN
   :align: center

   Heatmap of expression (CPM) in all samples for all the differentially expressed genes in this analysis

(the actual output is in pdf format)

- Plots of expression level in all samples for the top 100 DEGs (if present)::
	
	results/combined/plots/plot_expression__<analysis_name>__<ref_genome>__unique_DEGs.pdf

.. _fig-rna-exp-level:

- Example:

.. figure:: images/RNAseq_expression.png
   :alt: RNAseq_expression
   :align: center

   Histogram of gene expression (RPKM) in the different samples (dots = biological replicates, bar = mean) for one differentially expressed gene

.. _ref-go-analysis:

Gene Ontology analysis
++++++++++++++++++++++

Performed with rrvgo and TopGO.

- List of Gene Ontology (GO) terms and corresponding Gene IDs (GIDs) enriched in the DEGs uniquely UP- and DOWN-regulated in each sample::

	results/RNA/GO/topGO_DOWN_in_<levels_label>_BP_GOs.txt # Biological Process (BP) GO terms enriched in genes only DOWN-regulated in this sample 
	results/RNA/GO/topGO_DOWN_in_<levels_label>_BP_GIDs.txt # genes in the Biological Process (BP) GO terms enriched in genes only DOWN-regulated in this sample 
	results/RNA/GO/topGO_DOWN_in_<levels_label>_MF_GOs.txt # Molecular Function (MF) GO terms enriched in genes only DOWN-regulated in this sample
	results/RNA/GO/topGO_DOWN_in_<levels_label>_MF_GIDs.txt # genes in the Molecular Function (MF) GO terms enriched in genes only DOWN-regulated in this sample
	results/RNA/GO/topGO_UP_in_<levels_label>_BP_GOs.txt # Biological Process (BP) GO terms enriched in genes only UP-regulated in this sample
	results/RNA/GO/topGO_UP_in_<levels_label>_BP_GIDs.txt # genes in the Biological Process (BP) GO terms enriched in genes only UP-regulated in this sample 
	results/RNA/GO/topGO_UP_in_<levels_label>_MF_GOs.txt # Molecular Function (MF) GO terms enriched in genes only UP-regulated in this sample
	results/RNA/GO/topGO_UP_in_<levels_label>_MF_GIDs.txt # genes in the Molecular Function (MF) GO terms enriched in genes only DOWN-regulated in this sample 
	
- Corresponding plots::

	results/RNA/plots/topGO_DOWN_in_<levels_label>_BP_treemap.pdf # Treemap of simplified BP terms in DOWN-regulated genes in this sample
	results/RNA/plots/topGO_DOWN_in_<levels_label>_MF_treemap.pdf # Treemap of simplified MF terms in DOWN-regulated genes in this sample
	results/RNA/plots/topGO_UP_in_<levels_label>_BP_treemap.pdf # Treemap of simplified BP terms in UP-regulated genes in this sample
	results/RNA/plots/topGO_UP_in_<levels_label>_MF_treemap.pdf # Treemap of simplified MF terms in UP-regulated genes in this sample

If not enough terms are enriched, these plots might not be created.

- Example:

.. figure:: images/topGO_DOWN_in_Col0__suvh13_BP_treemap.png
   :alt: topGO_DOWN_in_Col0__suvh13_BP_treemap
   :align: center

   Treemap of the enriched Gene Ontology term of the Biological Process class in unique Down-regulated genes of this sample 

(the actual output is in pdf format)


small RNA-seq
=============


Output tree
+++++++++++

::

	sRNA/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── clusters/	# Counts and differential analysis for all samples together: de novo clusters, all genes, and all TEs (optional)
	├── shortstack/	# Joint ShortStack runs over all libraries of a genome
	├── fastq/	# Processed FASTQ files
	├── logs/	# Log files
	├── mapped/	# Links to each replicate's condensed BAM and ShortStack output (kept in the sample cache)
	├── reports/	# QC reports (fastp/Cutadapt) and size statistics
	└── tracks/	# Bigwigs: plus and minus strand CPM for each replicate and merged replicates per sample, for each size class (default, 21, 22, 23, 24 nt)


Mapping statistics
++++++++++++++++++

- Data for each sample::

	results/sRNA/reports/sizes_stats__<Sample_ID>.txt

- Summary table:: 
	
	results/combined/reports/summary_sizes_stats_<analysis_name>_sRNA.txt

- Plot::
	
	results/combined/plots/srna_sizes_stats_<analysis_name>_sRNA.pdf # all sizes found in the raw data
	results/combined/plots/srna_sizes_stats_zoom_<analysis_name>_sRNA.pdf # zoom to chosen sizes (default 21 to 24nt)

- Example:

.. figure:: images/srna_sizes_stats_epicc_sRNA.png
   :alt: srna_sizes_stats_epicc_sRNA
   :align: center

   Histogram of size distribution in small RNA samples

.. _ref-cluster-diff-expression:

Cluster and Differential Expression analysis
++++++++++++++++++++++++++++++++++++++++++++

Counts from ShortStack; analysis performed with EdgeR.

- ShortStack analysis on each replicate::

	results/sRNA/mapped/<Sample_ID>__<ref_genome>/clean__<Sample_ID>__<ref_genome>_condensed.bam   # alignment (with its index)
	results/sRNA/mapped/<Sample_ID>__<ref_genome>/Results.txt    # clusters found in this library
	results/sRNA/mapped/<Sample_ID>__<ref_genome>/shortstack/    # the rest of ShortStack's output (MIRNAs/, Results.gff3, strucVis plots)
	results/sRNA/mapped/<Sample_ID>__<ref_genome>/clusters.bed   # simplified BED file of clusters for downstream analyses

  These are links into the sample cache, so the files in ``shortstack/`` are
  named after the sample's cache ID rather than its name.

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

- Each of these folders (e.g. on new clusters) also contains the files required for edgeR analysis and output from the differential analysis, following the same pattern than for DEG analysis of RNAseq::

	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/counts_for_edgeR.txt # Count data for edgeR analysis
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/samples_for_edgeR.txt # Table of samples information for edgeR analysis
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/FC_<levels_label_1>_vs_<levels_label_2>.txt # log Fold Change between each pairs of samples at all clusters
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/DEG_<levels_label_1>_vs_<levels_label_2>.txt # only differentially regulated clusters between each pair of samples
	results/sRNA/clusters/<analysis_name>__<ref_genome>__on_new_clusters/unique_DEGs.txt # list of clusters uniquely regulated in each sample

- For each differential analysis (e.g. on new clusters), similar output than for RNAseq DEGs will be generated, following the naming pattern ``sRNA_<analysis_name>_<ref_genome>__on_new_clusters`` pattern. It includes::
	
	results/sRNA/reports/summary_DEG_stats__<analysis_name>__<refgenome>__on_new_clusters.txt # number of differential regulated clusters in all pairwise comparisons and uniquely regulated in each sample
	results/combined/plots/BCV_RNAseq_<analysis_name>_<ref_genome>.pdf # Biological Coefficient of Variation of all genes
	results/combined/plots/MDS_sRNA_<analysis_name>_<ref_genome>__on_new_clusters.pdf # Multidimensional scaling, one PDF with several pages (as for RNA-seq)
	results/sRNA/plots/Volcano__<analysis_name>__<ref_genome>__on_new_clusters__<levels_label_1>_vs_<levels_label_2>.pdf # volcano plot for each pair of samples
	results/combined/plots/Heatmap_sRNA_<cpm|zscore>__<analysis_name>__<ref_genome>__on_new_clusters.pdf # expression values accross all differentially regulated clusters by count per million and zscore

(See :ref:`RNAseq <fig-bcv-deg>` for examples)


Upset Plot
++++++++++

Perfomed with ComplexUpset.

- Table of combined clusters identified in at least one of the small RNA replicates in the analysis, split by chosen sizes::

	results/combined/bedfiles/combined_clusters__sRNA__<analysis_name>__<ref_genome>.bed

- Table of combined clusters annotated based on the closest gene::

	results/combined/bedfiles/annotated__combined_clusters__sRNA__<analysis_name>__<ref_genome>.bed

- Upset plot::

	results/combined/plots/Upset_combined_clusters__sRNA__<analysis_name>__<ref_genome>.pdf

- Example:

.. figure:: images/Upset_combined_clusters__sRNA__epicc__ColCEN.png
   :alt: Upset_combined_clusters__sRNA__epicc__ColCEN
   :align: center

   Upset plot of small RNA clusters

The sRNA plot is a multi-page PDF:

- one page with every size class together;
- one page per size class (21, 22, 23 and 24 nt by default, from the Dicer range
  in ``shortstack_params``), with the clusters found only as that class;
- one page with the clusters found as several size classes, with dots coloured
  by class.

A cluster's size class always comes from every library. By default every library
is its own set (``srna_upset_allreps: true``). With ``srna_upset_allreps: false``
the replicates of a sample are pooled into one set, and
``srna_upset_require_all_reps: true`` then asks for a cluster to be found as that
class in every replicate. A sample whose replicates disagree is drawn as a
``Not consistent`` set on the mixed-size page. ``upset_n_intersections``
(default 30, at most 500) sets how many intersections each page draws.


DNA methylation
===============


Output tree
+++++++++++

::

	mC/
	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	├── DMRs/	# Differentially methylated regions: DMR lists per context for pairwise comparisons and summary tables
	├── fastq/	# Processed FASTQ files
	├── logs/	# Log files
	├── mapped/	# Mapped reads (BAM)
	├── methylcall/	# CX report (Bismark-compatible) of methylation calls per cytosine
	├── reports/	# QC reports (fastp/Cutadapt) and mapping/methylation statistics (Bismark)
	└── tracks/	# Bigwigs: strand-specific and merged methylation percentage (0–100 %) for each replicate and per-sample merged; one set per active methylation_context


Mapping metrics
+++++++++++++++

- Data for each sample::

	results/mC/reports/summary_mC_<Read_layout>_mapping_stats_<Sample_ID>.txt

- Summary table::

	results/combined/reports/summary_mapping_stats_<analysis_name>_mC.txt

- Plot::

	results/combined/plots/mapping_stats_<analysis_name>_mC.pdf

(see :ref:`ChIP-seq <fig-mapping-stats>` for an example)


Methylation Calls
+++++++++++++++++

Performed with Bismark

- Methylation data for each sample::

	results/mC/reports/final_report_<Read_layout>__<Sample_ID>.html              # HTML summary from Bismark
	results/mC/reports/<Read_layout>__<Sample_ID>.deduplicated.cytosine_context_summary.txt  # methylation level per sequence context (Bismark)
	results/mC/reports/<Read_layout>__<Sample_ID>.deduplicated.M-bias.txt        # M-bias statistics (Bismark)
	results/mC/reports/<Read_layout>__<Sample_ID>.deduplicated_splitting_report.txt  # extraction statistics (Bismark)
	results/mC/methylcall/<Sample_ID>.deduplicated.CX_report.txt.gz              # per-cytosine methylation values and coverage


Differentially methylated regions analysis
++++++++++++++++++++++++++++++++++++++++++

Performed with metilene (default) or DMRcaller, selected by ``dmr_caller``. One
set of DMR output files is produced for each
context listed in ``methylation_contexts`` (default: CG, CHG, CHH; see
:ref:`Configuration <configuration>` for details).

- BED files of DMRs in each context for each pairwise comparison::

	results/mC/DMRs/<SampleID_1>__vs__<SampleID_2>__CG_DMRs.txt   # DMRs in the CG context (if any)
	results/mC/DMRs/<SampleID_1>__vs__<SampleID_2>__CHG_DMRs.txt  # DMRs in the CHG context (if context is active and DMRs exist)
	results/mC/DMRs/<SampleID_1>__vs__<SampleID_2>__CHH_DMRs.txt  # DMRs in the CHH context (if context is active and DMRs exist)

- Summary table for each pairwise comparison::

	results/mC/DMRs/summary__<SampleID_1>__vs__<SampleID_2>__DMRs.txt  # Counts of hyper- and hypo-methylated regions per context


Combined Output
===============


Upset Plot
++++++++++

Perfomed with ComplexUpset.

- Table of combined peaks for all TF and histone ChIP-seq samples in the analysis::

	results/combined/bedfiles/combined_peaks__all_chip__<analysis_name>__<ref_genome>.bed

- Table of combined peaks for all TF and histone ChIP-seq samples in the analysis annotated based on the closest gene::

	results/combined/bedfiles/annotated__combined_peaks__all_chip__<analysis_name>__<ref_genome>.bed

- Upset plot::

	results/combined/plots/Upset_combined_peaks__all_chip__<analysis_name>__<ref_genome>.pdf

.. _fig-upset-peaks:

- Example:

.. figure:: images/Upset_combined_peaks__all_chip__epicc__ColCEN.png
   :alt: Upset_combined_peaks__all_chip__epicc__ColCEN
   :align: center

   Upset plot of peaks in all histone and TF ChIP-seq samples


Heatmaps and metaplots
++++++++++++++++++++++

Performed with Deeptools.

- Each sample is labelled with its Levels and mark (e.g. ``Col0_seedling_mCG``).
  When two assays profile the same mark from the same Levels (e.g. WGBS and PBAT,
  or ChIP and CUT_TAG), the colliding labels get the assay appended (e.g.
  ``Col0_seedling_mCG_PBAT``). Colours stay keyed on Levels, so such samples
  share a colour but not a name.

- Heatmaps and metaplots will be performed on all genes in the reference genome, and on all TEs in the TE file provided if optional TE analysis is selected.
- Three sets of heatmaps and metaplots will be generated with a corresponding prefix, aligning all regions on their Transcription Start Sites (*tss*), Transcription End sites (*tes*) and scaling all regions to the same lenght (*regions*) (used for examples below).
- DNA methylation samples are treated separately for these outputs due to different interpolation method requirement for vizualization ('nearest' instead of 'bilinear' for the other data types).

- Deeptool matrices and sorted region files::

	results/combined/matrix/final_matrix_regions__most__<analysis_name>__<ref_genome>__all_genes.gz # matrix scaled by regions for all samples except mC on all genes
	results/combined/matrix/final_matrix_regions__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix scaled by regions for mC samples on all genes
	results/combined/matrix/sorted_final_matrix_regions__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix scaled by regions for mC samples on all genes sorted according to other samples (only present if `heatmap_sort_mc_after_others` is set to `true`)
	results/combined/matrix/Heatmap__regions__most__<analysis_name>__<ref_genome>__all_genes_sorted_regions.bed # bed-file of regions of all genes in sorted order of all samples except mC

	results/combined/matrix/final_matrix_tss__most__<analysis_name>__<ref_genome>__all_genes.gz # matrix of regions aligned on TSS for all samples except mC on all genes
	results/combined/matrix/final_matrix_tss__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix of regions aligned on TSS for mC samples on all genes
	results/combined/matrix/sorted_final_matrix_tss__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix of regions aligned on TSS for mC samples on all genes sorted according to other samples (only present if `heatmap_sort_mc_after_others` is set to `true`)
	results/combined/matrix/Heatmap__tss__most__<analysis_name>__<ref_genome>__all_genes_sorted_regions.bed # bed-file of regions aligned on TSS of all genes in sorted order of all samples except mC

	results/combined/matrix/final_matrix_tes__most__<analysis_name>__<ref_genome>__all_genes.gz # matrix of regions aligned on TES for all samples except mC on all genes
	results/combined/matrix/final_matrix_tes__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix of regions aligned on TES for mC samples on all genes
	results/combined/matrix/sorted_final_matrix_tes__mC__<analysis_name>__<ref_genome>__all_genes.gz # matrix of regions aligned on TES for mC samples on all genes sorted according to other samples (only present if `heatmap_sort_mc_after_others` is set to `true`)
	results/combined/matrix/Heatmap__tes__most__<analysis_name>__<ref_genome>__all_genes_sorted_regions.bed # bed-file of regions aligned on TES of all genes in sorted order of all samples except mC

	#optional: if TE analysis is set to true, the same files will be generated for all regions in the provided TE file

- Heatmaps::

	results/combined/plots/Heatmap__regions__most__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps scaled by regions of all samples except mC, sorted by mean (default, can be changed in configuration)
	results/combined/plots/Heatmap_sorted__regions__mC__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps scaled by regions of mC samples, in the same sort order than all other samples above (if `heatmap_sort_mc_after_others` is set to `true`)
	results/combined/plots/Heatmap__regions__mC__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps scaled by regions of mC samples, sorted by mean (default, can be changed in configuration if `heatmap_sort_mc_after_others` is set to `false`)

	results/combined/plots/Heatmap__tss__most__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps of regions aligned on TSS of all samples except mC, sorted by mean (default, can be changed in configuration)
	results/combined/plots/Heatmap_sorted__tss__mC__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps of regions aligned on TSS of mC samples, in the same sort order than all other samples above (if `heatmap_sort_mc_after_others` is set to `true`)
	results/combined/plots/Heatmap__tss__mC__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps of regions aligned on TSS of mC samples, sorted by mean (default, can be changed in configuration if `heatmap_sort_mc_after_others` is set to `false`)

	results/combined/plots/Heatmap__tes__most__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps of regions aligned on TSS of all samples except mC, sorted by mean of all these samples (default, can be changed in configuration)
	results/combined/plots/Heatmap_sorted__tes__mC__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps of regions aligned on TSS of mC samples, in the same sort order than all other samples above (if `heatmap_sort_mc_after_others` is set to `true`)
	results/combined/plots/Heatmap__tes__mC__<analysis_name>__<ref_genome>__all_genes.pdf # heatmaps of regions aligned on TSS of mC samples, sorted by mean of all these mC samples (if `heatmap_sort_mc_after_others` is set to `false`)

	#optional: if TE analysis is set to true, the same files will be generated for all regions in the provided TE file

.. _fig-heatmap-deeptools:

- Examples:

.. figure:: images/Heatmap__regions__most__epicc__ColCEN__all_genes.png
   :alt: Heatmap__regions__most__epicc__ColCEN__all_genes
   :align: center

   Heatmap of scaled regions for all samples but mC at all genes

.. figure:: images/Heatmap_sorted__regions__mC__epicc__ColCEN__all_genes.png
   :alt: Heatmap_sorted__regions__mC__epicc__ColCEN__all_genes
   :align: center

   Heatmap of scaled regions for mC samples at all genes in the same sorted order than above

- Metaplots::

	results/combined/plots/Profile__regions__most__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) scaled by regions of all samples except mC on all genes (each sample on its own plot).
	results/combined/plots/Profile_pergroup__regions__most__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) scaled by regions of all samples except mC on all genes (all samples on the same plot, can get messy).
	results/combined/plots/Profile__regions__mC__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) scaled by regions of mC samples on all genes (each sample on its own plot).
	results/combined/plots/Profile_pergroup__regions__mC__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) scaled by regions of mC samples on all genes (all samples on the same plot, can get messy).

	results/combined/plots/Profile__tss__most__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TSS of all samples except mC on all genes (each sample on its own plot).
	results/combined/plots/Profile_pergroup__tss__most__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TSS of all samples except mC on all genes (all samples on the same plot, can get messy).
	results/combined/plots/Profile__tss__mC__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TSS of mC samples on all genes (each sample on its own plot).
	results/combined/plots/Profile_pergroup__tss__mC__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TSS of mC samples on all genes (all samples on the same plot, can get messy).

	results/combined/plots/Profile__tes__most__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TES of all samples except mC on all genes (each sample on its own plot).
	results/combined/plots/Profile_pergroup__tes__most__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TES of all samples except mC on all genes (all samples on the same plot, can get messy).
	results/combined/plots/Profile__tes__mC__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TES of mC samples on all genes (each sample on its own plot).
	results/combined/plots/Profile_pergroup__tes__mC__<analysis_name>__<ref_genome>__all_genes.pdf # Metaplots of mean using lines (defaults, can be changed in configuration) aligned on TES of mC samples on all genes (all samples on the same plot, can get messy).

	#optional: if TE analysis is set to true, the same files will be generated for all regions in the provided TE file

.. _fig-metaplot-deeptools:

- Examples:

.. figure:: images/Profile__tss__mC__epicc__ColCEN__all_genes.png
   :alt: Profile__tss__mC__epicc__ColCEN__all_genes
   :align: center

   Metaplot of all genes aligned on their TSS for mC samples

.. figure:: images/Profile_pergroup__tss__mC__epicc__ColCEN__all_genes.png
   :alt: Profile_pergroup__tss__mC__epicc__ColCEN__all_genes
   :align: center

   Metaplot of all genes aligned on their TSS for mC samples on the same plot

(the actual outputs are in pdf format)


Browser screenshots
+++++++++++++++++++

Performed with Gviz.

- Browser shot over whole chromosomes::

	results/combined/plots/Browser_full_chromosomes__all__epicc__ColCEN.pdf # Browser of all the samples on full-length chromsomes

- Example:

.. figure:: images/Browser_full_chromosomes__all__epicc__ColCEN.png
   :alt: Browser_full_chromosomes__all__epicc__ColCEN
   :align: center

   Browser shot of full-length chromosome1 (binsize 50kb)

- Browser shot over target regions::

	results/combined/plots/Browser_interesting_genes__all__epicc__ColCEN.pdf # Browser of all the samples at the target loci `data/target_loci.bed`

.. _fig-browser-plot:

- Example:

.. figure:: images/Browser_DDM1.png
   :alt: Browser_DDM1
   :align: center

   Browser shot around a target loci, here the region surrounding the DDM1 gene (binsize 1bp)


(the actual output is in pdf format)
