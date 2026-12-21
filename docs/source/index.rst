.. image:: images/EPICC2_111825.png

Welcome to EPICC documentation!
===================================

A Snakemake-based pipeline for analyzing and integrating various types of (epi)genomics datasets, including histone and transcription factor ChIP-seq, CUT&RUN, CUT&Tag, ATAC-seq, RNA-seq, RAMPAGE, small RNA-seq, whole-genome bisulfite sequencing, and direct methylation from long-read sequencing.

Overview
--------

EPICC (Epigenetic Pipeline for Integrative Chromatin Characterization) is a comprehensive pipeline that processes and analyzes multiple types of (epi)genomics data. It provides an automated workflow for:

- Data preprocessing and quality control
- Read mapping and alignment
- Peak calling and differential expression analysis
- Data integration and visualization

Features
--------

- **Multiple Data Types Support**:

  - ChIP-seq: histone marks (broad peaks) and transcription factors (narrow peaks)
  - CUT&RUN and CUT&Tag (broad or narrow peak calling)
  - ATAC-seq
  - RNA-seq
  - RAMPAGE
  - small RNA-seq
  - Whole-genome bisulfite sequencing (MethylC-seq): ``WGBS``, ``WGBS_nd``, ``PBAT``, ``EMseq``
  - Direct methylation from long-read sequencing (dmC): Oxford Nanopore, PacBio

- **Automated Analysis**:

  - Reference genome preparation
  - Sample-specific processing
  - Data type-specific analysis
  - Combined analysis across samples
  - Quality control and reporting
  - Additional output options such as heatmaps, metaplots and browsers

- **Flexible Configuration**:

  - The `EPICC builder <https://cahnlab.github.io/EPICC/>`__ to build and validate sample files and options files online. The same page ships with EPICC as ``tools/epicc-builder.html`` and opens directly in a browser (it loads its table and YAML libraries from a CDN).
  - Customizable mapping parameters
  - Configurable analysis options
  - Resource management
  - Parallel processing
  - One ``epicc`` command-line wrapper (``init-profile``, ``validate``, ``run``, ``output``, ``unlock``, ``clean``, ``register``, ``cache``, ``perf``) with cluster profiles for SLURM and UGE
  - Map one sample to several reference genomes

Contents
--------

.. toctree::

   installation
   configuration
   usage
   output
   faq
   help
   development
   credits
