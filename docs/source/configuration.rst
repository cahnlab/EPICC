.. _configuration:

=============
Configuration
=============

Two files are necessary to run EPICC: an options file, in YAML format (passed with ``--options my_options.yaml``), and a sample file, in TSV format (passed with ``--samples my_samples.tsv``, or named in the options file). To create these files, it is recommended to use the EPICC builder tool.

.. _ref-epicc-builder:

EPICC builder
=============

For new users, it is recommended to use the `EPICC builder`_ to build and validate your sample file and choose analysis options. It is online, and also ships with EPICC as ``tools/epicc-builder.html``. Open the local file directly in a browser; the page needs internet access.

.. _EPICC builder: https://cahnlab.github.io/EPICC/

This tool guides users with plain-language help and exports a validated sample file and an options file ready to pass to ``epicc run``. It can also import sample files or options files previously created to be edited for new runs.

It contains 3 pages: :ref:`"Reference Genomes" <ref-builder-genomes>`, :ref:`"Samples" <ref-builder-samples>` and :ref:`"Options" <ref-builder-options>`. It is recommended to fill them in this order, since the input information is shared between the different pages.

.. _ref-builder-genomes:

Reference Genomes
-----------------

The "Reference Genomes" page records details about the files to use for the alignments.

**Multiple genomes**: multiple genomes can be created and used in the same sample file, and the same reads can be mapped on multiple genomes in parallel. See :ref:`Mapping one sample to several genomes <ref-multi-genome>` for how the genome then appears in file names.

**Genome names**: the name of the reference chosen (e.g. ``ColCEN``, ``B73_v4``, ``hg38``) must be identical in the sample file and will be used to identify output files.

**New genome**: to create a new reference, add its name in the text box and click on the ``+ Add`` button. For each new reference, you need to provide some information, such as species name and where to find the sequence and annotation files. More details about the reference genome files below: :ref:`Reference genome files <ref-reference-genomes>`.

**Export**: the "Reference Genomes" information will be exported with the rest of the options file from the "Options" page (``Export YAML``).

.. _ref-builder-samples:

Samples
-------

The "Samples" page helps you build the table containing the samples metadata.

**Rows**: each row of this table should describe a single sequencing library. Several replicates (biological or technical) should be listed individually, while reads coming from resequencing the same library can be given in the same row to be merged prior to any processing (see the ``Read_files`` column in the :ref:`sample file description <ref-sample-file>` below).

**Editing rows**: you can create new rows with the ``+ Add Row`` button; duplicate, comment or delete rows by selecting the rows with the tick boxes on the left-hand side and clicking ``Duplicate Selected``, ``Comment Selected`` or ``Delete Selected``; and reorder rows by dragging them.

**Column help**: hover over a column title to see its description above the table. Clicking a column title sorts the table by that column.

**Genomes**: genome entries created in the "Reference Genomes" page will be available automatically. New Genome entries can also be created directly in the table, which will inversely be found in the "Reference Genomes" page to be populated with details about the genome files.

**Sample ID**: the Sample ID column is not editable. It is automatically derived from the information present in the other columns, and is only shown as a preview of the names given to each sample. See :ref:`Derived Sample_ID <ref-derived-sample-id>` for more details about the names. It is not exported in the sample file, and is rebuilt internally during a run.

**Factors**: the "Factors" entries allow you to customize the names of the different levels that matter for your experimental design. By default, the factors are ``genotype`` and ``tissue``; they can be deleted, reordered, and others can be added with the ``+ Add`` button. At least one factor is required. Each factor is a column of the table, where you enter only the level (e.g. ``WT`` in the ``genotype`` column). The exported sample file stores them in a single ``Levels`` column, as ``factor:level`` pairs (e.g. ``genotype:WT,tissue:leaf``). Without any factor, the table shows that ``Levels`` column instead, to fill with the pairs.

**Use of factors**: these factors will be used to identify the output files, and to know how to process the samples:

- replicates must have the same levels and different Replicate IDs;
- pairwise comparisons (such as differential gene expression, or differentially methylated regions) are performed between every combination of levels. For example, in a simple design with 2 factors with 2 levels each (genotype: WT and mut; tissue: leaf and roots), there are 6 pairs: WT_leaf vs WT_roots; WT_leaf vs mut_leaf; WT_leaf vs mut_roots; WT_roots vs mut_leaf; WT_roots vs mut_roots; mut_leaf vs mut_roots.

More details about the different columns can also be found below: :ref:`Sample file <ref-sample-file>`.

**Checks**: the sample file is checked as it is being filled, with descriptive warnings or errors appearing at the bottom of the page. A file with errors cannot be exported since it would fail in a real run. The same checks are applied before export as at the beginning of an epicc run.

**Export**: once completed, the sample file can be exported (upper right-hand corner ``Export TSV``) to pass to the pipeline. The command to be pasted in the command line to directly write the file can be copied instead (upper right-hand corner ``Copy as command``).

**Import**: a sample file can be imported (upper right-hand corner ``Import TSV``) for samples to be edited, commented or deleted, or for addition of new samples.

**Renaming factors**: you can safely change the names of your factors even after running the pipeline on some samples, to correct a mistake or after adding new samples that require a different factor (e.g. to compare your data with a different study so you need to add the new factor ``site``). Per-sample processing (trimming, mapping, ...) will not be repeated for existing data; only the new samples will be processed, and the resulting new analysis will be performed. See :ref:`Sample registration <ref-sample-registration>` for why that is the case.

.. _ref-builder-options:

Options
-------

The "Options" page holds the configuration details of your run.

**Required options**: the name of the analysis (default: ``epicc``) and the name and path of the sample file created previously (automatically updated from the name given in the "Samples" page).

**Sample file path**: a relative sample file path is read from the EPICC folder when you run EPICC from a clone of its repository, and from the folder you start ``epicc`` from when EPICC is installed with conda. A file passed through the command-line with ``--samples my_samples.tsv`` takes priority over the file named here.

**Optional options**: the other parameters are optional, which means that the pipeline will run with some default values (see the :ref:`Full list of options <ref-full-options>`). These defaults should be adapted to the specifics of your analysis. Advanced options per data type can also be edited, as well as plot appearance options.

**Help text**: plain help text below each option details what it does, and can change when you change an option from its default. A good rule to follow is that if you don't know what a setting does, do not change it.

**Export**: the options file can then be exported (upper right-hand corner ``Export YAML``) to pass to the pipeline with ``--options my_options.yaml``.

**Defaults**: options left out of your file keep the values of the default options file, ``config/epicc-options.yaml``, which ``epicc`` uses alone when ``--options`` is not given.

**YAML-only options**: a few options have no field, because changing them is rarely a good idea. The :ref:`Full list of options <ref-full-options>` marks them **YAML only**. Add them to the exported file by hand; if you import that file into the builder again, the builder names them, keeps them, and writes them back when you export.

More details can also be found below: :ref:`Options file <ref-configuration-file>`.

.. _ref-sample-file:

Sample file
===========

Summary
-------

You can also prepare your sample file manually, without using EPICC builder. Prepare your sample file (start from the documented template at ``config/example_samples.tsv``). It is a tab-separated file (TSV) **with a header row** and up to 10 columns; each row defines one sample. Pass it to the pipeline via ``epicc run --samples my_samples.tsv``.

.. code-block:: text

   Assay  Genome  Levels  Replicate_ID  Read_files  Read_layout  IP_target  Control  Peak_type  Comments

The four trailing columns (``IP_target``, ``Control``, ``Peak_type``, ``Comments``) may be left blank or omitted from the right-hand end of a row for assays without IP targets (e.g. WGBS). Lines starting with ``#`` are skipped, so rows can be parked without deleting them. The builder keeps such commented rows: it shows them greyed out, leaves them out of its checks, and writes them back as they were. Its ``Comment Selected`` button comments or uncomments rows. An active row whose ``Control`` is a commented sample is an error. Trailing whitespace on any field is stripped.

- **Assay**: The experimental method only. Must be one of: ``ChIP``, ``CUT_RUN``, ``CUT_TAG``, ``ATAC``, ``RNAseq``, ``RAMPAGE``, ``sRNA``, ``WGBS``, ``WGBS_nd``, ``PBAT``, ``EMseq``, ``dmC``.

- **Genome**: Reference genome name (e.g. ``ColCEN``, ``Spombe``). Must match an entry under ``genomes:`` in the options file and must not contain ``__``. To map the same reads to several references, comma-separate them (e.g. ``B73,W22``); see :ref:`Mapping one sample to several genomes <ref-multi-genome>`.

- **Levels**: Comma-separated ``factor:level`` pairs describing experimental conditions (e.g. ``genotype:WT,tissue:leaf``). All samples in the file must use the same factor names, in the same order. Factor names and levels must not contain ``=``. The level values (not the factor names) are joined with ``_`` to form the label used in analysis-level file names (e.g. ``WT_leaf``). Give control samples (Input, WCE, IgG) meaningful Levels too, since Levels determine how samples are grouped. At least one ``factor:level`` pair is required. In the builder, each factor is a column and you enter only the level (e.g. ``WT`` in the ``genotype`` column); the builder writes the pairs during export (see :ref:`"Samples" <ref-builder-samples>`).

- **Replicate_ID**: Replicate identifier (e.g. ``rep1``, ``B``). All samples sharing the same ``Assay``, ``Levels``, ``IP_target`` and ``Genome`` are considered replicates and will be grouped for downstream analysis. Control replicates are grouped the same way, the peak type aside: one Input serves broad and narrow IPs at once, but a CUT&RUN IgG and a CUT&Tag IgG with the same ``Levels`` stay two controls.

- **Read_files**: Path to input data. Accepts:

  - SRA accession (downloaded automatically): ``SRR27821931``
  - Multiple inputs merged with ``+``: ``SRR27821931+SRR27821932``, or ``a.fq.gz+b.fq.gz``. ``+``-merge works for SRA accessions and FASTQ files (local or URL) and all components must be of the same type. For PE FASTQs, keep each pair together: ``a_R1.fq.gz,a_R2.fq.gz+b_R1.fq.gz,b_R2.fq.gz``. BAM and bedMethyl inputs cannot be merged this way; merge them upstream.
  - Local FASTQ path (SE): ``/archive/fastq/sample.fq.gz``
  - Local FASTQ paths (PE, comma-separated R1,R2): ``/archive/fastq/sample_R1.fq.gz,/archive/fastq/sample_R2.fq.gz``
  - HTTP(S) URL to a FASTQ, BAM, or bedMethyl file
  - Public S3 URI: ``s3://bucket/key/sample.bam``. Only public (authentication-free) objects are supported: there is no request signing and no credentials. Requester-Pays buckets (including SRA's Original-Format ``s3://sra-pub-src-*`` buckets) do not work; use the plain SRA accession instead.
  - Local BAM path: a modBAM for ``dmC``, or a BAM for any other assay, aligned or not (see :ref:`BAM inputs <ref-bam-inputs>`). SAM files are not accepted; convert them with ``samtools view -b -o sample.bam sample.sam``.

  Local paths must exist before the run starts, and the same file or accession must not appear in more than one sample.

  If a download fails, see :ref:`faq-download-failed`.

- **Read_layout**: ``PE`` for paired-end data or ``SE`` for single-end data. For SRA accessions this must match the run's real layout: the download rule checks what ``fasterq-dump`` produced and stops with the accession name if the two disagree, rather than carrying an empty FASTQ through mapping.

- **IP_target**: Required for ``ChIP``, ``CUT_RUN`` and ``CUT_TAG``, including control rows. The antibody target (e.g. ``H3K9me2``, ``TB1``) for IP samples, or the control type (e.g. ``Input``, ``WCE``, ``IgG``) for control samples. Leave blank for other assays.

- **Control**: :ref:`Derived Sample_ID <ref-derived-sample-id>` of the control sample for this IP (e.g. ``WT_leaf_ChIP_Input_rep1``). Required on ``ChIP``/``CUT_RUN``/``CUT_TAG`` IP rows for peak calling, and on ``RAMPAGE`` rows for TSS calling. Leave blank for plain control samples and other assays. Several IP samples can share one control. A control may itself declare a ``Control`` (a *dual-role* sample, see :ref:`ChIP-seq <ref-chip-dual-role>` below), but a chain can be at most two levels deep. A pulldown row with no ``Control`` is not peak-callable and is dropped from the peak and analysis targets.

- **Peak_type**: ``broad`` or ``narrow``, the peak-calling type. Required on ``ChIP``, ``CUT_RUN`` and ``CUT_TAG`` rows that call peaks, that is, rows with a ``Control``. Optional on a control-only row, which calls no peaks. Must be blank for every other assay (ATAC's peak type is fixed narrow type). It is an analytical choice kept separate from the assay, so the same libraries can be re-analyzed under the other peak type by editing this one column.

- **Comments**: Optional free text for your own notes (e.g. ``resequenced 2026-03; higher duplication than rep2``). Never read by the pipeline and never part of analysis names or output paths. The column may be omitted entirely.

Columns specific to each assay type
------------------------------------

.. _ref-chip-dual-role:

ChIP-seq — Histones and Transcription Factors
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Assay**: ``ChIP``.

- **Peak_type**: ``broad`` for histone marks with broad peaks (e.g. H3K9me2, H3K27me3) or ``narrow`` for marks with narrow peaks (e.g. H3K4me3) and transcription factors. Motifs analysis (when selected) are only performed on ``narrow`` samples. The `ENCODE histone ChIP-seq target categorization <https://www.encodeproject.org/chip-seq/histone/>`__ is a good starting point: broad-domain marks (H3K27me3, H3K36me3, H3K9me1/2, H3K79me2/3, H4K20me1, H3K4me1) use ``broad``; localized marks and TFs (H3K4me2/3, H3K27ac, H3K9ac, H2AFZ) use ``narrow``.

- **IP_target**: Required for all ChIP samples including controls. The name of what was pulled down (e.g. ``H3K9me2`` or ``TB1`` for IPs; ``Input``, ``WCE``, or ``IgG`` for controls).

- **Control**: For IP samples, the :ref:`derived Sample_ID <ref-derived-sample-id>` of the control sample. Multiple IP samples can share the same control. A control may itself declare a ``Control``: in this *dual-role* case a sample is both another row's control and an analysis target in its own right (e.g. H3 serving as H3K9me2's control while itself being normalized against Input). It gets the full analysis treatment (peaks, fold-change tracks, merged analysis group). Chaining stops there: the control's control must not declare one.

  For a sample with two or more replicates, the merged peak calls and the merged fold-change track are made against a merged control: exactly the controls its replicates name. A single control replicate is used as it is; several are pooled, into ``merged__<Assay>__<levels>__<IP_target>__<genome>.bam`` (``merged__ChIP__…``, ``merged__CUT_RUN__…`` or ``merged__CUT_TAG__…``) when they are all the replicates of one control, and into ``merged__<sample>__controls.bam`` otherwise (shared by the samples that name the same controls; ``<sample>`` is the first of them by name, not always the sample at hand). A control that is also analysed itself (for example H3, the control of H3K9me2, with its own Input), and whose analysis holds the same replicates, uses its own merged file instead, named after its analysis (``merged__ChIP_broad__…``). Each replicate's own calls use the control its row names.

Example (histone):

.. code-block:: text

   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12345  PE  H3K9me2  WT_leaf_ChIP_Input_rep1  broad
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12346  PE  Input

Example (transcription factor):

.. code-block:: text

   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12347  PE  TB1    WT_leaf_ChIP_Input_rep1  narrow
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12348  PE  Input

Example (dual-role control; H3 is normalized against Input and also serves as the control for H3K9me2):

.. code-block:: text

   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR1  PE  Input
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR2  PE  H3       WT_leaf_ChIP_Input_rep1  broad
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR3  PE  H3K9me2  WT_leaf_ChIP_H3_rep1     broad

Differential nucleosome sensitivity (DNS-seq) can be analyzed with ``Assay=ChIP`` and ``Peak_type=broad``, giving the light digest ``DNS`` or ``MNase`` as ``IP_target`` and the heavy digest as ``Control``.

CUT&RUN and CUT&Tag
^^^^^^^^^^^^^^^^^^^^

- **Assay**: ``CUT_RUN`` or ``CUT_TAG``. Both route through the ChIP conda environment.

- **Peak_type**: ``broad`` for diffuse marks (H3K27me3, H3K9me2, etc.); ``narrow`` for sharp marks and TFs (H3K4me3, CTCF, etc.). See :ref:`ChIP-seq <ref-chip-dual-role>` above or the `ENCODE histone ChIP-seq target categorization <https://www.encodeproject.org/chip-seq/histone/>`__ for help choosing between the two.

- **IP_target**: Required for all CUT&x samples including controls. Use the antibody target for IPs and ``IgG`` for controls.

- **Control**: For IP samples, the :ref:`derived Sample_ID <ref-derived-sample-id>` of the IgG control. Multiple IPs commonly share a single IgG (the typical CUT&RUN convention is one IgG per batch, not per replicate). One IgG can serve broad and narrow IPs at once. CUT&RUN and CUT&Tag IgG replicates are never merged together, even with the same ``Levels``.

- **Peak callers**: Defaults are shape-aware — ``broad`` → epic2; ``narrow`` → SEACR. MACS2 is also supported. Override via ``cut_callpeaks.broad_caller`` / ``cut_callpeaks.narrow_caller`` in the options file, or ``--cut-broad-caller`` / ``--cut-narrow-caller`` on the command line.

Example (CUT&RUN sharing one IgG across replicates):

.. code-block:: text

   CUT_RUN  ColCEN  genotype:WT,tissue:endosperm  rep1  SRR8310960  PE  H3K27me3  WT_endosperm_CR_IgG_rep1  broad
   CUT_RUN  ColCEN  genotype:WT,tissue:endosperm  rep2  SRR8310958  PE  H3K27me3  WT_endosperm_CR_IgG_rep1  broad
   CUT_RUN  ColCEN  genotype:WT,tissue:endosperm  rep1  SRR8310961  PE  IgG

Example (CUT&Tag for a TF, single-end; SEACR is the default narrow caller):

.. code-block:: text

   CUT_TAG  hg38  genotype:WT,tissue:leaf  rep1  SRR12345  SE  CTCF  WT_leaf_CT_IgG_rep1  narrow
   CUT_TAG  hg38  genotype:WT,tissue:leaf  rep1  SRR12346  SE  IgG

ATAC-seq
^^^^^^^^^

- **Assay**: ``ATAC``
- **Peak_type**: Leave blank (peaks are called as narrow by default, unless ``atac_callpeaks.peaktype`` is set to ``broad`` in the options file; it applies to all samples).
- **IP_target**: Leave blank.
- **Control**: Leave blank.

RNA-seq
^^^^^^^^

- **Assay**: ``RNAseq``
- **IP_target**: Leave blank.
- **Control**: Leave blank.

RAMPAGE
^^^^^^^^

- **Assay**: ``RAMPAGE``
- **IP_target**: Leave blank.
- **Control**: :ref:`Derived Sample_ID <ref-derived-sample-id>` of the corresponding RNAseq sample (used for normalization and TSS calling).

small RNA-seq
^^^^^^^^^^^^^^

- **Assay**: ``sRNA``
- **IP_target**: Leave blank.
- **Control**: Leave blank.

Whole Genome Bisulfite Sequencing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Assay**: One of ``WGBS``, ``WGBS_nd``, ``PBAT``, or ``EMseq``. These labels identify the conversion chemistry and inform Bismark alignment parameters:

  - ``WGBS`` — standard directional WGBS (e.g. TruSeq, Swift HTP)
  - ``WGBS_nd`` — non-directional WGBS (e.g. Zymo Pico Methyl-Seq, Swift Accel-NGS)
  - ``PBAT`` — post-bisulfite adapter tagging
  - ``EMseq`` — enzymatic methyl-seq (NEB EM-seq kit)

- **IP_target**: Leave blank.
- **Control**: Leave blank.

The genome's conversion-control chromosomes (``conversion_control_chroms``, see :ref:`Reference genome files <ref-reference-genomes>`) give each sample's false-positive rate in its mapping stats (see :ref:`Quality control <ref-output-qc>`).

.. _ref-sample-dmc:

Direct Methylation from Long-Read Sequencing (dmC)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Assay**: ``dmC``. For samples with native base modifications (Oxford Nanopore, PacBio) that have not undergone bisulfite conversion.

- **Read_files**: Path to input file. Supports:

  - **modBAM**: BAM files with MM/ML methylation tags from basecalling (e.g. Dorado, Guppy)
  - **bedMethyl**: Pre-computed methylation calls in bedMethyl format (e.g. from ``modkit pileup``)

  The pipeline automatically detects the format, from the file name and then from the content. modBAM files are aligned (or used as they are, if already aligned and sorted against the reference) and processed through ``modkit pileup``. Both formats are converted to Bismark's CX report format for downstream analysis. BAM and bedMethyl inputs cannot be ``+``-merged.

- **Read_layout**: Only ``SE`` is currently supported.
- **IP_target**: Leave blank.
- **Control**: Leave blank.

.. _ref-derived-sample-id:

Derived Sample_ID
-----------------

The sample file has no ``Sample_ID`` column; the builder only shows one, read-only, as a preview. EPICC derives each sample's ID from its row:

- For ``ChIP``, ``CUT_RUN`` and ``CUT_TAG``: ``{level values}_{tag}_{IP_target}_{Replicate_ID}``. The tag is ``ChIP``, ``CR`` (``CUT_RUN``) or ``CT`` (``CUT_TAG``). Control rows follow the same rule. Examples: ``WT_leaf_ChIP_H3K9me2_rep1``, ``WT_leaf_ChIP_Input_rep1``, ``WT_leaf_CR_IgG_rep1``.
- For every other assay: ``{level values}_{assay}_{Replicate_ID}``, where the assay is ``ATAC``, ``RNA`` (for ``RNAseq``), ``RAMPAGE``, ``sRNA``, ``WGBS``, ``WGBS_nd``, ``PBAT``, ``EMseq`` or ``dmC``. Example: ``WT_leaf_RNA_rep1``.

``Genome``, ``Peak_type``, ``Read_files``, ``Read_layout``, ``Control`` and ``Comments`` never contribute to the ``Sample_ID``.

A sample file that still has a ``Sample_ID`` column (from an older EPICC) is refused. To convert it, delete the column and set each ``Control`` to the derived ID of its control row; the builder shows the derived IDs when it imports the file, and leaves the column out of its export.

Level values, ``IP_target`` and ``Replicate_ID`` become part of file names. They must not contain whitespace, ``/`` or shell metacharacters, must not contain ``__``, and must not start or end with ``_``. Two rows must not derive the same ID for the same genome: give different libraries different ``Replicate_ID`` values (or ``IP_target`` values), and list several sequencing runs of one library in one row with ``+``.

.. _ref-multi-genome:

Mapping one sample to several genomes
-------------------------------------

A comma-separated ``Genome`` (e.g. ``B73,W22``) maps one sample to every listed reference. Reads are downloaded and trimmed once, and then aligned to each reference. From alignment onward every file name carries the genome as ``<Sample_ID>__<Genome>`` (e.g. ``final__WT_ChIP_H3K9me2_rep1__B73.bam``), so the analyses for different references never collide. Each genome needs its own entry under ``genomes:`` in the options file and may not appear twice in the list.

Analysis-level (merged-replicate) files use a derived name, ``{Assay}__{levels_label}__{IP_target}__{Genome}``, where ``Assay`` is combined with the peak type for pulldown assays (e.g. ``ChIP_broad__WT__H3K9me2__Spombe``). This internal combined token appears in output paths; it is not a valid sample file value.

.. _ref-configuration-file:

Options file
============

Summary
-------

The default options file is ``config/epicc-options.yaml``. It is commented inline, and every option is listed in the :ref:`Full list of options <ref-full-options>` below. Write your own options file, with the builder or from a copy of the default one, and pass it with ``epicc run --options my_options.yaml``. Your file only needs the options you change: any option it leaves out keeps its default value from ``config/epicc-options.yaml``. Blocks merge key by key, so a file with only ``deg_options: {fdr: 0.01}`` keeps the other ``deg_options`` keys at their defaults.

An option that was renamed or removed (for example ``aligned_bams``, ``structural_rna_depletion`` or a top-level ``jaspar_db``) stops the run at startup, with a message naming what replaces it. The builder names such options when it imports a file, and leaves them out.

A relative path (e.g. ``sample_file`` or ``output_dir``) is read from the EPICC folder in a clone of the repository, and from the folder you start ``epicc`` from in a conda install.

Repository folder
^^^^^^^^^^^^^^^^^

``repo_folder`` is optional. The pipeline auto-detects the repository location from the Snakefile at runtime. Override explicitly only when accessing the repository via a non-standard path.

Analysis name
^^^^^^^^^^^^^

``analysis_name`` labels combined output files (e.g. matrices, plots, reports).

Sample file path
^^^^^^^^^^^^^^^^

``sample_file`` sets the path to the sample file. Passing ``epicc run --samples my_samples.tsv`` on the command line takes precedence.

.. _ref-output-folders:

Output folders
^^^^^^^^^^^^^^

``output_dir`` (default ``results``) is where EPICC writes its results.

``genome_dir`` (default ``genomes``) is where it prepares and stores the reference files and indices. It is recommended to keep a single genome directory across multiple sessions of ``epicc`` to save computing resources, storage and time.

Analysis parameters
^^^^^^^^^^^^^^^^^^^

Full documentation is available in ``config/epicc-options.yaml`` (all options are commented inline), in the :ref:`EPICC builder <ref-epicc-builder>`, and in the :ref:`Full list of options <ref-full-options>` below. The most commonly tuned settings can also be overridden per run with named ``epicc run`` flags (see :ref:`Named overrides <ref-named-overrides>`); a flag takes precedence over the options file.

.. _ref-reference-genomes:

Reference genome files
----------------------

For each reference genome name used in the ``Genome`` column of the sample file, add an entry under the ``genomes:`` namespace in the options file. The namespace is required; a missing ``genomes:`` block is a startup error. All ``*_file`` fields (``fasta_file``, ``gff_file``, ``te_file``, ``gaf_file``, ``gene_info_file``) accept local paths (absolute paths are recommended) or HTTP(S) URLs, which are downloaded automatically when the rule runs; gzipped inputs are handled transparently. A genome name must not contain ``__``.

.. code-block:: yaml

   genomes:
     ColCEN:
       genus: "Arabidopsis"
       species: "thaliana"
       fasta_file: "path/to/ColCEN.fa.gz"          # .fa/.fasta(.gz)
       gff_file: "path/to/ColCEN_genes.gff3.gz"    # .gff*(.gz)
       #gtf_file: "path/to/ColCEN.gtf"             # optional; auto-derived from GFF via gffread if omitted
       te_file: "path/to/ColCEN_TE.gff3.gz"        # optional; .bed(.gz) or .gff3(.gz)
       gaf_file: "data/ColCEN_infoGO.tab.gz"        # only required when GO: true
       gene_info_file: "data/ColCEN_genes_info.tab.gz"  # only required when GO: true
       ncbi_taxid: "3702"
       #genomesize: 1.3e8         # optional; auto-computed from FASTA if omitted
       #star_index: "--genomeSAindexNbases 12"  # optional; auto-computed if omitted
       #structural_rna_fafile: "<auto>"         # optional; auto-derived via Infernal/Rfam if omitted

Several fields are auto-derived at runtime and do not need to be specified: ``gtf_file`` (generated from GFF via gffread), ``genomesize`` (total non-N bases in FASTA), ``star_index`` parameters, ``structural_rna_fafile`` (fetched from Rfam via Infernal), and ``ncbi_taxid`` (looked up via the NCBI Datasets CLI). Any value provided explicitly in the options file overrides the computed value.

The ``te_file`` field accepts ``.bed(.gz)`` (used as-is) or ``.gff3(.gz)`` (auto-converted to BED6 using the GFF3 ``ID=`` attribute as the name column). The name of each feature must be unique.

The GO database for each genome is auto-derived as ``org.<G><species>.eg.db`` (e.g. ``org.Athaliana.eg.db``) and installed into and loaded from ``genomes/<refgenome>/GO/`` to prevent collisions when multiple genomes of the same species are configured (e.g. ColCEN and TAIR10).

Three more genome fields are optional:

- ``jaspar_db`` picks the JASPAR motif database (default ``auto``, from the genome's taxonomy). See :ref:`Finding motifs <ref-motifs-usage>`.
- ``conversion_control_chroms`` lists chromosomes whose cytosines are unmethylated, such as the plastid or a lambda spike-in, named as in the FASTA. Their methylation is the ``False_positive_rate`` of the mC mapping stats. The default is ``[Pt, ChrC, chrC]``; ``[]`` means none. dmC samples get the rate only when the genome sets this field.
- ``alt_te_file`` is a TE annotation used for one run in place of ``te_file``. It is usually set by ``epicc run --te-file``, and its outputs are kept apart from those of ``te_file``.

Setting ``only_genome`` to one of genome names present in the sample and options files analyzes only the samples mapped to one genome (``epicc run --ref-genome GENOME`` does the same). The rows of a multi-genome sheet for other genomes are skipped, and those genomes need no entry under ``genomes:``.

.. _ref-output-options:

Output options
--------------

.. _ref-main-output-options:

Main output options
^^^^^^^^^^^^^^^^^^^

- ``full_analysis`` (default ``true``): runs the whole analysis. Each data type gets its own analyses (peak calling, differential expression, DMRs, ...), and the data types are then combined (UpSet plots, heatmaps, metaplots). When ``false``, EPICC stops after mapping and coverage tracks (bigwigs). On the command line: ``--full-analysis`` / ``--no-full-analysis``.

- ``te_analysis`` (default ``false``): when ``true``, the combined analysis also draws heatmaps and metaplots over the transposable elements of the ``te_file`` annotation, in addition to the plots over genes. Every genome of the run needs a ``te_file`` (or ``--te-file``): a genome without one stops the run at startup. The feature name (4th column of BED, or ``ID=`` attribute for GFF3) must be unique. On the command line: ``--te-analysis`` / ``--no-te-analysis``.

- ``GO`` (default ``false``): runs the Gene Ontology analysis on the differentially expressed genes. It is off by default because it needs two files that you prepare for each genome, ``gaf_file`` and ``gene_info_file`` (see :ref:`Reference genome files <ref-reference-genomes>`). EPICC then builds the GO database itself. :ref:`Gene Ontology analysis <ref-help-go-analysis>` explains how to make the two files. They are provided in the ``data/`` folder for Arabidopsis thaliana (TAIR10 / ColCEN). The Maize B73 (v5) annotation file in ``data/`` is in the standard GAF layout, and must be converted first (Step 1 of that page). On the command line: ``--go`` / ``--no-go``.

- ``plot_allreps``: When ``true``, all individual replicates are shown on heatmaps, metaplots, and browser shots. When ``false`` (default), each sample is represented by its merged replicates track.

- ``plot_theme``, ``plot_theme_overrides``, ``plot_order``, ``heatmaps_scales``, ``heatmap_target_labels``, ``browser_colors``: the look and column order of heatmaps, metaplots and browsers. See :ref:`Plot appearance <ref-plot-appearance>`.

- ``upset_allreps`` (default ``false``): in the peak and TSS UpSet plots, one set per replicate (``true``) or per sample from merged-replicate peaks (``false``).

- ``srna_upset_allreps`` (default ``true``): in the sRNA cluster UpSet plot, one set per library (``true``) or per sample with its replicates pooled (``false``). With ``false``, ``srna_upset_require_all_reps`` (default ``false``) asks for a cluster to be found as that size class in every replicate.

- ``upset_n_intersections`` (default 30, 1 to 500): intersections drawn on each UpSet page.

- ``plot_heatmaps`` / ``plot_profiles``: Which heatmaps and metaplots a full run draws, by matrix kind: ``regions`` (scaled gene or TE bodies), ``tss`` and ``tes``. The default is all three; ``[]`` turns a family off. They are drawn on all genes, and on TEs when ``te_analysis`` is true. On large genomes the matrices behind the plots are the slow part, and only the matrices for plots you ask for are computed. Any single plot can still be made later with ``epicc output``. On the command line: ``--heatmaps`` and ``--profiles`` with ``all``, ``none`` or a comma list (``--heatmaps none --profiles tss``).

- ``keep_intermediates``: Intermediate file retention after downstream rules finish (also ``epicc run --keep-intermediates TIER``). Every tier except ``all`` deletes the processed reads once they are aligned, so a later run that adds a genome or changes alignment settings downloads and trims the reads again. Use ``all``, or ``custom`` with ``keep_trimmed_fastqs: true``, if you expect to do that.

  - ``standard`` (default): keeps per-replicate final BAMs; removes trimmed FASTQs, merged BAMs, and shifted BAMs.
  - ``none``: removes all intermediates, including final BAMs (most aggressive).
  - ``all``: keeps everything (most disk usage).
  - ``custom``: uses the per-category switches ``keep_trimmed_fastqs``, ``keep_final_bams``, ``keep_merged_bams``, ``keep_shifted_bams`` (ATAC Tn5-shifted BAMs), ``keep_cx_reports`` (per-replicate CX methylation reports; default ``true``; ``false`` removes them from the sample cache at the end of a successful run, so a renamed sample extracts again), and ``keep_dmc_intermediates`` (links the dmC aligned modBAMs and bedMethyl pileups into ``results/mC/dmc/``; ``false`` removes the cached aligned modBAM after a successful run, and the pileup stays cached). ``keep_trimmed_fastqs`` also covers the sRNA deduplicated and depleted reads.
  - See :ref:`The per-sample cache <ref-sample-cache>` for what is kept where.

- ``sample_registration``, ``uid_prefix_length``, ``hash_local_inputs``: see :ref:`Sample registration <ref-sample-registration>`.

- ``use_node_tmpdir``: Default ``false``. See :ref:`Temporary files <ref-tmpdir-routing>`.

.. _ref-intermediate-input:

Intermediate input formats
^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``trimmed_fastqs``: When ``false`` (default), trimming is performed from raw FASTQs. Set to ``true`` if pre-trimmed FASTQs are provided.

  This setting applies to *all* samples in the analysis. If you have a mix of raw and trimmed FASTQs, run the pipeline in stages:

  1. Run once for the samples starting from raw data (optionally with ``full_analysis: false`` for less output).
  2. Add the samples with trimmed FASTQs to the sample file and set ``trimmed_fastqs: true``.
  3. Run normally again.

  BAM files need no such steps: a sample file mixes them freely with FASTQs and SRA runs (see `BAM inputs`_).

.. _ref-bam-inputs:

BAM inputs
^^^^^^^^^^

``Read_files`` may give a BAM (a local path, an HTTP(S) URL or a public ``s3://`` URI) for any assay, in any row: ChIP-seq, CUT&RUN, CUT&Tag, ATAC-seq, RNA-seq, RAMPAGE, sRNA and bisulfite mC (WGBS, WGBS_nd, PBAT, EMseq). A sample file may mix BAMs with FASTQs and SRA runs. dmC is apart: its BAM is a modBAM (see :ref:`Direct Methylation <ref-sample-dmc>`). SAM files are refused (convert them with ``samtools view -b``), as are a ``+``-merge of BAMs and two BAMs in one row. ``Read_layout`` must say whether the BAM holds pairs.

What happens to a BAM sample is decided once, the first time it runs in an output directory:

- **An aligned BAM is used as it is** (the default). Every step after alignment reads it: tracks, peaks, gene counts, sRNA clusters, methylation calls. Nothing is trimmed, filtered by MAPQ, deduplicated or depleted of structural RNAs: filter it first if you need any of these. At startup EPICC lists these samples in a warning.
- **With** ``force_bam_realign: true`` (or ``--force-bam-realign`` on ``epicc run``, ``validate`` and ``output``), every new BAM sample starts from its reads instead. They are taken out of the BAM (its primary records, unmapped reads included) and go through every step as FASTQs would: trimming (unless ``trimmed_fastqs`` is on), NextFlex deduplication when it is on and structural-RNA depletion for sRNA, alignment, FastQC and mapping stats. If the reads already went through one of these steps (trimmed, or NextFlex reads already deduplicated), turn that step off for the run, or it runs on them again. The new alignment can only use the reads the BAM kept: unmapped reads are missing if the aligner dropped them, duplicates if the BAM was deduplicated, and a read whose mate is missing is dropped.
- **An unaligned BAM** (no ``@SQ`` header line) always starts from its reads. EPICC reads the header at startup: a local file directly, a remote one from the start of its download (without the network, a remote BAM is taken as aligned, and its import stops if it is not).
- **A sample already run keeps how it was run**, whatever the setting says now. To change it, delete its folder under ``sample_cache/`` (``epicc cache status`` names each sample's folder); the next run decides again as for a new sample.

An aligned BAM used as it is:

- must be aligned to the row's one ``Genome``, exactly: its ``@SQ`` lines must name the reference's sequences with their lengths, no more and no fewer. This is checked before any step reads the BAM. A row naming several genomes stops the run at startup; with ``force_bam_realign`` its reads are aligned to each.
- gets a row in the mapping-stats table and plot like any sample, marked as a pre-aligned BAM (see :ref:`Quality control <ref-output-qc>`).
- per data type:

  - ChIP-seq and ATAC-seq: tracks, peaks and the rest come from the BAM as it is, without the MAPQ filter and duplicate removal EPICC applies to its own alignments.
  - RNA-seq and RAMPAGE: gene counts from featureCounts on the BAM, and tracks from STAR, which counts an alignment without an ``NH`` tag as unique; give BAMs that carry ``NH`` (STAR, HISAT2 and most RNA aligners write it). A paired-end RAMPAGE BAM must have its mates in the order EPICC aligns them, read 2 first, so that mate 1 is the read whose 5' end marks the TSS. Nothing in a BAM tells the two orders apart.
  - sRNA: clusters from ShortStack on the BAM, which places multi-mapped reads as your aligner did. Give one primary alignment per read: alignments flagged secondary are ignored, but an aligner that writes extra alignments as further primary records (bowtie 1 with ``-k`` or ``-a``) has each one counted as a read.
  - Bisulfite mC: the BAM must come from Bismark (the methylation extractor reads its ``XM``, ``XR`` and ``XG`` tags; a BAM without them stops). Deduplicate it first (``deduplicate_bismark``) if it should be.

- is linked into the sample cache rather than copied when it is a coordinate-sorted local file, so keep it where it is: a later step may read it again. If you move it, give its new path in the sample file: its content keeps its UID (unless ``hash_local_inputs`` is off), and the next run points the link at the new place, so nothing is imported again. With ``keep_final_bams: false``, only EPICC's link or copy is removed at the end of a run, never your file.

Trimming
^^^^^^^^

``quality_threshold``, ``min_read_length``, ``trim_front``, ``adapter1`` and ``adapter2`` set the fastp trimming for each data type: ``ChIP`` (which also covers CUT&RUN and CUT&Tag), ``RNA``, ``mC``, ``sRNA`` and ``ATAC``. An adapter set to ``"auto"`` is detected by fastp. Each block can also name an assay (``CUT_RUN``, ``CUT_TAG``, ``PBAT``, ``RAMPAGE``, ...). That entry then applies to that assay's samples, and the others keep their data type's value. For example, CUT&Tag libraries are Tn5-tagmented, so their adapters can differ from ChIP-seq's:

.. code-block:: yaml

   adapter1:
     ChIP: "auto"
     CUT_TAG: "CTGTCTCTTATACACATCT"

ChIP Mapping Parameters
^^^^^^^^^^^^^^^^^^^^^^^

ChIP-seq (including CUT&RUN and CUT&Tag) and ATAC-seq reads are mapped with Bowtie2 by default. Set ``chip_aligner`` / ``atac_aligner`` to ``"chromap"`` (or pass ``--chip-aligner`` / ``--atac-aligner``) for about 10 times faster mapping. Chromap is recommended for single-end data only. On paired-end data, only 11-28% of reads are properly paired with Chromap, against more than 99% with Bowtie2: Chromap maps the two ends independently, and one mate is removed by the MAPQ filter when the read falls in repeats.

The mapping strategy is set via ``chip_mapping_strategy`` in the options file or ``--chip-mapping-strategy`` (``atac_mapping_strategy`` / ``--atac-mapping-strategy`` for ATAC-seq):

- ``default``: standard mapping; only reads that map uniquely (MAPQ 10 or more) are kept.
- ``repeat``: more sensitive mapping that reports up to 100 alignments per read, for repeat-rich regions such as centromeres; reads are still filtered at MAPQ 10. Forces Bowtie2 whatever ``chip_aligner`` says.
- ``repeatall``: as ``repeat``, without the MAPQ filter (forces Bowtie2).
- ``all``: standard mapping without the MAPQ filter, so multi-mapping reads are kept.
- ``custom``: your own Bowtie2 options and minimum MAPQ, set in the options file only (or in the builder), not on the command line. Edit the ``custom`` entry of ``bt2_mapping_strategy``; ChIP-seq and ATAC-seq share it. With chromap, only the minimum MAPQ applies.

  .. code-block:: yaml

     chip_mapping_strategy: "custom"
     bt2_mapping_strategy:
       custom:
         map_pe: "--very-sensitive --maxins 700"  # paired-end reads
         map_se: "--very-sensitive"               # single-end reads
         filter: "-b -h -q 20 -F 256"             # only the number after -q, the minimum MAPQ, is read

The Bowtie2 parameters of each strategy are in ``bt2_mapping_strategy``: ``map_pe`` and ``map_se`` for paired-end and single-end reads, and ``filter``, of which only the number after ``-q``, the minimum MAPQ, is read (none: no MAPQ filter). To change them, use ``custom`` rather than editing the others.

Coverage tracks
^^^^^^^^^^^^^^^

Each sample gets bigwig coverage tracks.

- ``chip_tracks`` and ``atac_tracks`` set the bin size (``binsize``, default 1 bp) and the deeptools ``bamCoverage`` options (``params``). ChIP tracks are CPM-normalised with reads extended to 300 bp by default; ATAC tracks are CPM-normalised.
- ``rna_tracks`` sets, for ``RNAseq`` and ``RAMPAGE`` separately, the library strandedness (``strandedness``: ``reverse``, ``forward`` or ``unstranded``) and whether multi-mapping reads count (``multimap``: ``multiple`` or ``unique``). The defaults are ``reverse`` for RNA-seq (dUTP and TruSeq Stranded kits) and ``forward`` for RAMPAGE. ``file_order`` and ``param_bg`` are internal; leave them as they are.

RNA-seq duplicates
^^^^^^^^^^^^^^^^^^

``rna_deduplicate`` (default ``none``) sets whether duplicate reads are marked in RNA-seq. They are not marked by default: without UMIs, PCR and optical duplicates cannot be told apart from genuine reads of highly expressed genes, so marking them biases quantification. UMI-aware deduplication is not implemented.

- ``none`` (default): no marking.
- ``pe``: marks duplicates of paired-end samples only.
- ``all``: also marks single-end samples.

On the command line: ``--rna-deduplicate pe`` or ``all`` (a bare ``--rna-deduplicate`` is ``pe``), and ``--no-rna-deduplicate`` for ``none``. Marked reads are left out of the coverage tracks and the gene counts. Multi-mapping reads are never marked. Paired-end RAMPAGE is always marked, and single-end RAMPAGE follows this setting.

Gene counts come from featureCounts, run on the final BAM after duplicate marking, so ``rna_deduplicate`` changes the counts that edgeR sees.

.. _ref-peak-calling:

Peak calling
^^^^^^^^^^^^

ChIP peaks are called with MACS2; ``chip_callpeaks.params`` (default ``--keep-dup all --nomodel``, or ``--chip-callpeaks-params``) sets its parameters. Whether peaks are broad or narrow comes from the ``Peak_type`` column of the sample file. The builder warns when a ``Peak_type`` looks unusual for its mark. CUT&RUN and CUT&Tag use peak-shape-aware defaults: epic2 for ``broad`` and SEACR for ``narrow``, with MACS2 as a fallback for either. Choose with ``cut_callpeaks.broad_caller`` (``epic2``, ``seacr``, ``macs2``) and ``cut_callpeaks.narrow_caller`` (``seacr``, ``macs2``), or ``--cut-broad-caller`` / ``--cut-narrow-caller``. ``cut_callpeaks`` also holds the per-caller parameters (``epic2_params``, ``seacr_norm``, ``seacr_threshold``, ``macs2_params_pe``, ``macs2_params_se``). SEACR scales the control to the target by default (``seacr_norm: "norm"``, which SEACR recommends unless the two are already normalised to each other, for example by spike-in); set ``"non"`` to skip that. Earlier versions defaulted to ``"non"``. Changing one caller's settings reruns only that caller's peak calls.

ATAC-seq peaks are called with MACS2 using ``atac_callpeaks.params``. They are narrow peaks unless ``atac_callpeaks.peaktype`` is set to ``broad``, and motif analysis runs on ATAC peaks only when they are narrow. RAMPAGE transcription start sites are called with MACS2 using ``rampage_calltss.params``, always as narrow peaks.

Peaks are checked with pseudo-replicates: each sample's reads (merged replicates, or its one replicate) are split in two random halves, and a peak is kept when both halves find it. ``pseudorep_control`` (or ``--pseudorep-control``) sets the control each half is called against, starting from the control of the sample's own call: for a sample with replicates, its merged control (see :ref:`ChIP-seq <ref-chip-dual-role>`); for a single replicate, the control its row names.

- ``matched`` (default): a random sample of that control with as many reads as the half (a read pair counts once, as MACS2 counts them), or all of it when it has fewer.
- ``halves``: the control split in two, as the sample is.
- ``full``: the whole control, as the ENCODE pipeline does.

For ChIP-seq, CUT&RUN and CUT&Tag, ``chip_fingerprint_plots`` (default ``true``) draws a fingerprint plot, a quality check of how far each sample's signal stands out from its control. Set it to ``false`` to save about 15 minutes per sample on large genomes. ``fingerprint_samples`` sets how many 500-bp bins the plot samples: ``auto`` (default) takes half of the genome's bins, and an integer sets the number (fewer is faster but noisier).

Differential peaks
^^^^^^^^^^^^^^^^^^

Pairs of samples are compared with MAnorm: ChIP pairs that share an IP target and peak type, and every ATAC pair. ``diffpeaks_params`` holds the MAnorm options: ``chip_pe`` and ``chip_se`` for ChIP-seq, CUT&RUN and CUT&Tag, and ``ATAC_pe`` and ``ATAC_se`` for ATAC-seq. The ``_pe`` entry is used when both samples are paired-end, and the ``_se`` entry otherwise. A pair where both samples are paired-end always runs with ``--pe`` (fragment centres). A paired-end and single-end pair is compared as single-end reads (the first mates of the paired-end sample). Each data type gets a summary, ``results/{ChIP,ATAC}/reports/summary_diffpeaks__<analysis_name>__<ref_genome>.txt``, with the peaks higher in each sample and the unbiased peaks for every pair. A pair that MAnorm skipped is listed with the reason.

Motifs
^^^^^^

``motifs`` (default ``true``) turns motif analysis on, and ``motifs_allreps`` (default ``false``) also runs it on every replicate. ``jaspar_db`` is set per genome and ``jaspar_pin_release`` globally (see :ref:`Finding motifs <ref-motifs-usage>`). The ``motif_params`` block sets ``meme-chip``:

- ``meme_nmotifs`` (default 3): motifs MEME looks for. MEME finds them one at a time, so each one adds minutes per peak file.
- ``streme_nmotifs`` (default ``null``, no cap): motifs STREME reports. A value of 0 for either count skips that finder.
- ``min_region_size`` (default 8): regions shorter than this (bp) are dropped, since MEME fails on regions shorter than the motif width. Keep it at least as high as ``min_width``.
- ``min_width`` and ``max_width`` (default 6 and 20): the motif width range, within 3 to 30 (the widths meme-chip takes).

Motif analysis runs on the narrow peaks of ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq samples.

Differential expression
^^^^^^^^^^^^^^^^^^^^^^^

``deg_options`` sets how edgeR calls differentially expressed genes between every pair of sample groups:

.. code-block:: yaml

   deg_options:
     test: "qlf"        # qlf | treat | exact
     fdr: 0.05          # Benjamini-Hochberg adjusted p-value cutoff
     min_log2fc: 1      # minimum |log2 fold change| (1 = 2-fold)
     prior_count: 2     # shrinkage for the fold change on volcano plots

- ``qlf`` (default): quasi-likelihood F-test, then the fold-change cutoff.
- ``treat``: tests against the fold-change cutoff itself, so the FDR already accounts for it. It gives fewer, firmer DEGs.
- ``exact``: the classic ``exactTest``, the method EPICC used before.

A gene is called when its FDR is at most ``fdr`` and its absolute log2 fold change is at least ``min_log2fc``. Each comparison also gets a volcano plot. Its x axis is the log2 fold change shrunk with ``prior_count``; the tables keep the tested fold change. Every test needs replicates: at least one sample group must have two libraries, since edgeR estimates its dispersions from them, and the run stops otherwise.

``srna_deg_options`` takes the same keys for differential sRNA clusters. Any key it leaves out follows ``deg_options``. On the command line (``epicc run``, ``validate`` and ``output``): ``--deg-test``, ``--deg-fdr``, ``--deg-min-log2fc``, and ``--srna-deg-test``, ``--srna-deg-fdr``, ``--srna-deg-min-log2fc``.

.. _ref-srna-processing:

Small RNA processing
^^^^^^^^^^^^^^^^^^^^

**NextFlex v3 libraries.** EPICC assumes by default that sRNA libraries were not made with the NextFlex v3 kit. If yours were, set ``nextflex_v3_deduplication: true``: an extra deduplication and trimming step is required. It removes PCR copies, cuts the 4 random nucleotides from each end of a read, and keeps inserts of at least ``min_read_length`` (sRNA, default 15 nt). That length is the shortest read mapped, with or without NextFlex. With ``trimmed_fastqs: true`` the reads go straight to mapping as given, and the deduplication does not run (a warning says so). The setting applies to all samples. If you have a mix of library preparations, run the pipeline with each kind separately, then rerun with all the samples you want to analyze together.

**Structural RNA depletion.** Structural RNAs are filtered out before the ShortStack analysis, which is recommended for microRNA and small interfering RNA analysis. Their sequences are found automatically in the genome with Infernal and Rfam. ``infernal_threshold`` sets how strict the search is: ``"ga"`` (default, the Rfam gathering threshold), or an E-value such as ``1e-5`` for more aggressive filtering. Only the Rfam classes listed in ``structural_rna_classes.filter`` are depleted. The default is ``[rRNA, tRNA, snRNA]``: rRNAs, tRNAs and all snRNAs, snoRNAs included. miRNA and other Rfam families are kept. Classes in ``structural_rna_classes.keep`` are exempt from ``filter``, and ``keep`` wins when a class is in both. Set ``filter: []`` to turn depletion off.

.. code-block:: yaml

   structural_rna_classes:
     filter: ["rRNA", "tRNA", "snRNA"]
     keep: []

Genomes are annotated with Rfam 15.1, downloaded once into ``genomes/rfam/15.1/`` (``rfam_pin_release: true``). Set it to ``false`` (or pass ``--no-rfam-pin-release``) for the current Rfam release, read from Rfam at each start and recorded in ``results/.epicc/rfam_release.json`` (never older than 15.1; while another run is going in the same EPICC folder, the recorded release is used and nothing is queried). A new release reruns the Rfam scan of every genome depleted against Rfam, then the depletion and ShortStack of its sRNA samples. Each release's files are kept in ``genomes/structural_RNAs/<GENOME>/rfam_<release>/``, so going back to a release reuses them. Files from before the release was pinned are no longer used and can be deleted: ``Rfam.cm*``, ``Rfam.clanin`` and ``family.txt.gz`` directly under ``genomes/rfam/`` (about 1 GB), the files directly under ``genomes/structural_RNAs/<GENOME>/``, and the ``genomes/structural_RNAs/<GENOME>_bt2_index/`` folders.

A genome where no structural RNA is found (or where ``structural_rna_classes`` keeps none) is not depleted: its sRNA reads go to ShortStack as they are, and the log warns about it.

To supply your own file of structural RNAs instead, set ``structural_rna_fafile`` for the genome; it is used as given. See :ref:`How to create your own Rfam library <ref-help-structural-rna>`. A pre-built file for Maize is available in the ``data/`` folder.

**ShortStack.** ``shortstack_params`` holds the ShortStack options.

- By default, ShortStack only identifies microRNAs *de novo* (``shortstack_dn_mirna: true``, ShortStack's ``--dn_mirna``). To also annotate known microRNAs, download the FASTA file from `miRbase <https://www.mirbase.org>`__, filter it for your species, and add ``--known_miRNAs <path/to/known_miRNA_file.fa>`` to ``shortstack_params``.
- ``--dicermin`` and ``--dicermax`` (ShortStack's 21 and 24 when absent) set the Dicer size range of every ShortStack run, and the size classes of the sRNA UpSet plots.
- ``--mincov`` (ShortStack's default 1 read per million) sets the minimum coverage of a cluster. ShortStack 4.1.2 rounds that cutoff down to 0 reads for a library under 500,000 reads, which makes each chromosome one cluster; for such a library EPICC raises ``--mincov`` to 1,000,000 divided by the library's read count, a cutoff of one read.
- Each library's ShortStack output (the miRNA calls in ``MIRNAs/``, ``Results.gff3``, the strucVis plots) is in ``results/sRNA/mapped/<Sample_ID>__<ref_genome>/shortstack/``. Its files are named after the sample's UID rather than its name.

**Read sizes for tracks and heatmaps.** One bigwig track is made for each read size from ``srna_min_size`` to ``srna_max_size`` (default 21 to 24 nt), and ``srna_heatmap_sizes`` (default ``[21, 22, 24]``) picks the sizes drawn as heatmap columns. The run stops at startup if any of these rules fails:

- ``srna_max_size`` must be at least ``srna_min_size``.
- ``srna_min_size`` must be at least the sRNA ``min_read_length`` (unless ``trimmed_fastqs`` is true, when it can go down to 1 nt).
- Each heatmap size must lie within the track sizes and be listed once.

Mapping reads shorter than 15 nt is not advisable: they align to too many places in the genome.

Methylation mapping
^^^^^^^^^^^^^^^^^^^

Bisulfite and EM-seq reads are mapped with Bismark. ``mC_mapping`` holds its options for each assay (``WGBS``, ``WGBS_nd``, ``PBAT`` and ``EMseq``): ``map_pe`` and ``map_se`` for the alignment, and ``process_pe`` and ``process_se`` for the methylation extraction. The library type is set by the ``Assay`` column, not here: ``WGBS_nd`` maps with ``--non_directional`` and ``PBAT`` with ``--pbat``. Lower ``--buffer_size`` (16G by default) if your jobs have less memory. For the Pico or EM-seq kits, also set ``trim_front.mC`` to 10 (see `Trimming`_).

dmC (long-read) samples are set by ``dmc_methylation``:

- ``alignment.preset`` (default ``lr:hqae``): the minimap2 preset used to align modBAM files. Use ``map-ont`` for standard Oxford Nanopore reads, or ``map-hifi`` for PacBio HiFi.
- ``pileup.combine_mods`` (default ``true``): counts 5mC and 5hmC together as total methylation, as bisulfite sequencing does. ``false`` counts 5mC only.

``pca_bs`` and ``pca_step`` (default 1000 and 10000 bp) set the bin size and the step between bins of the PCA plots.

DMRs parameters
^^^^^^^^^^^^^^^

DNA methylation data is analyzed per context. The active contexts are controlled by ``methylation_contexts`` (default: ``["CG", "CHG", "CHH"]``, or ``--methylation-contexts CG,CHG,CHH``). This option gates per-context bigwigs, DMR calls, and PCA plots.

For animal genomes where non-CpG methylation is negligible, set:

.. code-block:: yaml

   methylation_contexts: ["CG"]

to skip empty CHG/CHH outputs. Subcontexts (CAG, CAA, etc.) are not yet supported.

Two DMR callers are available, selected with ``dmr_caller`` (or ``--dmr-caller``). The choice applies to every methylation sample, dmC included, since dmC calls go through the same CX report as Bismark's:

- ``metilene`` (default): C++ binary segmentation, multi-threaded and significantly faster than DMRcaller on high-coverage replicate data.
- ``dmrcaller``: R/Bioconductor `DMRcaller <https://www.bioconductor.org/packages/release/bioc/html/DMRcaller.html>`__ (DOI: 10.18129/B9.bioc.DMRcaller), using ``computeDMRsReplicates`` with beta regression and replicate variance. Slower on real data; use it when you want the beta-regression model. Pair-context jobs run serially (one chromosome at a time), so high-coverage multi-replicate pairs can take 1-4 hours.

``methylation_contexts`` covers every mC assay, dmC included. Most Oxford Nanopore basecalling models (Dorado's ``5mCG_5hmCG``) call CpG only. A dmC sample with no call in a listed context stops at the bedMethyl conversion, and the message names the setting. Either list only the contexts the calls cover (``["CG"]``), or call the reads with an all-context model (Dorado's ``5mC_5hmC``).

Thresholds are set in the ``dmr_thresholds:`` block. Defaults are tuned for Arabidopsis leaves (`Catoni et al. 2018 <https://doi.org/10.1093/nar/gky602>`__); methylation varies widely across species and tissues (e.g. maize CHH is very low; pollen differs from leaf), so adjust as needed. Omit a key to use its default.

.. code-block:: yaml

   dmr_thresholds:
     min_diff:       {CG: 0.3, CHG: 0.2, CHH: 0.1}  # min mean methylation difference
     sigma_n:        3.0    # multiplier for min_diff: "auto"
     min_cytosines:  5      # min CpG/cytosine count per DMR window (both callers)
     q_value:        0.01   # FDR q-value cutoff (both callers)
     min_size:       50     # min DMR length in bp (both callers)
     bin_size:       200    # DMRcaller: window size (bp)
     min_gap:        200    # DMRcaller: min gap between DMRs (bp)
     min_reads:      3      # DMRcaller: min reads per cytosine
     maxdist:        300    # metilene: max distance between CpGs in a segment, nt (-M)
     valley:         {CG: 0.7, CHG: 0.7, CHH: 0.3}  # metilene: valley filter (-v)
     maxseg:         {CG: -1, CHG: -1, CHH: 10000}  # metilene: max segment cap in CpGs (-G; -1 = no cap)

``min_diff``, ``min_cytosines``, ``q_value`` and ``min_size`` apply to both callers; ``bin_size``, ``min_gap`` and ``min_reads`` are DMRcaller-only, and ``maxdist``, ``valley`` and ``maxseg`` are metilene-only. Each caller ignores the other's keys. ``q_value`` is applied to DMRcaller's BH-adjusted p-value and to metilene's q-value column. For metilene, ``min_size`` is applied after calling as ``(end - start) >= min_size``.

To estimate ``min_diff`` from the data instead, set ``min_diff: "auto"`` (string). For each comparison pair and context, a calibration step first computes ``sigma_n`` x σ, where σ is the standard deviation of the per-position between-group methylation difference. The threshold scales with baseline methylation (CG is highly methylated, so a higher threshold; CHH is near zero, so a lower one) and is floored at 0.05. Tune ``sigma_n`` (default 3.0) to tighten or relax sensitivity. ``auto`` is recommended outside Arabidopsis leaf tissue.

Each threshold has a command-line override:

.. code-block:: bash

   epicc run --samples my_samples.tsv --dmr-caller metilene \
     --dmr-min-diff CG=0.3,CHG=0.2,CHH=0.1 --dmr-min-cytosines 5 --dmr-q-value 0.01

``--dmr-min-diff`` accepts ``auto``, a single value applied to all contexts (e.g. ``0.2``), or per-context values. ``--dmr-sigma-n`` sets ``sigma_n``.

A custom parameter sweep mode is available. Toggle ``custom_script_dmrs: true`` in the options file to use it (``workflow/scripts/R_call_DMRs_custom.R``; slower and more resource intensive).

.. _ref-target-files:

Target files
^^^^^^^^^^^^

Some analyses run on a list of regions or genes of your choice. ``epicc output`` makes them from the file and label set here, or from ``--input-file`` and ``--plot-label`` when given (see :doc:`usage`). Each ``*_label`` becomes part of the output file names.

- ``rnaseq_target_file`` and ``rnaseq_target_file_label``: genes for the expression plots and GO analysis. A tab-delimited file whose first column holds gene IDs, as in the GFF, and an optional second column holds labels. ``rnaseq_background_file`` is the GO background (``default``: all genes).
- ``motif_target_file``, ``motif_target_file_label`` and ``motif_ref_genome``: a BED file of regions for motif analysis, and the genome it refers to.
- ``srna_target_file`` and ``srna_target_file_label``: regions for the sRNA cluster analysis (tab-delimited, BED or GFF3), used as the ShortStack loci file.
- ``heatmap_target_file`` and ``heatmap_target_file_label``: a BED file of regions for heatmaps and metaplots. A list of files makes each one a region group of the same plot, and ``heatmap_target_labels`` names the groups.
- ``browser_target_file`` and ``browser_target_file_label``: a BED file of regions for browser shots, one page per region.

Plotting options
----------------

These options change only the plots: nothing upstream is recomputed when they change. Which heatmaps and metaplots a full run draws is set by ``plot_heatmaps`` and ``plot_profiles``, and the UpSet plots by the ``upset_*`` options (see `Main output options`_). ``plot_allreps`` draws every replicate instead of the merged samples.

.. _ref-heatmap-options:

Heatmaps and metaplots
^^^^^^^^^^^^^^^^^^^^^^

- ``heatmaps_scales`` (default ``type``): which heatmap columns share a colour range, and which profiles share a y axis. ``type`` gives each mark its own range (each ChIP mark, ATAC, RNA-seq, RAMPAGE, each sRNA size, each mC context), from the 10th to the 90th percentile of its columns; ``sample`` gives each sample its own range, the same way. ``shared`` gives every column one range, set the same way as deeptools (from the 1st to the 98th percentile of its values); ``default`` gives each data type one range (all ChIP marks together), using deeptools calculations.
- ``heatmaps_sort_options`` (default ``mean``): regions are sorted by their ``mean`` or ``median`` signal, highest first, or kept in the order of the regions file with ``no``.
- ``profiles_scale`` (default ``mean``): profile curves average the regions with their ``mean`` or ``median``.
- ``stranded_heatmaps`` (default ``true``): stranded data (RNA-seq, sRNA) contribute the track of the region's own strand.
- ``heatmaps``: the deeptools ``computeMatrix`` settings for each kind of matrix (``regions``, ``tss``, ``tes``). ``before`` and ``after`` are the bp drawn on each side, ``middle`` the length scaled regions are stretched to (``-m 5000``), and ``bs`` the bin size. ``base`` holds the other ``computeMatrix`` options; ``base_mc`` and ``bs_mc`` are their mC versions.
- ``heat_mcg``, ``heat_mchg`` and ``heat_mchh`` (default 100, 60 and 40): the top of the colour scale, in % methylation, of the mC heatmap columns.

Browsers
^^^^^^^^

- ``browser_TE_file`` (default ``true``): draws the genome's TE annotation as a track under the genes.
- ``browser_extra_tracks`` (default none): extra BED files drawn as annotation rows under the TE track, such as peaks or DMRs. Each entry is a path, or ``{file, label, color}``.
- ``browser_scales`` (default ``sample``): each track on its own y axis, or ``type`` for one axis per kind of signal.
- ``fixed_mc_scales`` (default ``true``): mC tracks use a fixed y axis, up to ``fixed_mcg``, ``fixed_mchg`` and ``fixed_mchh`` (default 100, 80 and 60 %).
- ``chromosome_bs`` (default 50000): the bin size, in bp, of whole-chromosome browser plots.

.. code-block:: yaml

   browser_extra_tracks:
     - "data/peaks.bed"
     - {file: "data/dmrs.bed.gz", label: "DMRs", color: "#B2182B"}

.. _ref-plot-appearance:

Plot appearance
^^^^^^^^^^^^^^^

These settings apply to heatmaps, metaplots and browsers, in a full run and in ``epicc output``. They change only the plots: nothing is recomputed.

**Colours.** The defaults are ``seismic`` for the non-mC data types (RAMPAGE included) and ``Oranges`` for mC. Continuous tracks are smoothed (``bilinear``) and mC is drawn as blocks (``nearest``). Change them per data type, or per mark, with ``plot_theme_overrides`` in the options file (``heatmap_colors``, ``heatmap_interpolation``, ``heatmap_missing_color``). A mark's entry (an IP target such as ``H3K9me2``, ``RAMPAGE``, ``sRNA_24nt``) wins over its data type's. RNA-seq and RAMPAGE are data types of their own, named as their marks (``RNAseq``, ``RAMPAGE``, like ``ATAC``), so changing one leaves the other as it is. The old keys ``RNA`` and ``RNA_RAMPAGE`` stop the run, naming the new ones. A list whose colours are all white or nearly so is refused. For one run:

.. code-block:: bash

   epicc output --plot-type heatmap ... \
     --heatmap-colors H3K9me2=Reds,H3K27me3=Blues,RNAseq=white:darkgreen

An entry is a matplotlib colour-map name or colours joined by ``:``. An entry that names no data type or mark of the run gets a warning at startup. The ``plot_theme`` option picks a built-in look (``default`` or ``presentation``, which has larger text and heavier lines); ``plot_theme_overrides`` replaces single keys, and an unknown key is an error.

**Browser colours.** Each mark gets its own line colour, taken in turn from a palette (``Set2_Dark2``: Set2, then Dark2, 16 colours), and keeps that colour in every browser of the run. The fills are lighter shades of the line. Genes are grey with a black outline, TEs light green, and the track titles keep the sample colours. To change them, set ``browser_colors`` in the options file:

.. code-block:: yaml

   browser_colors:
     default: tab10                    # another palette (tab10, Set1, Paired, ...) or a list of colours
     H3K9me2: darkred                  # one colour: the line; the fills are made lighter from it
     RNAseq: {fill: steelblue}         # only the fill; the line keeps its palette colour
     mCHH: {line: "#d95f02", fill_below: grey80}   # quote a hex colour
     ChIP: navy                        # a data type: every ChIP mark without its own entry, all drawn alike
     genes: {line: black, fill: grey80}
     TEs: darkolivegreen3              # one colour for genes or TEs: the fill

A key is a mark (an IP target such as ``H3K9me2``, ``ATAC``, ``RNAseq``, ``RAMPAGE``, ``sRNA_24nt``, ``mCG``, ...), a data type (``ChIP``, ``sRNA``, ``mC``), ``genes``, ``TEs`` or ``default``; a mark's entry replaces its data type's. A data track takes ``line``, ``fill`` (above the baseline) and ``fill_below`` (fold-change dips, the minus strand of RNA and sRNA); genes and TEs take ``line`` and ``fill``. Colours are hex or R colour names (``darkgreen``, ``grey60``). A misspelt colour, or a track too light to see on white (a near-white line with no fill that shows), stops the run at startup. The palettes are matplotlib's qualitative ones; their colours too light to see on white (Set1's yellow, some of Set3, Paired, Accent, Pastel1 and Pastel2) are skipped, with a warning at startup, and a list of colours with one is refused. Only the browsers are redrawn when colours change. For one run, ``--browser-colors`` sets the same entries, fields given by position as ``LINE:FILL:FILL_BELOW`` (an empty one left as it is); the fields it gives replace those of the options file:

.. code-block:: bash

   epicc output --plot-type browser ... \
     --browser-colors default=tab10,H3K9me2=darkred,RNAseq=:steelblue,genes=black:grey80

In the builder, the "Plotting Options" section has a "Browser colors" block: the palette, genes and TEs, then, folded, a row per data type and per mark of the sample file, each with a drawing of the track. Two buttons, ``Push to browser colors`` and ``Push to heatmap colors``, copy colours between the heatmap and browser blocks: a heatmap's top colour (or the first one below it that shows) becomes a browser line, and a browser line (or its fill) a ``white:<colour>`` heatmap ramp.

**Column order.** By default, heatmap and profile columns and browser tracks are grouped by mark (all samples of one ChIP mark, then ATAC, RNA, sRNA and mC), with samples in alphabetical order. ``plot_order`` in the options file changes that:

.. code-block:: yaml

   plot_order:
     group_by: "sample"      # mark (default) | sample
     samples: {genotype: [WT, met1, ddm1], tissue: [leaf, root]}
     marks: [H3K9me2, ATAC, RNAseq, mC]

- ``group_by: sample`` puts every mark of one sample (its ``Levels``) side by side.
- ``samples`` is ``alphabetical`` (default), ``sheet`` (the order of the sample sheet), or a list of levels per factor, first factor first. Levels you leave out come last, alphabetically.
- ``marks`` is ``default``, ``sheet``, or a list of marks or families (``ChIP``, ``RNA``, ``sRNA``, ``mC``). Marks you leave out follow in the default order, and marks no sample has are ignored.

For one run: ``--plot-group-by sample --sample-order genotype=WT:met1 --mark-order H3K9me2,mC``. Quote levels that YAML would read as numbers or booleans (``"01"``, ``"yes"``).

**Colours of samples.** A sample keeps one colour in every plot of a run (up to 20 levels per genome; past that, each plot is coloured on its own). With ``plot_allreps: true``, a genome of up to 10 samples gives each sample its own hue and each replicate a shade of it. Otherwise replicates share their sample's colour and are told apart by dash pattern.

**Labels.** Sample labels on combined plots show only what tells the samples of that plot apart: each ``Levels`` value, the mark, the assay and, when replicates are plotted separately, the replicate. A part that is the same for every plotted sample is left off. Two samples that still match get their ``Sample_ID`` appended. A plot of one sample is labelled by its full ``Levels``. Changing labels reruns only the plots.

The builder has the same settings in its plotting section, including a preview of the column order.


.. _ref-resources-profiles:

Resources and Profiles
======================

Summary
-------

Resources are pre-defined based on conservative values for optimal time/resource requirements. Review and adjust them to your system before running:

- Rule-specific resource requirements: in ``profiles/default/config.yaml`` (the workflow profile, passed automatically; override with ``epicc run --workflow-profile DIR``)
- Cluster execution settings: in the profile for your scheduler (e.g. ``profiles/slurm/config.yaml`` for SLURM)

Rule-specific resource requirements
------------------------------------

Each rule is bound to a resource tier in the ``set-resources:`` block of ``profiles/default/config.yaml``, with thread counts under ``set-threads:``. A tier defines memory (in MB) and a runtime, for example:

.. code-block:: yaml

   low_resources: &low
     mem_mb: 1000
     runtime: "1h"

   heavy_resources: &heavy
     mem_mb: 16000
     runtime: "8h"

   max_resources: &max
     mem_mb: 32000
     runtime: "2d"

Cluster profiles override these values: ``set-resources:`` and ``set-threads:`` in a cluster profile take precedence over the workflow profile, so site-specific tuning is additive.

Some jobs size their work from the memory they are given. The ChIP-seq and ATAC-seq alignment job (``align_chip``) sorts with what its ``mem_mb`` leaves after the aligner; when that is too little, its log warns and names the ``mem_mb`` to give it. A local run caps every job's ``mem_mb`` at the machine's memory (see :ref:`epicc run <ref-running-pipeline>`).

Profiles
--------

The following profiles are included under ``profiles/``:

- ``default/`` — workflow-level per-rule resource and thread defaults (used automatically)
- ``slurm/`` — SLURM cluster (sbatch) template
- ``uge/`` — UGE/SGE cluster (qsub) template

Pass the cluster profile via ``epicc run --profile profiles/slurm``. If ``--profile`` and ``--cores`` are both omitted, ``epicc`` uses ``profiles/slurm`` when ``sbatch`` is available and otherwise runs locally on half of the available cores. If both are given, ``--profile`` is used and ``--cores`` is ignored.

To keep a site profile outside the repository (the usual choice for conda-installed copies, and for sharing one profile across projects), install a template with ``epicc init-profile``:

.. code-block:: bash

   epicc init-profile slurm my-cluster    # SLURM
   epicc init-profile uge my-cluster      # UGE/SGE

This copies the template to ``~/.config/snakemake/my-cluster/config.yaml``. The lines marked ``EDIT:`` are commented out: uncomment and fill in the ones your cluster needs (the SLURM account, if your cluster requires one), adjust per-rule resources if needed, and run with ``--profile my-cluster``. Use ``--force`` to overwrite an existing profile. A placeholder left in a commented line does nothing; ``epicc`` only stops, before submitting anything, if you uncomment a line without replacing its ``<your-...>`` value.

The shipped SLURM profile sets:

- ``jobs: 16`` — number of concurrent cluster jobs
- ``retries: 1`` — absorbs transient SLURM control-plane glitches and rare port collisions in the pooled-fallback DMR path. Keep ``retries`` at 1 or higher in site profiles derived from it.
- ``slurm-requeue: true`` — leaves node failures and preemption to SLURM's requeue, so the plugin keeps tracking the job under its original ID. Without it, on a cluster with ``JobRequeue=1``, a ``NODE_FAIL`` is reported as a failure and ``retries`` submits a second copy while SLURM's requeued one runs; the two overwrite each other's outputs. Do not use ``slurm-no-requeue``: a preempted job is then cancelled and the plugin waits on it indefinitely.
- ``default-resources: runtime="1h"`` — fallback wall time (60 minutes) for a rule that does not declare its own. Rules override it with their own ``runtime``; raise it, or add per-rule overrides under ``set-resources``, if your cluster has tighter limits or longer jobs.

Memory units are in MB. If you need a Quality-of-Service (QoS) setting or other site-specific sbatch flags for specific rules, add ``slurm_extra: "'--qos=<your_qos>'"`` under the relevant rule in ``set-resources:`` within the profile.

Run ``epicc run`` from a login or development node, not from inside an ``sbatch`` job. Under an allocation, ``snakemake-executor-plugin-slurm`` deletes every ``SLURM_*`` environment variable, including ``SLURM_CONF``, and on clusters where that variable is the only route to ``slurm.conf`` every submitted job then fails with ``srun: fatal: Could not establish a configuration source``. If submitting from within a job is unavoidable, restore the path with ``precommand: 'export SLURM_CONF=/path/to/slurm.conf'`` in the profile. A second, independent cause is ``snakemake-executor-plugin-slurm-jobstep`` 0.6.1, which strips ``SLURM_CONF`` inside the job wherever the run was launched. 0.6.2 fixes it, and ``config/epicc-env.txt`` excludes 0.6.1. If ``conda list -n epicc jobstep`` shows 0.6.1, update the plugin:

.. code-block:: bash

   conda install -n epicc 'snakemake-executor-plugin-slurm-jobstep>=0.6.2'

If conda environment creation fails inside allocations on your cluster, build the environments first from the login node (see :ref:`Installing the software before a run <ref-build-envs>`) and then launch from the login node as well.

For schedulers not covered by the included profiles, copy the closest existing profile, adapt it for your site, and install the corresponding Snakemake executor plugin (see `executor plugin catalog <https://snakemake.github.io/snakemake-plugin-catalog/index.html>`__).

Temporary files are routed to the project filesystem by default; see :ref:`Temporary files <ref-tmpdir-routing>`.


In-line customization
======================

.. _ref-named-overrides:

Commonly tuned options have named ``epicc run`` / ``epicc validate`` flags that override the options file: ``--chip-aligner``, ``--atac-aligner``, ``--chip-mapping-strategy``, ``--atac-mapping-strategy``, ``--[no-]full-analysis``, ``--[no-]te-analysis``, ``--[no-]go``, ``--rna-deduplicate``, ``--methylation-contexts``, ``--dmr-caller``, ``--dmr-min-diff``, ``--dmr-min-cytosines``, ``--dmr-q-value``, ``--dmr-sigma-n``, ``--chip-callpeaks-params``, ``--cut-broad-caller``, ``--cut-narrow-caller``, ``--pseudorep-control``, ``--force-bam-realign``, ``--rfam-pin-release``, ``--analysis-name``, ``--ref-genome``, ``--te-file``, ``--deg-test``, ``--deg-fdr``, ``--deg-min-log2fc``, the ``--srna-deg-*`` equivalents, ``--heatmaps``, ``--profiles`` and ``--jaspar-db``. Nested settings (``dmr_thresholds.*``, ``chip_callpeaks.params``, ``cut_callpeaks.*``) are applied through a temporary merged options file, so sibling keys not given on the command line keep the values from the options file.

Any other configuration option can be overridden by passing it after ``--`` to ``epicc run``, using Snakemake's ``--config`` flag:

.. code-block:: bash

   epicc run --samples my_samples.tsv -- --config chip_mapping_strategy="repeatall"


.. _ref-full-options:

Full list of options
====================

This list follows ``config/epicc-options.yaml``, section by section. Each option gives its default, what it does, and where to set it in the :ref:`EPICC builder <ref-epicc-builder>`. Builder locations read as tier › section › field, with the tier and section names the "Options" page shows. **YAML only** means the builder has no field for the option: add it to your options file by hand. The builder keeps such options when it imports a file, and exports them unchanged.

Nested options are written with dots: ``deg_options.fdr`` is the ``fdr`` key of the ``deg_options`` block. ``<GENOME>`` stands for a genome name under ``genomes:``, and ``<TYPE>`` for a data type (``ChIP``, ``RNA``, ``mC``, ``sRNA``, ``ATAC``).

Run and sample file
--------------------

``repo_folder``
   Default: auto-detected. The folder that holds EPICC itself. Set it only if a run cannot find EPICC's own files.

   **Builder:** Optional › Folders › EPICC folder

``analysis_name``
   Default: ``"epicc"``. The label of combined output files (matrices, plots, reports). See `Analysis name`_.

   **Builder:** Required › Analysis name

``sample_file``
   Default: none. The path to the sample file. ``--samples`` takes precedence. See `Sample file path`_.

   **Builder:** Required › Sample file path

``only_genome``
   Default: not set (all genomes). Analyze only the samples mapped to this genome. Same as ``--ref-genome``.

   **Builder:** Optional › Input Options › Analyze one genome only

``output_dir``
   Default: ``results``. Not in ``config/epicc-options.yaml``. Where EPICC writes its results. Same as ``--output-dir``. See `Output folders`_.

   **Builder:** Optional › Folders › Results folder

``genome_dir``
   Default: ``genomes``. Not in ``config/epicc-options.yaml``. Where EPICC prepares reference files and indices. Same as ``--genome-dir``.

   **Builder:** Optional › Folders › Genomes folder

Reference genomes
-----------------

All genome fields are set on the builder's "Reference Genomes" page, one block per genome. Fields marked "Optional files" are in its folded block "Optional files, Gene Ontology, motifs & methylation QC". See `Reference genome files`_.

``genomes.<GENOME>.genus`` and ``genomes.<GENOME>.species``
   Default: none. The genus and species, used to name the GO database and to look up the taxonomy.

   **Builder:** Reference Genomes › Genus, and Species (specific epithet)

``genomes.<GENOME>.fasta_file``
   Default: none (required). The genome sequence: a local path or a URL, gzipped or not.

   **Builder:** Reference Genomes › FASTA file

``genomes.<GENOME>.gff_file``
   Default: none (required). The gene annotation in GFF3.

   **Builder:** Reference Genomes › GFF file

``genomes.<GENOME>.gtf_file``
   Default: derived from the GFF. A GTF annotation to use instead of the one derived from the GFF.

   **Builder:** Reference Genomes › GTF file

``genomes.<GENOME>.te_file``
   Default: none. The TE annotation, in BED or GFF3. Needed for ``te_analysis`` and the browsers' TE track.

   **Builder:** Reference Genomes › Optional files › TE bed file

``genomes.<GENOME>.alt_te_file``
   Default: none. A TE annotation used for one run in place of ``te_file``, usually set by ``--te-file``.

   **Builder:** YAML only

``genomes.<GENOME>.gaf_file`` and ``genomes.<GENOME>.gene_info_file``
   Default: none. The two files the GO database is built from. Needed only with ``GO: true``.

   **Builder:** Reference Genomes › Optional files › GAF file (Gene Ontology), and Gene info file (Gene Ontology)

``genomes.<GENOME>.structural_rna_fafile``
   Default: derived with Infernal and Rfam. A FASTA file of structural RNAs to deplete from sRNA reads, used as given.

   **Builder:** Reference Genomes › Optional files › Structural RNA FASTA

``genomes.<GENOME>.ncbi_taxid``
   Default: looked up from the genus and species. The NCBI taxonomy ID.

   **Builder:** Reference Genomes › Optional files › NCBI TaxId

``genomes.<GENOME>.star_index``
   Default: computed from the FASTA. Extra options for building the STAR index, such as ``--genomeSAindexNbases 12``.

   **Builder:** Reference Genomes › STAR index options

``genomes.<GENOME>.genomesize``
   Default: computed from the FASTA (bases that are not N). The effective genome size given to MACS2.

   **Builder:** Reference Genomes › Genome size (bp)

``genomes.<GENOME>.jaspar_db``
   Default: ``auto``. The JASPAR motif database: ``auto``, a JASPAR group, ``all``, a URL or a local MEME file. See :ref:`Finding motifs <ref-motifs-usage>`.

   **Builder:** Reference Genomes › Optional files › JASPAR motif database

``genomes.<GENOME>.conversion_control_chroms``
   Default: ``[Pt, ChrC, chrC]``. Chromosomes with unmethylated cytosines, whose methylation is the false-positive rate of the mC mapping stats. ``[]`` for none.

   **Builder:** Reference Genomes › Optional files › Conversion-control chromosomes

Analyses run
------------

``full_analysis``
   Default: ``true``. ``false`` stops after mapping and coverage tracks. See `Main output options`_.

   **Builder:** Optional › Output Options › Complete analysis

``te_analysis``
   Default: ``false``. Also draws heatmaps and metaplots over the TE annotation. See `Main output options`_.

   **Builder:** Optional › Output Options › Analysis on transposable elements

``plot_heatmaps`` and ``plot_profiles``
   Default: ``["regions", "tss", "tes"]``. The heatmaps and metaplots a full run draws; ``[]`` for none.

   **Builder:** Optional › Plotting Options › Heatmaps drawn, and Profiles drawn

``GO``
   Default: ``false``. Runs the Gene Ontology analysis. Needs ``gaf_file`` and ``gene_info_file`` for the genome. See `Main output options`_.

   **Builder:** Optional › Output Options › Gene Ontology analysis

Input options
-------------

``trimmed_fastqs``
   Default: ``false``. The FASTQ files are already trimmed. See `Intermediate input formats`_.

   **Builder:** Optional › Input Options › Trimmed FASTQs already available?

``force_bam_realign``
   Default: ``false``. BAM samples new to the output directory start from their reads instead of using their alignment as it is. Same as ``--force-bam-realign``. See `BAM inputs`_.

   **Builder:** Optional › Input Options › Re-align BAM inputs from scratch?

Intermediate file retention
---------------------------

``keep_intermediates``
   Default: ``"standard"``. Which intermediate files are kept: ``standard``, ``none``, ``all`` or ``custom``. See `Main output options`_.

   **Builder:** Optional › Output Options › Keep intermediate files

``keep_trimmed_fastqs``
   Default: ``false``. Only with ``keep_intermediates: custom``. Keeps the trimmed reads (and the sRNA deduplicated and depleted reads).

   **Builder:** Optional › Output Options › Keep trimmed FASTQs (shown with custom)

``keep_final_bams``
   Default: ``true``. Only with ``custom``. Keeps the final BAM of each replicate.

   **Builder:** Optional › Output Options › Keep final BAMs (shown with custom)

``keep_merged_bams``
   Default: ``false``. Only with ``custom``. Keeps the merged-replicate BAMs.

   **Builder:** Optional › Output Options › Keep merged BAMs (shown with custom)

``keep_shifted_bams``
   Default: ``false``. Only with ``custom``. Keeps the ATAC Tn5-shifted BAMs.

   **Builder:** Optional › Output Options › Keep shifted BAMs (shown with custom)

``keep_cx_reports``
   Default: ``true``. Only with ``custom``. Keeps the CX methylation report of each replicate.

   **Builder:** Optional › Output Options › Keep CX reports (shown with custom)

``keep_dmc_intermediates``
   Default: ``false``. Only with ``custom``. Links the dmC aligned modBAMs and pileups into ``results/mC/dmc/``.

   **Builder:** Optional › Output Options › Keep dmC intermediates (shown with custom)

``keep_dmc_inputs``
   Default: ``false``. Keeps the dmC input files (modBAM or bedMethyl) EPICC downloaded, whatever ``keep_intermediates`` says. Your own local files are never deleted.

   **Builder:** Optional › Output Options › Keep downloaded dmC inputs

TMPDIR routing
--------------

``use_node_tmpdir``
   Default: ``false``. ``false`` puts temporary files in the results folder; ``true`` puts each job's temporary folder under the TMPDIR the job inherits. See :ref:`Temporary files <ref-tmpdir-routing>`.

   **Builder:** Optional › Folders › Use the cluster's own temporary folder

Sample registration
-------------------

``sample_registration``
   Default: ``"on"``. How inputs are registered at startup: ``on``, ``offline`` or ``off``. See :ref:`Sample registration <ref-sample-registration>`.

   **Builder:** Optional › Advanced Caching Options › Check new inputs online

``uid_prefix_length``
   Default: ``8`` (6 to 52). The length of the sample UIDs. Raise it only if registration reports two samples sharing a UID; the next run renames the cache folders, so nothing is redone.

   **Builder:** Optional › Advanced Caching Options › Sample UID length

``hash_local_inputs``
   Default: ``true``. Keys local input files on their content, so a moved or copied file keeps its UID. ``false`` keys them on their path and size, which gives other UIDs. Same as ``--[no-]hash-local-inputs``.

   **Builder:** Optional › Advanced Caching Options › Recognize local files by their content

Read trimming
-------------

Each of these blocks has one entry per data type, and may add an entry for one assay (see `Trimming`_). In the builder, each data type's values are in its "Advanced Options" section: "ChIP-seq / CUT&RUN / CUT&Tag", "ATAC-seq", "RNA-seq", "mC (Methylation)" or "sRNA". The ChIP-seq section also has CUT&RUN and CUT&Tag entries. RNAseq and RAMPAGE entries are in the RNA-seq section, and those of each mC assay in its folded "Trimming and mapping" block. A field left blank takes the data type's value.

``quality_threshold.<TYPE>``
   Default: ``10`` for every type. The Phred score for 3' quality trimming.

   **Builder:** Optional › <type> Advanced Options › Quality threshold

``min_read_length.<TYPE>``
   Default: ``20``; ``15`` for sRNA. The minimum read length after trimming.

   **Builder:** Optional › <type> Advanced Options › Min read length

``trim_front.<TYPE>``
   Default: ``0``. Bases cut from the start of each read (e.g. 10 for mC with the Pico kit).

   **Builder:** Optional › <type> Advanced Options › Trim front (bp)

``adapter1.<TYPE>`` and ``adapter2.<TYPE>``
   Default: ``"auto"``; NextFlex adapters for sRNA, Nextera adapters for ATAC. The adapter sequences; ``auto`` lets fastp detect them.

   **Builder:** Optional › <type> Advanced Options › Adapter 1, and Adapter 2

ChIP-seq and ATAC-seq mapping
-----------------------------

``chip_fingerprint_plots``
   Default: ``true``. Draws fingerprint plots, a quality check of ChIP enrichment. See `Peak calling`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Fingerprint plots

``fingerprint_samples``
   Default: ``"auto"``. The number of 500-bp bins the fingerprint plots sample, or ``auto`` for half the genome's bins.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Fingerprint samples (auto or integer)

``chip_aligner`` and ``atac_aligner``
   Default: ``"bowtie2"``. ``bowtie2`` or ``chromap``. See `ChIP Mapping Parameters`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Aligner, and ATAC-seq Advanced Options › Aligner

``chip_mapping_strategy`` and ``atac_mapping_strategy``
   Default: ``"default"``. ``default``, ``repeat``, ``repeatall``, ``all`` or ``custom``. See `ChIP Mapping Parameters`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Mapping strategy, and ATAC-seq Advanced Options › Mapping strategy

``bt2_mapping_strategy.custom.map_pe``, ``.map_se`` and ``.filter``
   Default: those of ``default``. The ``custom`` mapping strategy: its Bowtie2 options for paired-end and single-end reads, and its minimum MAPQ, the number after ``-q`` in ``filter``. The four other strategies are in the same block, and are best left as they are. See `ChIP Mapping Parameters`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Custom strategy, Bowtie2 options, and minimum MAPQ (shown when the mapping strategy is ``custom``); the same fields in ATAC-seq Advanced Options. The four other strategies are YAML only.

``chromap_extra_flags``
   Default: none. Extra options for chromap, for ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq alike.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Extra chromap options (shown when an aligner is ``chromap``); the same field in ATAC-seq Advanced Options

``chip_tracks.binsize`` and ``chip_tracks.params``
   Default: ``1`` and ``"--scaleFactorsMethod None --normalizeUsing CPM --extendReads 300"``. The bin size and ``bamCoverage`` options of ChIP-seq, CUT&RUN and CUT&Tag tracks. See `Coverage tracks`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Bigwig bin size, and Bigwig parameters

``atac_tracks.binsize`` and ``atac_tracks.params``
   Default: ``1`` and ``"--normalizeUsing CPM"``. The bin size and ``bamCoverage`` options of ATAC-seq tracks.

   **Builder:** Optional › ATAC-seq Advanced Options › Bigwig bin size, and Bigwig parameters

Peaks
-----

``chip_callpeaks.params``
   Default: ``"--keep-dup all --nomodel"``. The MACS2 options for ChIP-seq. See `Peak calling`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › MACS2 parameters

``cut_callpeaks.broad_caller``
   Default: ``"epic2"``. The CUT&RUN and CUT&Tag caller for broad peaks: ``epic2``, ``seacr`` or ``macs2``.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Broad caller

``cut_callpeaks.narrow_caller``
   Default: ``"seacr"``. The CUT&RUN and CUT&Tag caller for narrow peaks: ``seacr`` or ``macs2``.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Narrow caller

``cut_callpeaks.epic2_params``
   Default: ``"--bin-size 150 --gaps-allowed 2"``. The epic2 options.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › epic2 parameters

``cut_callpeaks.seacr_norm``
   Default: ``"norm"``. ``norm`` scales the control to the target; ``non`` compares them as they are.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › SEACR normalisation

``cut_callpeaks.seacr_threshold``
   Default: ``"stringent"``. ``stringent`` or ``relaxed``.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › SEACR threshold

``cut_callpeaks.macs2_params_pe`` and ``cut_callpeaks.macs2_params_se``
   Default: ``"--keep-dup all --nomodel"``, and the same with ``--shift -75 --extsize 150`` for single-end. The MACS2 options where MACS2 is the CUT&RUN or CUT&Tag caller.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › MACS2 parameters (PE), and MACS2 parameters (SE)

``pseudorep_control``
   Default: ``"matched"``. The control of the pseudo-replicate peak calls: ``matched``, ``halves`` or ``full``.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › Pseudo-replicate control

``atac_callpeaks.peaktype`` and ``atac_callpeaks.params``
   Default: ``"narrow"`` and ``"--keep-dup all --nomodel --shift 75 --extsize 150"``. The ATAC-seq peak type and MACS2 options.

   **Builder:** Optional › ATAC-seq Advanced Options › Peak type, and MACS2 parameters

``rampage_calltss.params``
   Default: ``"--keep-dup all --nomodel --extsize 100"``. The MACS2 options of RAMPAGE TSS calls.

   **Builder:** Optional › RNA-seq Advanced Options › RAMPAGE TSS calling (MACS2) parameters

``diffpeaks_params.chip_pe``, ``.chip_se``, ``.ATAC_pe`` and ``.ATAC_se``
   Default: ``"-w 2000 --pe"``, ``"-w 2000"``, ``"-w 1000 --pe"`` and ``"-w 1000 --s1 75 --s2 75"``. The MAnorm options. See `Differential peaks`_.

   **Builder:** Optional › ChIP-seq / CUT&RUN / CUT&Tag Advanced Options › MAnorm options (both samples PE), and (one or both SE); the same fields in ATAC-seq Advanced Options

UpSet plots
-----------

``upset_allreps``
   Default: ``false``. Peak and TSS UpSet plots: one set per replicate (``true``) or per merged sample.

   **Builder:** Optional › Plotting Options › Use all replicates for peak and TSS Upset plots

``srna_upset_allreps``
   Default: ``true``. sRNA cluster UpSet plot: one set per library (``true``) or per sample.

   **Builder:** Optional › Plotting Options › Use all replicates for the sRNA cluster Upset plot

``srna_upset_require_all_reps``
   Default: ``false``. Only with ``srna_upset_allreps: false``. A sample has a cluster only if every replicate has it.

   **Builder:** Optional › Plotting Options › sRNA Upset: require every replicate

``upset_n_intersections``
   Default: ``30`` (1 to 500). The intersections drawn on each UpSet page.

   **Builder:** Optional › Plotting Options › Intersections per Upset page

RNA-seq and differential expression
-----------------------------------

``rna_tracks.RNAseq.strandedness`` and ``rna_tracks.RAMPAGE.strandedness``
   Default: ``"reverse"`` for RNA-seq, ``"forward"`` for RAMPAGE. The library strandedness: ``reverse``, ``forward`` or ``unstranded``. See `Coverage tracks`_.

   **Builder:** Optional › RNA-seq Advanced Options › Strandedness, and RAMPAGE strandedness

``rna_tracks.RNAseq.multimap`` and ``rna_tracks.RAMPAGE.multimap``
   Default: ``"multiple"``. Whether coverage tracks count multi-mapping reads (``multiple``) or only unique ones (``unique``).

   **Builder:** Optional › RNA-seq Advanced Options › Mapped reads for bigwigs, and RAMPAGE mapped reads for bigwigs

``rna_tracks.<assay>.file_order`` and ``rna_tracks.<assay>.param_bg``
   Default: see ``config/epicc-options.yaml``. Internal settings of the RNA-seq and RAMPAGE tracks. Leave them as they are.

   **Builder:** YAML only

``rna_deduplicate``
   Default: ``none``. Marks duplicate reads in RNA-seq: ``none``, ``pe`` (paired-end samples) or ``all``. See `RNA-seq duplicates`_.

   **Builder:** Optional › RNA-seq Advanced Options › Mark duplicate reads

``deg_options.test``
   Default: ``"qlf"``. The edgeR test: ``qlf``, ``treat`` or ``exact``. See `Differential expression`_.

   **Builder:** Optional › RNA-seq Advanced Options › Test

``deg_options.fdr``
   Default: ``0.05``. The adjusted p-value cutoff.

   **Builder:** Optional › RNA-seq Advanced Options › FDR cutoff

``deg_options.min_log2fc``
   Default: ``1``. The minimum absolute log2 fold change (1 = 2-fold).

   **Builder:** Optional › RNA-seq Advanced Options › Min \|log2 fold change\|

``deg_options.prior_count``
   Default: ``2``. The shrinkage of the fold changes drawn on volcano plots.

   **Builder:** Optional › RNA-seq Advanced Options › Volcano shrinkage (prior count)

``srna_deg_options``
   Default: ``{}`` (same as ``deg_options``). The same keys, for differential sRNA clusters. A key left out follows ``deg_options``.

   **Builder:** Optional › sRNA Advanced Options › Test, FDR cutoff, Min \|log2 fold change\|, and Volcano shrinkage (prior count), under "Differential sRNA clusters (edgeR)"

DNA methylation
---------------

``methylation_contexts``
   Default: ``["CG", "CHG", "CHH"]``. The contexts analyzed. See `DMRs parameters`_.

   **Builder:** Optional › mC (Methylation) Advanced Options › Analyze CG context, Analyze CHG context, and Analyze CHH context

``pca_bs`` and ``pca_step``
   Default: ``1000`` and ``10000``. The bin size and the step between bins of the PCA plots, in bp.

   **Builder:** Optional › Plotting Options › PCA bin size, and PCA distance between bins

``mC_mapping.<assay>.map_pe``, ``.map_se``, ``.process_pe`` and ``.process_se``
   Default: see ``config/epicc-options.yaml``. The Bismark alignment and extraction options for each mC assay. See `Methylation mapping`_.

   **Builder:** Optional › mC (Methylation) Advanced Options › Trimming and mapping: <assay> › Mapping options, and Extraction options

``dmr_caller``
   Default: ``"metilene"``. The DMR caller for every methylation sample, dmC included: ``metilene`` or ``dmrcaller``.

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › DMR caller

``dmr_thresholds.min_diff``
   Default: ``{CG: 0.3, CHG: 0.2, CHH: 0.1}``. The minimum methylation difference of a DMR, per context, or ``"auto"`` to estimate it from the data.

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › Min methylation difference, or Automatic methylation difference for ``"auto"``

``dmr_thresholds.sigma_n``
   Default: ``3.0``. The multiplier of the noise level used with ``min_diff: "auto"``.

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › Automatic threshold, times the noise (shown with Automatic methylation difference)

``dmr_thresholds.min_cytosines``, ``.q_value`` and ``.min_size``
   Default: ``5``, ``0.01`` and ``50``. The minimum number of cytosines, the q-value cutoff and the minimum length (bp) of a DMR, for both callers.

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › Min cytosines per DMR, FDR cutoff (q-value), and Min DMR length

``dmr_thresholds.bin_size``, ``.min_gap`` and ``.min_reads``
   Default: ``200``, ``200`` and ``3``. DMRcaller only: the window size, the minimum gap between DMRs (bp) and the minimum reads per cytosine.

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › Bin size, Min gap between DMRs, and Min reads per cytosine (shown with ``dmrcaller``)

``dmr_thresholds.maxdist``, ``.valley`` and ``.maxseg``
   Default: ``300``, ``{CG: 0.7, CHG: 0.7, CHH: 0.3}`` and ``{CG: -1, CHG: -1, CHH: 10000}``. metilene only: the maximum distance between cytosines of a segment, the valley filter, and the maximum segment length in cytosines (-1 for no cap).

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › Max distance between cytosines, Valley filter, and Max segment length (shown with ``metilene``)

``custom_script_dmrs``
   Default: ``false``. Calls DMRs with the custom parameter-sweep script (slower).

   **Builder:** Optional › mC (Methylation) Advanced Options › DMR calling › Custom DMR calling script

``dmc_methylation.alignment.preset``
   Default: ``"lr:hqae"``. The minimap2 preset for dmC modBAM alignment.

   **Builder:** Optional › mC (Methylation) Advanced Options › Alignment preset

``dmc_methylation.pileup.combine_mods``
   Default: ``true``. Counts 5mC and 5hmC together; ``false`` counts 5mC only.

   **Builder:** Optional › mC (Methylation) Advanced Options › Count 5mC and 5hmC together

Small RNA
---------

``nextflex_v3_deduplication``
   Default: ``false``. The extra deduplication and trimming of NextFlex v3 libraries. See `Small RNA processing`_.

   **Builder:** Optional › sRNA Advanced Options › Nextflex V3 deduplication

``structural_rna_classes.filter`` and ``structural_rna_classes.keep``
   Default: ``["rRNA", "tRNA", "snRNA"]`` and ``[]``. The Rfam classes depleted from sRNA reads, and those exempt. ``filter: []`` turns depletion off.

   **Builder:** Optional › sRNA Advanced Options › Structural RNA depletion, then Remove and Exempt

``rfam_pin_release``
   Default: ``true``. Uses Rfam 15.1. ``false`` uses the current release, which reruns the scan when Rfam changes.

   **Builder:** Optional › sRNA Advanced Options › Pin the Rfam release (15.1)

``infernal_threshold``
   Default: ``"ga"``. The Infernal threshold: ``ga`` (Rfam gathering threshold) or an E-value such as ``1e-5``.

   **Builder:** Optional › sRNA Advanced Options › Infernal threshold

``shortstack_params``
   Default: ``"--mmap u --dicermin 21 --dicermax 24"``. The ShortStack options. ``--dicermin`` and ``--dicermax`` also set the size classes of the UpSet plots.

   **Builder:** Optional › sRNA Advanced Options › ShortStack parameters

``shortstack_dn_mirna``
   Default: ``true``. De novo miRNA discovery. Set ``false`` for libraries without a true small RNA size profile.

   **Builder:** Optional › sRNA Advanced Options › De novo miRNA discovery

``srna_min_size`` and ``srna_max_size``
   Default: ``21`` and ``24``. One bigwig track is made per read size in this range.

   **Builder:** Optional › sRNA Advanced Options › Min track size, and Max track size

``srna_heatmap_sizes``
   Default: ``[21, 22, 24]``. The read sizes drawn as heatmap and browser columns, within the track sizes.

   **Builder:** Optional › sRNA Advanced Options › Heatmap sizes (comma-separated)

Heatmaps, metaplots and plot appearance
---------------------------------------

``plot_theme``
   Default: ``"default"``. The built-in look of the plots: ``default`` or ``presentation``. See `Plot appearance`_.

   **Builder:** Optional › Plotting Options › Plot theme

``plot_theme_overrides.heatmap_colors``
   Default: none (``seismic``, and ``Oranges`` for mC). The heatmap colour map of each data type or mark.

   **Builder:** Optional › Plotting Options › Heatmap colors

``plot_theme_overrides.heatmap_profile``, ``.profile_type`` and ``.profile_panels_per_row``
   Default: ``true``, ``"lines"`` and ``6``. The profile above each heatmap column, the profile style (``lines``, ``fill``, ``se`` or ``std``), and the panels per row of the profiles.

   **Builder:** Optional › Plotting Options › Profile above each heatmap, Profile style, and Profile panels per row

``plot_theme_overrides.<key>`` (other keys)
   Default: the theme's values. The fine details of heatmaps and profiles: text size, line width and patterns, legends, panel and heatmap sizes. The themes are already tuned, so these are best left alone. Each key can be changed on its own, with either theme:

   - text and lines: ``base_size``, ``base_family``, ``line_width``, ``dash_cycle``, ``grid_minor``
   - panels: ``panel_width``, ``panel_height``, ``panel_spacing``, ``strip_fill``, ``strip_face``
   - legends: ``legend_position``, ``legend_key_width``, ``legend_max_rows``, ``legend_row_height``, ``legend_char_width``
   - heatmaps: ``heatmap_height``, ``heatmap_column_width``, ``profile_strip_height``, ``heatmap_raster_dpi``, ``heatmap_missing_color``, ``heatmap_interpolation``

   **Builder:** Optional › Plotting Options › Plot theme: fine tuning

``plot_order.group_by``
   Default: ``"mark"``. Columns grouped by ``mark`` or by ``sample``.

   **Builder:** Optional › Plotting Options › Plot order › Group columns by

``plot_order.samples``
   Default: ``"alphabetical"``. ``alphabetical``, ``sheet``, or a level order per factor.

   **Builder:** Optional › Plotting Options › Plot order › Sample order

``plot_order.marks``
   Default: ``"default"``. ``default``, ``sheet``, or a list of marks.

   **Builder:** Optional › Plotting Options › Plot order › Mark order

``plot_allreps``
   Default: ``false``. Draws every replicate in heatmaps, metaplots and browsers, instead of the merged samples.

   **Builder:** Optional › Plotting Options › Use all replicates in plots

``heatmaps_scales``
   Default: ``"type"``. Which heatmap columns share a colour range: ``type``, ``sample``, ``default`` or ``shared``. See `Heatmaps and metaplots`_.

   **Builder:** Optional › Plotting Options › Heatmap scales

``stranded_heatmaps``
   Default: ``true``. Stranded data contribute the track of each region's strand.

   **Builder:** Optional › Plotting Options › Stranded heatmaps

``heatmaps_sort_options``
   Default: ``"mean"``. Regions sorted by ``mean`` or ``median`` signal, or not sorted (``no``).

   **Builder:** Optional › Plotting Options › Heatmap sort

``profiles_scale``
   Default: ``"mean"``. Profiles average the regions with their ``mean`` or ``median``.

   **Builder:** Optional › Plotting Options › Profile average

``heatmaps.<kind>.before``, ``.after``, ``.bs``, ``.bs_mc`` and ``heatmaps.regions.middle``
   Default: 2 kb before and after the ``regions``, whose bodies are scaled to 5 kb (``middle: "-m 5000"``); 2 kb before and 6 kb after the ``tss``; 6 kb before and 2 kb after the ``tes``. Bins (``bs``) of 50 bp, and of 100 bp for mC (``bs_mc``). The window drawn in heatmaps and profiles. Each length must be a multiple of both bin sizes.

   **Builder:** Optional › Plotting Options › Heatmap and profile windows

``heatmaps.<kind>.base`` and ``.base_mc``
   Default: see ``config/epicc-options.yaml``. The fixed part of the ``computeMatrix`` commands. Leave it as it is.

   **Builder:** YAML only

``heat_mcg``, ``heat_mchg`` and ``heat_mchh``
   Default: ``100``, ``60`` and ``40``. The top of the colour scale of mC heatmap columns, in %.

   **Builder:** Optional › Plotting Options › Top of the mCG, mCHG and mCHH heatmap scale

Motif analysis
--------------

``motifs``
   Default: ``true``. Motif analysis on narrow peaks. See `Motifs`_.

   **Builder:** Optional › Output Options › Motifs analysis for TFs

``motifs_allreps``
   Default: ``false``. Also runs motif analysis on every replicate.

   **Builder:** Optional › Output Options › Motifs on all replicates (shown when Motifs analysis is on)

``jaspar_pin_release``
   Default: ``true``. Uses JASPAR 2026. ``false`` uses the latest release.

   **Builder:** Optional › Output Options › Pin the JASPAR release (2026)

``motif_params.min_region_size``
   Default: ``8``. Regions shorter than this (bp) are dropped. At least ``min_width``.

   **Builder:** Optional › Motif Advanced Options › Min region size

``motif_params.meme_nmotifs`` and ``motif_params.streme_nmotifs``
   Default: ``3`` and ``null`` (no cap). The motifs MEME looks for, and the cap on those STREME reports. 0 skips that finder.

   **Builder:** Optional › Motif Advanced Options › Motifs MEME looks for, and Max motifs STREME reports

``motif_params.min_width`` and ``motif_params.max_width``
   Default: ``6`` and ``20``. The motif width range, within 3 to 30.

   **Builder:** Optional › Motif Advanced Options › Min motif width, and Max motif width

Target regions and genes
------------------------

See `Target files`_. In the builder, these are under Optional › Target Files for Outputs & Plots.

``motif_target_file_label``, ``motif_target_file`` and ``motif_ref_genome``
   Default: ``"target_motifs"``, ``"data/target_genes.bed"`` and ``"ColCEN"``. Regions for motif analysis, their label and their genome.

   **Builder:** Optional › Target Files for Outputs & Plots › Motif regions label, Motif regions file, and Motif reference genome

``rnaseq_target_file_label`` and ``rnaseq_target_file``
   Default: ``"target_genes"`` and ``"data/target_genes.txt"``. Genes for the expression plots and GO analysis, and their label.

   **Builder:** Optional › Target Files for Outputs & Plots › Gene list label, and Gene list file

``rnaseq_background_file``
   Default: ``"default"`` (all genes). The GO enrichment background.

   **Builder:** Optional › Target Files for Outputs & Plots › GO background file

``srna_target_file_label`` and ``srna_target_file``
   Default: ``"miRNAs"`` and ``"config/ath.gff3"``. Regions for the sRNA cluster analysis, and their label.

   **Builder:** Optional › Target Files for Outputs & Plots › sRNA regions label, and sRNA regions file

``heatmap_target_file_label`` and ``heatmap_target_file``
   Default: ``"target_genes"`` and ``"data/target_genes.bed"``. Regions for heatmaps and metaplots (one file, or a list of region groups), and their label.

   **Builder:** Optional › Target Files for Outputs & Plots › Heatmap regions label, and Heatmap regions file

``heatmap_target_labels``
   Default: each file's name. The names of the region groups, one per heatmap target file.

   **Builder:** Optional › Target Files for Outputs & Plots › Heatmap region labels

``browser_target_file_label`` and ``browser_target_file``
   Default: ``"target_loci"`` and ``"data/target_loci.bed"``. Regions for browser shots, and their label.

   **Builder:** Optional › Target Files for Outputs & Plots › Browser regions label, and Browser regions file

Browser shots
-------------

See `Browsers`_.

``browser_TE_file``
   Default: ``true``. Draws the TE track.

   **Builder:** Optional › Plotting Options › Include TE track in browser

``browser_extra_tracks``
   Default: ``[]``. Extra BED files drawn as annotation rows.

   **Builder:** Optional › Target Files for Outputs & Plots › Extra tracks

``browser_scales``
   Default: ``"sample"``. Each track on its own y axis (``sample``), or one per kind of signal (``type``).

   **Builder:** Optional › Plotting Options › Browser scales

``browser_colors``
   Default: ``{}`` (the ``Set2_Dark2`` palette). Track colours: a palette (``default``), and entries per mark, data type, ``genes`` and ``TEs``. See `Plot appearance`_.

   **Builder:** Optional › Plotting Options › Browser colors

``chromosome_bs``
   Default: ``50000``. The bin size (bp) of whole-chromosome browser plots.

   **Builder:** Optional › Plotting Options › Whole-chromosome browsers, bin size

``fixed_mc_scales``
   Default: ``true``. mC tracks use the fixed y axes below.

   **Builder:** Optional › Plotting Options › Fixed mC axes in browsers

``fixed_mcg``, ``fixed_mchg`` and ``fixed_mchh``
   Default: ``100``, ``80`` and ``60``. The top of the y axis of mC browser tracks, in %.

   **Builder:** Optional › Plotting Options › mCG, mCHG and mCHH browser axis (shown with fixed axes)
