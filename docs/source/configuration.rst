.. _configuration:

=============
Configuration
=============

Two files are necessary to run EPICC: an options file (passed with ``--options FILE.yaml``) 
and a sample file (passed with ``--samples FILE.tsv``, or named in the options file). 
To create these files, it is recommended to use the EPICC builder tool.

.. _ref-epicc-builder:

EPICC builder
=============

For new users, it is recommended to use the local HTML `EPICC builder`_ at
``tools/epicc-builder.html`` (open directly in a browser, the page needs internet
access) to build and validate your sample metadata file and choose analysis
options.

.. _EPICC builder: https://cahnlab.github.io/EPICC/epicc-builder.html

This tool guides users with plain-language help and exports a validated sample sheet and an
options YAML ready to pass to ``epicc run``. It can also import sample sheets or options files 
previously created to be edited for new runs. 

It contains 3 pages: Reference Genomes, Samples and Options. It is recommended to fill 
them in this order, since the input information is shared between the different pages.

Reference Genomes
-----------------

The "Reference Genomes" page records details about the files to use for the alignments. 
Multiple genomes can be created and used in the same sample file, and the same reads can be
mapped on mutltiple genomes in parallel. The name of the reference chosen 
(e.g. ColCEN, B73_v4, hg38) must be identical in the sample file and will be used to identify 
output files.

To create a new reference, add its name in the text box and click on the '+Add' button.
For each new reference, you need to provide some information, such as species name and
where to find the sequence and annotation files. More details about the reference genome
files below: 
:ref:`Reference Genomes <ref-reference-genomes>`.

The Reference Genomes information will be exported with the rest of the 
configuration in the Options page (Export YAML).

Samples
-------

The "Samples" page helps you build the table containing the samples metadata. Each row
of this table should describe a single sequencing library. Several replicates 
(biological or technical) should be listed individually, while reads coming from 
resequencing the same library can be given in the same row to be merged prior to any 
processing (see Read files column in :ref:`sample file description <ref-sample-file>` below).

You can create new rows with the '+ Add Row' button; duplicate, comment or delete rows by
selecting the rows with the tick boxes on the left-hand side and clicking the corresponding 
button; and reorder rows by dragging them.

Help to fill each column appears when hovering over the column title. Genome entries created 
in the Reference Genomes page will be available automatically. New Genome entries can also 
be created directly in the table, which will inversely be found in the Reference Genomes page 
to be populated with details about the genome files.

The Sample ID column is non editable. It is automatically derived from the information present
in the other columns, and is only shown as a preview of the names given to each sample.
See :ref:`Derived Sample_ID <ref-derived-sample-id>` for more details about the names. It is not
exported in the sample file, and is rebuilt internally during a run.

Of special importance, the "Factors" entries allow you to customize the names of the different 
levels that matter for your experimental design. By default, the factors are "genotype" and 
"tissue"; they can be deleted, reordered, and others can be added with the '+ Add' button. 
These factors will be used to identify the output files, and to know how to process the samples:
- replicates must have the same levels and different Replicate ID; 
- pairwise comparisons analyses (such as Differential Gene Expression, or Differentially 
Methylated Regions) are performed on all combination of levels. for example, in a simple design 
with 2 factors with 2 levels each e.g. genotype: WT and mut; tissue: leaf, roots, the pairs 
will be : WT_leaf vs WT_roots; WT_leaf vs mut_leaf; WT_roots vs mut_leaf; mut_leaf vs mut_roots.

More details about the different columns can also be found below: 
:ref:`Metadata sample file <ref-sample-file>`.

The sample file is checked as it is being filled, with descriptive warnings or errors appearing 
at the bottom of the page. Once completed, the file can be exported as a ``.tsv`` file 
(upper right-hand corner ``Export TSV``) to pass to the pipeline. A file with errors cannot be exported since 
it would fail in a real run. The same checks are applied before export than at the beginning of 
an epicc run. The command to be pasted in the command line to directly write the file can be 
copied instead (upper right-hand corner ``Copy as command``). 

A sample file can be imported (upper right-hand corner ``Import TSV``) for samples to be edited, 
commented or deleted, or for addition of new samples. You can safely change the names of your factors 
even after running the pipeline on some samples, to correct a mistake or after adding new samples 
that require a different factor (e.g. to compare your data with a different study so you need to 
add the new factor "site"). Per-sample processing (trimming, mapping, ...) will not be repeated for 
existing data; only the new samples will be processed, and the resulting new analysis will be performed. 
See :ref:`Sample registration <ref-sample-registration>` for why that is the case.

Options
-------

The "Options" page holds the configuration details of your run. Some parameters are required: 
the name of the analysis (default: "epicc") and the name and path of the sample file created 
previously (automatically updated from the name given in the Samples page). The sample file path
is relative to the folder where the EPICC pipeline will be launched. A file passed through the 
command-line with ``--samples FILE.tsv`` takes priority over the file named here.

The other parameters are optional, which means that the pipeline will run with some default 
parameters. These defaults should be adapted to the specifics of your analysis. Advanced 
options per data type can also be edited, as well as aesthetics plotting options. 
Plain help text below each option details what it does, and can be updated when the user 
change from default parameters. A good rule to follow is that if you don't know what a 
settings would do, do not change it. 

The option file can then be exported as a ``.yaml`` file (upper right-hand corner) to pass to the 
pipeline. The file will complement and takes priority over the default option file used by epicc
if ``--options FILE.yaml`` is not given.

More details can also be found below:
:ref:`Configuration file <ref-configuration-file>`.

Metadata sample file
====================

.. _ref-sample-file:

Summary
-------

Prepare your sample metadata file (start from the documented template at
``config/example_samples.tsv``). It is a tab-separated file (TSV) with a header
row and 10 columns; each row defines one sample. Pass it to the pipeline via
``epicc run --samples your_samples.tsv``.

.. code-block:: text

   Assay  Genome  Levels  Replicate_ID  Read_files  Read_layout  IP_target  Control  Peak_type  Comments

The four trailing columns (``IP_target``, ``Control``, ``Peak_type``,
``Comments``) may be left blank or omitted from the right-hand end of a row; a
WGBS row can stop after ``Read_layout``. Lines starting with ``#`` are skipped,
so rows can be parked without deleting them. The builder keeps such commented
rows: it shows them greyed out, leaves them out of its checks, and writes them
back as they were. Its **Comment Selected** button comments or uncomments rows.
An active row whose ``Control`` is a commented sample is an error. Trailing
whitespace on any field is stripped.

- **Sample_ID** (derived, not a column): EPICC builds each sample's ID from the
  other columns. It names the sample's files and is what the ``Control`` column
  refers to. See :ref:`Derived Sample_ID <ref-derived-sample-id>` below.

- **Assay**: The experimental method only. Must be one of:
  ``ChIP``, ``CUT_RUN``, ``CUT_TAG``, ``ATAC``, ``RNAseq``, ``RAMPAGE``,
  ``sRNA``, ``WGBS``, ``WGBS_nd``, ``PBAT``, ``EMseq``, ``dmC``.
  Whether peaks are called as broad or narrow is set separately in
  ``Peak_type``; combined values such as ``ChIP_broad`` are not accepted in the
  sample sheet.

- **Genome**: Reference genome name (e.g. ``ColCEN``, ``Spombe``). Must match
  an entry under ``genomes:`` in the options file and must not contain ``__``.
  To map the same reads to several references, comma-separate them (e.g.
  ``B73,W22``); see :ref:`Mapping one sample to several genomes
  <ref-multi-genome>`.

- **Levels**: Comma-separated ``factor:level`` pairs describing experimental
  conditions (e.g. ``genotype:WT,tissue:leaf``). All samples in the file must
  use the same factor names, in the same order. Factor names and levels must
  not contain ``=``. The level values (not the factor names) are joined with
  ``_`` to form the label used in analysis-level file names (e.g. ``WT_leaf``).
  Give control samples (Input, WCE, IgG) meaningful Levels too, since Levels
  determine how samples are grouped.

- **Replicate_ID**: Replicate identifier (e.g. ``rep1``, ``rep2``). All
  samples sharing the same Assay, Levels, IP_target, and Genome are merged
  for downstream analysis. Control rows are merged on Levels, IP_target, and
  Genome only, so one Input/IgG/WCE can serve several IP types (for example
  broad and narrow, or ChIP and CUT&RUN) whatever Assay label the control rows
  carry.

- **Read_files**: Path to input data. Accepts:

  - SRA accession (downloaded automatically): ``SRR27821931``
  - Multiple inputs merged with ``+``: ``SRR27821931+SRR27821932``, or
    ``a.fq.gz+b.fq.gz``. ``+``-merge works for SRA accessions and FASTQ files
    (local or URL) and all components must be of the same type. For PE FASTQs,
    keep each pair together: ``a_R1.fq.gz,a_R2.fq.gz+b_R1.fq.gz,b_R2.fq.gz``.
    BAM and bedMethyl inputs cannot be merged this way; merge them upstream.
  - Local FASTQ path (SE): ``/archive/fastq/sample.fq.gz``
  - Local FASTQ paths (PE, comma-separated R1,R2): ``/archive/fastq/sample_R1.fq.gz,/archive/fastq/sample_R2.fq.gz``
  - HTTP(S) URL to a FASTQ, BAM, or bedMethyl file
  - Public S3 URI: ``s3://bucket/key/sample.bam``. Only public
    (authentication-free) objects are supported: there is no request signing
    and no credentials. Requester-Pays buckets (including SRA's
    Original-Format ``s3://sra-pub-src-*`` buckets) do not work; use the plain
    SRA accession instead.
  - Local BAM path (for ``dmC`` or ``aligned_bams`` mode)

  Local paths must exist before the run starts, and the same file or accession
  must not appear in more than one sample.

  Download servers sometimes refuse connections or cut long transfers. EPICC
  retries a refused, cut or stalled URL download up to ten times, 10 seconds
  apart, before it fails, so a wrong URL takes about two minutes to report. An
  SRA accession is fetched from ENA, which is retried for about two minutes
  and resumed if a transfer is cut; if ENA still fails, EPICC falls back to
  ``fasterq-dump``.
  Inputs are also registered at startup, which stops the run on an unreachable
  URL or an unknown accession (see :ref:`Sample registration
  <ref-sample-registration>`).

- **Read_layout**: ``PE`` for paired-end data or ``SE`` for single-end data. For SRA
  accessions this must match the run's real layout: the download rule checks what
  ``fasterq-dump`` produced and stops with the accession name if the two disagree,
  rather than carrying an empty FASTQ through mapping.

- **IP_target**: Required for ``ChIP``, ``CUT_RUN`` and ``CUT_TAG``, including
  control rows. The antibody target (e.g. ``H3K9me2``, ``TB1``) for IP samples,
  or the control type (e.g. ``Input``, ``WCE``, ``IgG``) for control samples.
  Leave blank for other assays.

- **Control**: Derived Sample_ID of the control sample for this IP (e.g.
  ``WT_leaf_ChIP_Input_rep1``). Required on ``ChIP``/``CUT_RUN``/``CUT_TAG`` IP rows
  for peak calling, and on ``RAMPAGE`` rows. Leave blank for plain control
  samples and other assays. Several IP samples can share one control. A
  control may itself declare a ``Control`` (a *dual-role* sample, see
  :ref:`ChIP-seq <ref-chip-dual-role>` below), but a chain can be at most two
  levels deep. A pulldown row with no ``Control`` is not peak-callable and is
  dropped from the peak and analysis targets.

- **Peak_type**: ``broad`` or ``narrow``, the peak-calling type. Required on
  ``ChIP``, ``CUT_RUN`` and ``CUT_TAG`` rows that call peaks, that is, rows with
  a ``Control``. Optional on a control-only row, which calls no peaks. Must be
  blank for every other assay (ATAC's peak type is fixed). It is an analytical
  choice kept separate from the assay, so the same libraries can be
  re-analyzed under the other peak type by editing this one column.

- **Comments**: Optional free text for your own notes (e.g. ``resequenced
  2026-03; higher duplication than rep2``). Never read by the pipeline and
  never part of analysis names or output paths. The column may be omitted
  entirely.

Columns specific to each assay type
------------------------------------

.. _ref-chip-dual-role:

ChIP-seq — Histones and Transcription Factors
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Assay**: ``ChIP``.

- **Peak_type**: ``broad`` for histone marks with broad peaks (e.g.
  H3K9me2, H3K27me3) or ``narrow`` for marks with narrow peaks
  (e.g. H3K4me3) and transcription factors. The
  `ENCODE histone ChIP-seq target categorization
  <https://www.encodeproject.org/chip-seq/histone/>`__ is a good
  starting point: broad-domain marks (H3K27me3, H3K36me3, H3K9me1/2,
  H3K79me2/3, H4K20me1, H3K4me1) use ``broad``; punctate marks
  and TFs (H3K4me2/3, H3K27ac, H3K9ac, H2AFZ) use ``narrow``.
  Note that H3K27ac is narrow despite being on the same residue as
  the broad mark H3K27me3. H3K9me3 is nominally broad but heavily
  enriched in repeats — see ENCODE's note. Some targets profit from
  running both passes and comparing: RNA Pol II has sharp TSS peaks
  plus broader gene-body coverage, and H3K27me3 Polycomb domains
  can contain internal islands. To run both passes, copy the rows and
  change ``Peak_type``; the assay stays ``ChIP``.

- **IP_target**: Required for all ChIP samples including controls. The name
  of what was pulled down (e.g. ``H3K9me2`` or ``TB1`` for IPs; ``Input``,
  ``WCE``, or ``IgG`` for controls).

- **Control**: For IP samples, the derived Sample_ID of the control sample. Multiple
  IP samples can share the same control. A control may itself declare a
  ``Control``: in this *dual-role* case a sample is both another row's
  control and an analysis target in its own right (e.g. H3 serving as
  H3K9me2's control while itself being normalized against Input). It gets the
  full analysis treatment (peaks, fold-change tracks, merged analysis group).
  Chaining stops there: the control's control must not declare one.

To use different controls for different marks (e.g. H3 vs H4 pulldown as
controls for different IPs), assign the appropriate control's derived Sample_ID in the
Control column for each IP row.

Example (histone):

.. code-block:: text

   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12345  PE  H3K9me2  WT_leaf_ChIP_Input_rep1  broad
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12346  PE  Input

Example (transcription factor):

.. code-block:: text

   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12347  PE  TB1    WT_leaf_ChIP_Input_rep1  narrow
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR12348  PE  Input

Example (dual-role control; H3 is normalized against Input and also serves as
the control for H3K9me2):

.. code-block:: text

   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR1  PE  Input
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR2  PE  H3       WT_leaf_ChIP_Input_rep1  broad
   ChIP  ColCEN  genotype:WT,tissue:leaf  rep1  SRR3  PE  H3K9me2  WT_leaf_ChIP_H3_rep1     broad

Differential nucleosome sensitivity (DNS-seq) can be analyzed with
``Assay=ChIP`` and ``Peak_type=broad``, using ``MNase`` as IP_target for the
light digest and ``Input`` for the heavy digest.

CUT&RUN and CUT&Tag
^^^^^^^^^^^^^^^^^^^^

- **Assay**: ``CUT_RUN`` or ``CUT_TAG``. Both route through the ChIP conda
  environment.

- **Peak_type**: ``broad`` for diffuse marks (H3K27me3, H3K9me2, etc.);
  ``narrow`` for sharp marks and TFs (H3K4me3, CTCF, etc.).

- **IP_target**: Required for all CUT&x samples including controls. Use the
  antibody target for IPs and ``IgG`` for controls.

- **Control**: For IP samples, the derived Sample_ID of the IgG control. Multiple IPs
  commonly share a single IgG (the typical CUT&RUN convention is one IgG per
  batch, not per replicate). One biological IgG can serve broad and narrow IPs,
  and CUT&RUN and CUT&Tag IPs, at once.

- **Peak callers**: Defaults are shape-aware — ``broad`` → epic2;
  ``narrow`` → SEACR. MACS2 is also supported. Override via
  ``cut_callpeaks.broad_caller`` / ``cut_callpeaks.narrow_caller`` in the
  options file, or ``--cut-broad-caller`` / ``--cut-narrow-caller`` on the
  command line.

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
- **Peak_type**: Leave blank (peaks are always called as narrow).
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
- **Control**: Derived Sample_ID of the corresponding RNAseq sample (used for
  normalization).

small RNA-seq
^^^^^^^^^^^^^^

- **Assay**: ``sRNA``
- **IP_target**: Leave blank.
- **Control**: Leave blank.

Whole Genome Bisulfite Sequencing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Assay**: One of ``WGBS``, ``WGBS_nd``, ``PBAT``, or ``EMseq``. These
  labels identify the conversion chemistry and inform Bismark alignment
  parameters:

  - ``WGBS`` — standard directional WGBS (e.g. TruSeq, Swift HTP)
  - ``WGBS_nd`` — non-directional WGBS (e.g. Zymo Pico Methyl-Seq, Swift Accel-NGS)
  - ``PBAT`` — post-bisulfite adapter tagging
  - ``EMseq`` — enzymatic methyl-seq (NEB EM-seq kit)

- **IP_target**: Leave blank.
- **Control**: Leave blank.

Direct Methylation from Long-Read Sequencing (dmC)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Assay**: ``dmC``. For samples with native base modifications (Oxford
  Nanopore, PacBio) that have not undergone bisulfite conversion.

- **Read_files**: Path to input file. Supports:

  - **modBAM**: BAM files with MM/ML methylation tags from basecalling
    (e.g. Dorado, Guppy)
  - **bedMethyl**: Pre-computed methylation calls in bedMethyl format
    (e.g. from ``modkit pileup``)

  The pipeline automatically detects the format, from the file name and then
  from the content. modBAM files are aligned (or used as they are, if already
  aligned and sorted against the reference) and processed through
  ``modkit pileup``. Both formats are converted to
  Bismark-compatible CX_report format for downstream analysis. BAM and
  bedMethyl inputs cannot be ``+``-merged.

- **Read_layout**: Only ``SE`` is currently supported.
- **IP_target**: Leave blank.
- **Control**: Leave blank.

.. _ref-derived-sample-id:

Derived Sample_ID
-----------------

There is no ``Sample_ID`` column. EPICC derives each sample's ID from its row:

- For ``ChIP``, ``CUT_RUN`` and ``CUT_TAG``:
  ``{level values}_{tag}_{IP_target}_{Replicate_ID}``. The tag is ``ChIP``,
  ``CR`` (``CUT_RUN``) or ``CT`` (``CUT_TAG``). Control rows follow the same
  rule. Examples: ``WT_leaf_ChIP_H3K9me2_rep1``, ``WT_leaf_ChIP_Input_rep1``,
  ``WT_leaf_CR_IgG_rep1``.
- For every other assay: ``{level values}_{assay}_{Replicate_ID}``, where the
  assay is ``ATAC``, ``RNA`` (for ``RNAseq``), ``RAMPAGE``, ``sRNA``,
  ``WGBS``, ``WGBS_nd``, ``PBAT``, ``EMseq`` or ``dmC``. Example:
  ``WT_leaf_RNA_rep1``.

``Genome``, ``Peak_type``, ``Read_files``, ``Read_layout``, ``Control`` and
``Comments`` never contribute to the ID.

Level values, ``IP_target`` and ``Replicate_ID`` become part of file names. They
must not contain whitespace, ``/`` or shell metacharacters, must not contain
``__``, and must not start or end with ``_``. Two rows must not derive the same
ID for the same genome: give different libraries different ``Replicate_ID``
values (or ``IP_target`` values), and list several sequencing runs of one
library in one row with ``+``.

A sheet that still has a ``Sample_ID`` column is rejected. Remove the column
and set each ``Control`` to the derived ID of its control row. The builder
shows the derived IDs read-only and updates ``Control`` values when you change
a row.

.. _ref-multi-genome:

Mapping one sample to several genomes
-------------------------------------

A comma-separated ``Genome`` (e.g. ``B73,W22``) maps one sample to every listed
reference. Reads are downloaded and trimmed once, and then aligned to each
reference. From alignment onward every file name carries the genome as
``<Sample_ID>__<Genome>`` (e.g. ``final__WT_ChIP_H3K9me2_rep1__B73.bam``), so the
analyses for different references never collide. Each genome needs its own
entry under ``genomes:`` in the options file and may not appear twice in the
list.

Analysis-level (merged-replicate) files use a derived name,
``{Assay}__{levels_label}__{IP_target}__{Genome}``, where ``Assay`` is combined
with the peak type for pulldown assays (e.g.
``ChIP_broad__WT__H3K9me2__Spombe``). This internal combined token appears in
output paths; it is not a valid sample-sheet value.


.. _ref-configuration-file:

Configuration file
==================

Summary
-------

Update ``config/epicc-options.yaml`` with your paths and parameters. The file
is commented inline; all commonly adjusted options are described below. Pass a
different options file via ``epicc run --options``.

Repository folder
^^^^^^^^^^^^^^^^^

``repo_folder`` is optional. The pipeline auto-detects the repository location
from the Snakefile at runtime. Override explicitly only when accessing the
repository via a non-standard path.

Analysis name
^^^^^^^^^^^^^

``analysis_name`` labels combined output files (e.g. matrices, plots, reports).

Sample file
^^^^^^^^^^^

The path to the sample metadata file. Either set ``sample_file:`` in the
options file or pass ``epicc run --samples FILE`` on the command line (the CLI
flag takes precedence).

.. _ref-reference-genomes:

Analysis parameters
^^^^^^^^^^^^^^^^^^^

Full documentation is available in ``config/epicc-options.yaml`` (all options
are commented inline) and in the epicc-builder tools. The most commonly tuned
settings can also be overridden per run with named ``epicc run`` flags (see
:ref:`Named overrides <ref-named-overrides>`); a flag takes precedence over the
options file.

Reference genome files
----------------------

For each reference genome name used in the ``Genome`` column of the sample
file, add an entry under the ``genomes:`` namespace in the options file. The
namespace is required; a missing ``genomes:`` block is a startup error. All
``*_file`` fields (``fasta_file``, ``gff_file``, ``te_file``, ``gaf_file``,
``gene_info_file``) accept local paths (absolute or relative to the repository
root) or HTTP(S) URLs, which are downloaded automatically when the rule runs;
gzipped inputs are handled transparently. A genome name must not contain
``__``.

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

Several fields are auto-derived at runtime and do not need to be specified:
``gtf_file`` (generated from GFF via gffread), ``genomesize`` (total non-N
bases in FASTA), ``star_index`` parameters, ``structural_rna_fafile``
(fetched from Rfam via Infernal), and ``ncbi_taxid`` (looked up via the NCBI
Datasets CLI). Any value provided explicitly in the options file overrides the
computed value.

The ``te_file`` field accepts ``.bed(.gz)`` (used as-is) or ``.gff3(.gz)``
(auto-converted to BED6 using the GFF3 ``ID=`` attribute as the name column).
The name of each feature must be unique.

The GO database for each genome is auto-derived as
``org.<G><species>.eg.db`` (e.g. ``org.Athaliana.eg.db``) and installed into
and loaded from ``genomes/<refgenome>/GO/`` to prevent collisions when
multiple genomes of the same species are configured (e.g. ColCEN and TAIR10).


Output options
--------------

Default parameters
^^^^^^^^^^^^^^^^^^

- **Full analysis**:
  When ``false``, only mapping and bigwig generation occur. When ``true``
  (default), single-data analyses (peak calling, differential expression, DMRs)
  and combined analyses (Upset plots, heatmaps, metaplots) are also performed.
  Change ``full_analysis`` in the options file, or pass
  ``--full-analysis`` / ``--no-full-analysis``.

- **FastQC**:
  Every sample's raw and trimmed reads (and, for sRNA, the deduplicated and
  structural-RNA-depleted reads) get a FastQC report in
  ``results/<env>/reports/``. There is no option to turn it off. The reads are
  temporary files, so a report requested after the run would remake them and
  rerun the alignment.

- **No Gene Ontology analysis**:
  GO analysis is OFF by default (``GO: false``) because it requires manually
  building a database. Set ``GO: true`` (or pass ``--go``) and provide ``gaf_file`` and
  ``gene_info_file`` for the genome. See
  :ref:`Help GO <ref-help-go-analysis>` for database construction details. The
  two input files are provided in the ``data/`` folder for Arabidopsis thaliana
  (TAIR10 / ColCEN) and Maize B73 (v5). The database is named
  ``org.<G><species>.eg.db`` (e.g. ``org.Athaliana.eg.db``) and is installed
  into and loaded from ``genomes/<refgenome>/GO/``, so several references of
  one species (e.g. ColCEN and TAIR10) do not collide.

- **No TE analysis**:
  By default, no transposable element analysis is performed
  (``te_analysis: false``). When ``true``, additional combined-analysis
  heatmaps and metaplots are generated over the configured ``te_file``
  annotation in addition to the standard gene-centered plots. Requires
  ``te_file`` to be set for the corresponding genome (or ``--te-file``); with
  no TE annotation for a genome, the run stops at startup. Also
  ``--te-analysis`` / ``--no-te-analysis``.

- **For ChIP-seq and ATAC-seq**:
  The default aligner is Bowtie2. Set ``chip_aligner`` / ``atac_aligner`` to
  ``"chromap"`` (or pass ``--chip-aligner`` / ``--atac-aligner``) for ~10x
  faster mapping. Chromap is recommended for SE-only datasets: on PE data only
  11-28% of reads are properly paired with Chromap versus 99%+ with Bowtie2,
  because Chromap maps the two ends independently and one mate is
  MAPQ-filtered when repeat paralogs are present. With the ``repeat`` or
  ``repeatall`` mapping strategy, Bowtie2 is used automatically regardless of
  the aligner setting. Mapping strategy options are available via
  ``chip_mapping_strategy`` (see `ChIP Mapping Parameters`_ below).

- **For RNA-seq**:
  Duplicate reads are not marked in mRNA-seq by default
  (``rna_deduplicate: none``): without UMIs, PCR and optical duplicates cannot
  be told apart from genuine high-expression reads, so marking them biases
  quantification. UMI-aware deduplication is not implemented. ``pe`` marks
  duplicates of paired-end samples only, and ``all`` also marks single-end
  samples (``--rna-deduplicate pe`` or ``all``; a bare ``--rna-deduplicate`` is
  ``pe``; ``--no-rna-deduplicate`` is ``none``). The old ``false`` and ``true``
  are read as ``none`` and ``pe`` with a warning. Marked reads are left out of
  the coverage tracks and the gene counts, and multi-mapping reads are never
  marked. Paired-end RAMPAGE is always marked; single-end RAMPAGE follows this
  setting.

  Gene counts come from featureCounts, run on the final BAM after duplicate
  marking, so ``rna_deduplicate`` changes the counts that edgeR sees.

- **For sRNA-seq**:
  The default is not NextFlex v3 library preparation. If your data was made
  with this kit, an additional deduplication and trimming step is required.
  Set ``nextflex_v3_deduplication: true`` in the options file. The step removes
  PCR copies, cuts the 4 random nucleotides from each end of a read, and keeps
  inserts of at least ``min_read_length`` (sRNA, default 15 nt). That length is
  the shortest read mapped, with or without NextFlex. With
  ``trimmed_fastqs: true`` the reads go straight to mapping as given, and the
  deduplication does not run (a warning says so). The setting applies to all
  samples, so if you have a mix of library preparations, run the pipeline with
  each kind separately and then rerun with all the samples you want to analyze
  together.

  Structural RNAs are filtered out before ShortStack analysis, which is
  recommended for microRNA and small interfering RNA analysis. The FASTA file is
  derived automatically with Infernal and Rfam (``infernal_threshold``:
  ``"ga"``, the Rfam gathering threshold, by default, or a numeric E-value such
  as ``1e-5`` for more aggressive filtering). Only the Rfam classes listed in
  ``structural_rna_classes.filter`` are depleted. The default is
  ``[rRNA, tRNA, snRNA]``: rRNAs, tRNAs and all snRNAs, snoRNAs included. miRNA
  and other Rfam families are kept. Classes in ``structural_rna_classes.keep``
  are exempt from ``filter``, and ``keep`` wins when a class is in both. Set
  ``filter: []`` to turn depletion off; this replaces the old
  ``structural_rna_depletion: false``, which still works with a deprecation
  warning. To supply your own file, see :ref:`Help RFAM
  <ref-help-structural-rna>`; it is used as given. A pre-built file for Maize is
  available in the ``data/`` folder.

  .. code-block:: yaml

     structural_rna_classes:
       filter: ["rRNA", "tRNA", "snRNA"]
       keep: []

  The default is to only perform *de novo* microRNA identification
  (``--dn_mirna`` argument in ShortStack). To also annotate known microRNAs,
  download the FASTA file from `miRbase <https://www.mirbase.org>`__, filter
  it for your species, and add ``--known_miRNAs <path/to/known_miRNA_file.fa>``
  to the ``shortstack_params`` entry in the options file (it replaces
  ``srna_mapping_params``; the old key stops the run and names the new one).

  The ``--dicermin`` and ``--dicermax`` in ``shortstack_params`` (ShortStack's
  21 and 24 when absent) set the Dicer size range of every ShortStack run, and
  the size classes of the sRNA UpSet plots.

  For small libraries, EPICC raises ShortStack's ``--mincov`` from
  ``shortstack_params`` just enough that a cluster needs at least one read;
  otherwise ShortStack would make each chromosome a single cluster.

  Read sizes for tracks and heatmaps are set separately. One bigwig track is
  made for each size from ``srna_min_size`` to ``srna_max_size``, and
  ``srna_heatmap_sizes`` picks the sizes drawn as heatmap columns:

  - ``srna_max_size`` must be at least ``srna_min_size``.
  - ``srna_min_size`` must be at least the sRNA ``min_read_length`` (unless
    ``trimmed_fastqs`` is true, when it can go down to 1 nt).
  - Each heatmap size must lie within the track sizes and be listed once.

  The run stops at startup if any of these fails. Mapping reads shorter than
  15 nt is not advisable: they align to too many places in the genome.


Main output options
^^^^^^^^^^^^^^^^^^^

- ``full_analysis``: When ``false``, only mapping and bigwigs are produced.
  When ``true`` (default), single-data and combined analyses are also run.

- ``te_analysis``: When ``true``, generates additional heatmaps and metaplots
  over the ``te_file`` annotation. The feature name (4th column of BED, or
  ``ID=`` attribute for GFF3) must be unique. Default is ``false``.

- ``plot_allreps``: When ``true``, all individual replicates are shown on
  heatmaps, metaplots, and browser shots. When ``false`` (default), each
  sample is represented by its merged replicates track.

- ``plot_theme``, ``plot_theme_overrides``, ``plot_order``,
  ``heatmaps_scales``, ``heatmap_target_labels``, ``browser_colors``: the look and column order of
  heatmaps, metaplots and browsers. See :ref:`Plot appearance
  <ref-plot-appearance>`.

- ``upset_allreps`` (default ``false``): in the peak and TSS UpSet plots, one set
  per replicate (``true``) or per sample from merged-replicate peaks (``false``).

- ``srna_upset_allreps`` (default ``true``): in the sRNA cluster UpSet plot, one
  set per library (``true``) or per sample with its replicates pooled
  (``false``). With ``false``, ``srna_upset_require_all_reps`` (default
  ``false``) asks for a cluster to be found as that size class in every
  replicate.

- ``upset_n_intersections`` (default 30, 1 to 500): intersections drawn on each
  UpSet page.

- ``plot_heatmaps`` / ``plot_profiles``: Which heatmaps and metaplots a full
  run draws, by matrix kind: ``regions`` (scaled gene or TE bodies), ``tss`` and
  ``tes``. The default is all three; ``[]`` turns a family off. They are drawn
  on all genes, and on TEs when ``te_analysis`` is true. On large genomes the
  matrices behind the plots are the slow part, and only the matrices for plots
  you ask for are computed. Any single plot can still be made later with
  ``epicc output``. On the command line: ``--heatmaps`` and ``--profiles`` with
  ``all``, ``none`` or a comma list (``--heatmaps none --profiles tss``).

- ``keep_intermediates``: Intermediate file retention after downstream rules
  finish (also ``epicc run --keep-intermediates TIER``). Every tier except
  ``all`` deletes the processed reads once they are aligned, so a later run that
  adds a genome or changes alignment settings downloads and trims the reads
  again. Use ``all``, or ``custom`` with ``keep_trimmed_fastqs: true``, if you
  expect to do that.

  - ``standard`` (default): keeps per-replicate final BAMs; removes trimmed
    FASTQs, merged BAMs, and shifted BAMs.
  - ``none``: removes all intermediates, including final BAMs (most aggressive).
  - ``all``: keeps everything (most disk usage).
  - ``custom``: uses the per-category switches ``keep_trimmed_fastqs``,
    ``keep_final_bams``, ``keep_merged_bams``, ``keep_shifted_bams`` (ATAC
    Tn5-shifted BAMs), ``keep_cx_reports`` (per-replicate CX methylation
    reports; default ``true``; ``false`` removes them from the sample cache at
    the end of a successful run, so a renamed sample extracts again), and
    ``keep_dmc_intermediates`` (links the dmC aligned modBAMs and bedMethyl
    pileups into ``results/mC/dmc/``; ``false`` removes the cached aligned
    modBAM after a successful run, and the pileup stays cached).
    ``keep_trimmed_fastqs`` also covers the sRNA deduplicated and depleted
    reads.
  - See :ref:`The per-sample cache <ref-sample-cache>` for what is kept where.

- ``sample_registration``, ``uid_prefix_length``: see
  :ref:`Sample registration <ref-sample-registration>`.

- ``use_node_tmpdir``: Default ``false``. See
  :ref:`TMPDIR routing <ref-tmpdir-routing>`.

Intermediate input formats
^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``trimmed_fastqs``: When ``false`` (default), trimming is performed from
  raw FASTQs. Set to ``true`` if pre-trimmed FASTQs are provided.

- ``aligned_bams``: When ``true``, the pipeline expects pre-aligned BAM/SAM
  files in the ``Read_files`` column of the sample sheet rather than FASTQs.
  Currently supported for ChIP-seq assays only. No mapping-stats plot is
  available in this mode. Default is ``false``.

  These settings apply to *all* samples in the analysis. If you have a mix of
  raw data and intermediate files, run the pipeline in stages:

  1. Run once for the samples starting from raw data (optionally with
     ``full_analysis: false`` for less output).
  2. Add the samples with existing intermediate files to the sample sheet and
     update the corresponding options.
  3. Run normally again.

Trimming
^^^^^^^^

``quality_threshold``, ``min_read_length``, ``trim_front``, ``adapter1`` and
``adapter2`` set the fastp trimming for each data type: ``ChIP`` (which also
covers CUT&RUN and CUT&Tag), ``RNA``, ``mC``, ``sRNA`` and ``ATAC``. An adapter
set to ``"auto"`` is detected by fastp. Each block can also name an assay
(``CUT_RUN``, ``CUT_TAG``, ``PBAT``, ``RAMPAGE``, ...). That entry then applies
to that assay's samples, and the others keep their data type's value. For
example, CUT&Tag libraries are Tn5-tagmented, so their adapters can differ from
ChIP-seq's:

.. code-block:: yaml

   adapter1:
     ChIP: "auto"
     CUT_TAG: "CTGTCTCTTATACACATCT"

ChIP Mapping Parameters
^^^^^^^^^^^^^^^^^^^^^^^

Set via ``chip_mapping_strategy`` in the options file or
``--chip-mapping-strategy`` (``atac_mapping_strategy`` /
``--atac-mapping-strategy`` for ATAC-seq):

- ``default``: Standard mapping parameters
- ``repeat``: Centromere-specific mapping (more sensitive; forces Bowtie2 regardless of ``chip_aligner``)
- ``repeatall``: Centromere mapping with relaxed MAPQ (forces Bowtie2)
- ``all``: Relaxed mapping parameters

Peak calling
^^^^^^^^^^^^

ChIP peaks are called with MACS2; ``chip_callpeaks.params`` (default
``--keep-dup all --nomodel``, or ``--chip-callpeaks-params``) sets its
parameters, and ``chip_callpeaks.peaktype`` maps IP targets to a default peak
type. CUT&RUN and CUT&Tag use peak-shape-aware defaults: epic2 for ``broad``
and SEACR for ``narrow``, with MACS2 as a fallback for either. Choose with
``cut_callpeaks.broad_caller`` (``epic2``, ``seacr``, ``macs2``) and
``cut_callpeaks.narrow_caller`` (``seacr``, ``macs2``), or
``--cut-broad-caller`` / ``--cut-narrow-caller``. ``cut_callpeaks`` also holds
the per-caller parameters (``epic2_params``, ``seacr_norm``,
``seacr_threshold``, ``macs2_params_pe``, ``macs2_params_se``). SEACR scales
the control to the target by default (``seacr_norm: "norm"``, which SEACR
recommends unless the two are already normalised to each other, for example by
spike-in); set ``"non"`` to skip that. Earlier versions defaulted to ``"non"``.
Changing one caller's settings reruns only that caller's peak calls.

Differential peaks
^^^^^^^^^^^^^^^^^^

Pairs of samples are compared with MAnorm: ChIP pairs that share an IP target and
peak type, and every ATAC pair. ``diffpeaks_params`` holds the MAnorm options. A
pair where both samples are paired-end always runs with ``--pe`` (fragment
centres). A paired-end and single-end pair is compared as single-end reads (the
first mates of the paired-end sample). Each data type gets a summary,
``results/{ChIP,ATAC}/reports/summary_diffpeaks__<analysis_name>__<ref_genome>.txt``,
with the peaks higher in each sample and the unbiased peaks for every pair. A
pair that MAnorm skipped is listed with the reason.

Motifs
^^^^^^

``motifs`` (default ``true``) and ``motifs_allreps`` turn motif analysis on.
``jaspar_db`` is set per genome and ``jaspar_pin_release`` globally (see
:ref:`Finding motifs <ref-motifs-usage>`). The ``motif_params`` block sets
``meme-chip``:

- ``meme_nmotifs`` (default 3): motifs MEME looks for. MEME finds them one at a
  time, so each one adds minutes per peak file.
- ``streme_nmotifs`` (default ``null``, no cap): motifs STREME reports. A value
  of 0 for either count skips that finder.
- ``min_region_size``, ``min_width``, ``max_width``.

Differential expression
^^^^^^^^^^^^^^^^^^^^^^^

``deg_options`` sets how edgeR calls differentially expressed genes between
every pair of sample groups:

.. code-block:: yaml

   deg_options:
     test: "qlf"        # qlf | treat | exact
     fdr: 0.05          # Benjamini-Hochberg adjusted p-value cutoff
     min_log2fc: 1      # minimum |log2 fold change| (1 = 2-fold)
     prior_count: 2     # shrinkage for the fold change on volcano plots

- ``qlf`` (default): quasi-likelihood F-test, then the fold-change cutoff.
- ``treat``: tests against the fold-change cutoff itself, so the FDR already
  accounts for it. It gives fewer, firmer DEGs.
- ``exact``: the classic ``exactTest``, the method EPICC used before.

A gene is called when its FDR is at most ``fdr`` and its absolute log2 fold
change is at least ``min_log2fc``. Each comparison also gets a volcano plot. Its
x axis is the log2 fold change shrunk with ``prior_count``; the tables keep the
tested fold change. Every test needs replicates: at least one sample group must
have two libraries, since edgeR estimates its dispersions from them, and the run
stops otherwise.

``srna_deg_options`` takes the same keys for differential sRNA clusters. Any key
it leaves out follows ``deg_options``. On the command line (``epicc run``,
``validate`` and ``output``): ``--deg-test``, ``--deg-fdr``,
``--deg-min-log2fc``, and ``--srna-deg-test``, ``--srna-deg-fdr``,
``--srna-deg-min-log2fc``.

DMRs parameters
^^^^^^^^^^^^^^^

DNA methylation data is analyzed per context. The active contexts are
controlled by ``methylation_contexts`` (default: ``["CG", "CHG", "CHH"]``, or
``--methylation-contexts CG,CHG,CHH``). This option gates per-context
bigwigs, DMR calls, and PCA plots.

For animal genomes where non-CpG methylation is negligible, set:

.. code-block:: yaml

   methylation_contexts: ["CG"]

to skip empty CHG/CHH outputs. Subcontexts (CAG, CAA, etc.) are not yet
supported.

Two DMR callers are available for Bismark-aligned samples, selected with
``dmr_caller`` (or ``--dmr-caller``):

- ``metilene`` (default): C++ binary segmentation, multi-threaded and
  significantly faster than DMRcaller on high-coverage replicate data.
- ``dmrcaller``: R/Bioconductor
  `DMRcaller <https://www.bioconductor.org/packages/release/bioc/html/DMRcaller.html>`__
  (DOI: 10.18129/B9.bioc.DMRcaller), using ``computeDMRsReplicates`` with beta
  regression and replicate variance. Slower on real data; use it when you want
  the beta-regression model. Pair-context jobs run serially (one chromosome
  at a time), so high-coverage multi-replicate pairs can take 1-4 hours.

dmC samples use ``dmc_dmr_method`` (default ``"dmrcaller"``; ``"modkit"`` is
experimental and only valid for dmC versus dmC comparisons) regardless of
``dmr_caller``.

``methylation_contexts`` covers every mC assay, dmC included. Most Oxford
Nanopore basecalling models (Dorado's ``5mCG_5hmCG``) call CpG only. A dmC
sample with no call in a listed context stops at the bedMethyl conversion, and
the message names the setting. Either list only the contexts the calls cover
(``["CG"]``), or call the reads with an all-context model (Dorado's
``5mC_5hmC``).

Thresholds are set in the ``dmr_thresholds:`` block. Defaults are tuned for
Arabidopsis leaves (`Catoni et al. 2018
<https://academic.oup.com/nar/article/46/19/e114/5050634>`__); methylation
varies widely across species and tissues (e.g. maize CHH is very low; pollen
differs from leaf), so adjust as needed. Omit a key to use its default.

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

``min_diff``, ``min_cytosines``, ``q_value`` and ``min_size`` apply to both
callers; ``bin_size``, ``min_gap`` and ``min_reads`` are DMRcaller-only, and
``maxdist``, ``valley`` and ``maxseg`` are metilene-only. Each caller ignores
the other's keys. ``q_value`` is applied to DMRcaller's BH-adjusted p-value and
to metilene's q-value column. For metilene, ``min_size`` is applied after
calling as ``(end - start) >= min_size``.

To estimate ``min_diff`` from the data instead, set ``min_diff: "auto"``
(string). For each comparison pair and context, a calibration step first
computes ``sigma_n`` x σ, where σ is the standard deviation of the
per-position between-group methylation difference. The threshold scales with
baseline methylation (CG is highly methylated, so a higher threshold; CHH is
near zero, so a lower one) and is floored at 0.05. Tune ``sigma_n`` (default
3.0) to tighten or relax sensitivity. ``auto`` is recommended outside
Arabidopsis leaf tissue.

Each threshold has a command-line override:

.. code-block:: bash

   epicc run --samples my_samples.tsv --dmr-caller metilene \
     --dmr-min-diff CG=0.3,CHG=0.2,CHH=0.1 --dmr-min-cytosines 5 --dmr-q-value 0.01

``--dmr-min-diff`` accepts ``auto``, a single value applied to all contexts
(e.g. ``0.2``), or per-context values. ``--dmr-sigma-n`` sets ``sigma_n``.

A custom parameter sweep mode is available. Toggle ``custom_script_dmrs: true``
in the options file to use it (``workflow/scripts/R_call_DMRs_custom.R``; slower
and more resource intensive).

Plotting options
----------------


.. _ref-resources-profiles:

Resources and Profiles
======================

Summary
-------

Resources are pre-defined based on conservative values for optimal
time/resource requirements. Review and adjust them to your system before
running:

- Rule-specific resource requirements: in ``profiles/default/config.yaml``
  (the workflow profile, passed automatically; override with
  ``epicc run --workflow-profile DIR``)
- Cluster execution settings: in the profile for your scheduler
  (e.g. ``profiles/slurm/config.yaml`` for SLURM)

Rule-specific resource requirements
------------------------------------

Each rule is bound to a resource tier in the ``set-resources:`` block of
``profiles/default/config.yaml``, with thread counts under ``set-threads:``.
A tier defines memory (in MB) and a runtime, for example:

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

Cluster profiles override these values: ``set-resources:`` and
``set-threads:`` in a cluster profile take precedence over the workflow
profile, so site-specific tuning is additive.

Profiles
--------

The following profiles are included under ``profiles/``:

- ``default/`` — workflow-level per-rule resource and thread defaults (used automatically)
- ``slurm/`` — SLURM cluster (sbatch) template
- ``uge/`` — UGE/SGE cluster (qsub) template

Pass the cluster profile via ``epicc run --profile profiles/slurm``. If
``--profile`` and ``--cores`` are both omitted, ``epicc`` uses
``profiles/slurm`` when ``sbatch`` is available and otherwise runs locally on
half of the available cores.

To keep a site profile outside the repository (the usual choice for
conda-installed copies, and for sharing one profile across projects), install
a template with ``epicc init-profile``:

.. code-block:: bash

   epicc init-profile slurm my-cluster    # SLURM
   epicc init-profile uge my-cluster      # UGE/SGE

This copies the template to ``~/.config/snakemake/my-cluster/config.yaml``.
The lines marked ``EDIT:`` are commented out: uncomment and fill in the ones
your cluster needs (the SLURM account, if your cluster requires one), adjust
per-rule resources if needed, and run with ``--profile my-cluster``. Use
``--force`` to overwrite an existing profile. A placeholder left in a commented
line does nothing; ``epicc`` only stops, before submitting anything, if you
uncomment a line without replacing its ``<your-...>`` value.

The shipped SLURM profile sets:

- ``jobs: 16`` — number of concurrent cluster jobs
- ``retries: 1`` — absorbs transient SLURM control-plane glitches and rare
  port collisions in the pooled-fallback DMR path. Keep ``retries`` at 1 or
  higher in site profiles derived from it.
- ``slurm-requeue: true`` — leaves node failures and preemption to SLURM's
  requeue, so the plugin keeps tracking the job under its original ID. Without
  it, on a cluster with ``JobRequeue=1``, a ``NODE_FAIL`` is reported as a
  failure and ``retries`` submits a second copy while SLURM's requeued one
  runs; the two overwrite each other's outputs. Do not use
  ``slurm-no-requeue``: a preempted job is then cancelled and the plugin waits
  on it indefinitely.
- ``default-resources: runtime="1h"`` — fallback wall time (60 minutes) for a
  rule that does not declare its own. Rules override it with their own
  ``runtime``; raise it, or add per-rule overrides under ``set-resources``, if
  your cluster has tighter limits or longer jobs.

Memory units are in MB. If you need a Quality-of-Service (QoS) setting or other
site-specific sbatch flags for specific rules, add
``slurm_extra: "'--qos=<your_qos>'"`` under the relevant rule in
``set-resources:`` within the profile.

Run ``epicc run`` from a login or development node, not from inside an
``sbatch`` job. Under an allocation, ``snakemake-executor-plugin-slurm``
deletes every ``SLURM_*`` environment variable, including ``SLURM_CONF``, and
on clusters where that variable is the only route to ``slurm.conf`` every
submitted job then fails with ``srun: fatal: Could not establish a
configuration source``. If submitting from within a job is unavoidable, restore
the path with ``precommand: 'export SLURM_CONF=/path/to/slurm.conf'`` in the
profile. A second, independent cause is
``snakemake-executor-plugin-slurm-jobstep`` 0.6.1, which strips ``SLURM_CONF``
inside the job wherever the run was launched; ``config/epicc-env.txt`` pins the
plugin below that release. To fix an existing environment:

.. code-block:: bash

   conda install -n epicc 'snakemake-executor-plugin-slurm-jobstep<0.6.1'

If conda environment creation fails inside allocations on your cluster, build
the environments first from the login node (see :ref:`Pre-building
environments <ref-build-envs>`) and then launch from the login node as well.

For schedulers not covered by the included profiles, copy the closest existing
profile, adapt it for your site, and install the corresponding Snakemake
executor plugin (see `executor plugin catalog <https://snakemake.github.io/snakemake-plugin-catalog/index.html>`__).

Temporary files are routed to the project filesystem by default; see
:ref:`TMPDIR routing <ref-tmpdir-routing>`.


In-line customization
======================

.. _ref-named-overrides:

Commonly tuned options have named ``epicc run`` / ``epicc validate`` flags that
override the options file: ``--chip-aligner``, ``--atac-aligner``,
``--chip-mapping-strategy``, ``--atac-mapping-strategy``,
``--[no-]full-analysis``, ``--[no-]te-analysis``, ``--[no-]go``,
``--rna-deduplicate``, ``--methylation-contexts``, ``--dmr-caller``,
``--dmr-min-diff``, ``--dmr-min-cytosines``, ``--dmr-q-value``,
``--dmr-sigma-n``, ``--chip-callpeaks-params``, ``--cut-broad-caller``,
``--cut-narrow-caller``, ``--analysis-name``, ``--ref-genome``, ``--te-file``,
``--deg-test``, ``--deg-fdr``, ``--deg-min-log2fc``, the ``--srna-deg-*``
equivalents, ``--heatmaps``, ``--profiles`` and ``--jaspar-db``. Nested settings (``dmr_thresholds.*``,
``chip_callpeaks.params``, ``cut_callpeaks.*``) are applied through a temporary
merged config file, so sibling keys not given on the command line keep the
values from the options file.

Any other configuration option can be overridden by passing it after ``--`` to
``epicc run``, using Snakemake's ``--config`` flag:

.. code-block:: bash

   epicc run --samples config/my_samples.tsv -- --config chip_mapping_strategy="repeatall"


Full list of options
====================

- 
