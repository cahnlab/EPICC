=====
Usage
=====

This page explains how to start EPICC and what each of its commands does. It starts with the few commands most analyses need, then describes each command in turn. The last section, :ref:`Advanced topics <ref-advanced-topics>`, explains what EPICC does behind the scenes; you do not need it for a first run.


.. _ref-quick-start:

Quick start
===========

Before you start, you need:

- EPICC installed, with the ``epicc`` command on your PATH (see :doc:`installation`);
- a sample file, ``my_samples.tsv``, listing your samples, and an options file, ``my_options.yaml``, with your settings and reference genomes (see :doc:`configuration`; the `EPICC builder <https://cahnlab.github.io/EPICC/>`__ makes both).

Type the commands below in a terminal: in the EPICC folder if you cloned EPICC, or in the folder of your project if you installed it with conda.

1. **Check your files.** This reads both files, reports any mistake, and works out every step of the analysis without running any:

   .. code-block:: bash

      epicc validate --options my_options.yaml --samples my_samples.tsv

   When everything is right, it ends with ``EPICC: Validation passed.`` See :ref:`epicc validate <ref-epicc-validate>`.

2. **Start the analysis.** On your own computer, give the number of processor cores to use:

   .. code-block:: bash

      epicc run --options my_options.yaml --samples my_samples.tsv --cores 8

   On a SLURM cluster, start it from a login node and give the cluster profile instead, so each step is sent as a job of its own:

   .. code-block:: bash

      epicc run --options my_options.yaml --samples my_samples.tsv --profile profiles/slurm

   With EPICC installed by conda, make a profile first with :ref:`epicc init-profile <ref-epicc-init-profile>`, and give its name in place of ``profiles/slurm``. See also :ref:`epicc run <ref-running-pipeline>`.

3. **Read the results** in the ``results/`` folder (see :doc:`output`).

If a run stops (an error, a closed terminal, a job killed on the cluster), fix the cause and type the same command again: the steps already finished are kept, and only the rest runs. If it refuses to start because the folder is locked, see :ref:`epicc unlock <ref-epicc-unlock>`.


.. _ref-epicc-command:

The ``epicc`` command
=====================

``epicc`` runs the pipeline through Snakemake and checks your files before it starts. Its subcommands:

.. list-table::
   :header-rows: 1
   :widths: auto

   * - Subcommand
     - Use
   * - ``init-profile``
     - Set up a cluster profile.
   * - ``validate``
     - Check the sample and options files, and show what a run would do.
   * - ``run``
     - Run the analysis.
   * - ``output``
     - Make a plot or analysis on your own genes or regions.
   * - ``unlock``
     - Unlock the folder after an interrupted run.
   * - ``clean``
     - Remove files EPICC no longer needs.
   * - ``register``
     - Look up the samples' inputs without running anything.
   * - ``cache status``
     - List what is stored for each sample.
   * - ``perf``
     - Report how long each step of a run took.

``epicc <subcommand> --help`` lists the options of each. ``epicc --version`` shows the version of EPICC and, in a clone, the commit it is at.

**File paths.** A file named on the command line (``--options``, ``--samples``, ``--output-dir``, ``--input-file``, ...) is looked for from the folder you type the command in. A file named inside the options file (``sample_file``, ``output_dir``, the genome ``*_file`` fields) is looked for from the EPICC folder, as are the defaults (``results``, ``genomes``); with a copy of EPICC installed by conda, from the folder you type the command in. ``--profile`` is passed on as it is, since it can be the name of a profile. Absolute paths (starting with ``/``) work everywhere.

**Snakemake options.** Anything after a lone ``--`` is passed to `Snakemake <https://snakemake.readthedocs.io/en/stable/>`__ as it is, for example ``epicc run ... -- --resources mem_mb=64000``. Calling ``snakemake`` yourself also works, but skips EPICC's checks.


.. _ref-epicc-init-profile:

``epicc init-profile``
======================

You need a profile only to run EPICC on a cluster. A profile is a small file telling Snakemake how to send jobs to the cluster's scheduler: which scheduler it is, how many jobs may run at once, and settings of your site such as the account or the partition (queue).

EPICC comes with two profiles: ``profiles/slurm`` for SLURM clusters (``sbatch``) and ``profiles/uge`` for UGE or Grid Engine clusters (``qsub``). If you cloned EPICC, read the one for your cluster, adapt it, and use it with ``--profile profiles/slurm``.

``epicc init-profile`` copies one of them to your home folder, where it serves every project and survives an update of EPICC. Use it when EPICC was installed with conda, or to share one profile between several projects:

.. code-block:: bash

   epicc init-profile slurm mycluster

This writes ``~/.config/snakemake/mycluster/config.yaml``. Edit it (look at the lines marked ``EDIT:``), then run with ``--profile mycluster``. The name is optional and defaults to the type (``slurm`` or ``uge``). ``--force`` replaces a profile of the same name.

See :ref:`Resources and Profiles <ref-resources-profiles>` for how to set each step's memory, time and threads.


.. _ref-epicc-validate:

``epicc validate``
==================

``epicc validate`` checks your files and shows what a run would do, without running anything. Run it before every long run:

.. code-block:: bash

   epicc validate --options my_options.yaml --samples my_samples.tsv

It checks the options file and the sample file, reports the mistakes it finds, then works out all the steps of the run (a Snakemake *dry-run*) and lists them. When everything is right, it ends with ``EPICC: Validation passed.``

``epicc validate`` takes the same options as ``epicc run``, so you can check the command you are about to run by writing ``validate`` in place of ``run``. With ``--target``, ``--until``, ``--forcerun`` or ``--no-rerun-incomplete``, the dry-run, the graphs and ``--build-envs`` cover the same jobs as the run with that command line.

To see the steps as a graph, add ``--dag dag.png`` (every job) or ``--rulegraph rules.png`` (one box per kind of step). The format comes from the file extension; ``png``, ``svg`` and ``pdf`` need Graphviz (the ``dot`` command).

If an earlier run left the folder locked (see :ref:`epicc unlock <ref-epicc-unlock>`), ``epicc validate`` still runs, and says after ``EPICC: Validation passed.`` that ``epicc run`` would refuse to start and how to unlock. It accepts ``--auto-unlock``, so a run's command line can be checked unchanged, but never removes the lock itself, since a run may still be active.

.. _ref-build-envs:

Installing the software before a run
------------------------------------

Each step of EPICC runs its tools in a conda environment of its own, which Snakemake installs the first time the step runs. On some clusters, installing an environment fails from inside a job, while the same command works from a login node. If you start ``epicc run`` from inside a job (for example with ``sbatch``), install every environment first from a login node:

.. code-block:: bash

   epicc validate --build-envs --options my_options.yaml --samples my_samples.tsv

This checks your files as above, then installs the environments into ``.snakemake/conda/``, where later runs find them. Even then, it is best to start the run itself from the login node (see :ref:`Resources and Profiles <ref-resources-profiles>`).


.. _ref-running-pipeline:

``epicc run``
=============

``epicc run`` runs the analysis: it prepares the reference genomes, processes each sample, then makes the analyses and plots that combine them. Steps whose results already exist and are up to date are not run again, so the same command can be typed again to finish a run that stopped, or after adding samples.

Running on your computer
------------------------

.. code-block:: bash

   epicc run --options my_options.yaml --samples my_samples.tsv --cores 12

``--cores`` is how many processor cores EPICC may use at once (default: half of the machine's). A local run is also limited to the machine's memory (inside a SLURM job, to the job's memory): steps that together would need more wait for each other, and a step asking for more than there is gets what there is. To set another limit, pass it to Snakemake: ``epicc run ... -- --resources mem_mb=64000``. Other resources given there without ``mem_mb`` get the machine's memory added. A run sent to a cluster with ``-- --executor ...`` instead of a profile gets no limit.

.. _ref-running-cluster:

Running on a cluster
--------------------

On a SLURM cluster:

.. code-block:: bash

   epicc run --options my_options.yaml --samples my_samples.tsv --profile profiles/slurm

On a UGE cluster (``qsub``), use ``--profile profiles/uge``. These two folders are found only in a clone. With EPICC installed by conda, make a profile first with ``epicc init-profile slurm mycluster`` (or ``uge``), and give its name: ``--profile mycluster``. Read and adapt the profile to your cluster before the first run (see :ref:`epicc init-profile <ref-epicc-init-profile>`).

Start cluster runs from a login or development node, not from inside a job: ``epicc`` stays running to send the jobs and follow them. A run can take hours, so write its messages to a file and keep it running in the background:

.. code-block:: bash

   epicc run --options my_options.yaml --samples my_samples.tsv --profile profiles/slurm > epicc.log 2>&1 &

(``nohup``, ``screen`` or ``tmux`` keep it running after you log out; see :ref:`faq-turn-off`.)

When you give neither ``--profile`` nor ``--cores``, ``epicc run`` uses ``profiles/slurm`` if the ``sbatch`` command exists, and otherwise runs on your computer with half of its cores. When you give both, ``--profile`` is used and ``--cores`` is ignored, without a message; to run on the node you are on, give ``--cores`` alone.

The memory, time and threads of each step come from ``profiles/default``. To change them for some steps, add ``set-resources:`` or ``set-threads:`` entries to your profile; they are merged over the defaults setting by setting, so a profile that sets only ``runtime: "4d"`` for one step keeps that step's default memory and threads. Memory may be given as ``mem`` with a unit (``mem: 20GB``) or as ``mem_mb`` in megabytes; either one replaces the default memory of that step, and the same holds for ``disk`` and ``disk_mb`` (see :ref:`Resources and Profiles <ref-resources-profiles>`). For one run, the same can be given after ``--``: ``epicc run ... -- --set-resources summarize_tracks_pca:runtime=720 --set-threads align_chip=8`` is merged over the defaults and the profile in the same way. An entry for a step EPICC does not have, such as a typo, stops the run, with a message naming it and where to fix it (the profile, or the command line). So does a step given one value instead of its settings (``align_chip: 20000``): write each setting on its own line under the step (``mem_mb: 20000``).

Main options
------------

- ``--options my_options.yaml``: the options file (default: ``config/epicc-options.yaml``).
- ``--samples my_samples.tsv``: the sample file (overrides ``sample_file`` of the options file).
- ``--cores N`` or ``--profile DIR``, one or the other: ``--cores`` runs on your computer with ``N`` cores; ``--profile`` sends the steps to a cluster with that profile (a folder, or the name of one made by ``epicc init-profile``).
- ``--workflow-profile DIR``: the memory, time and threads of each step (default: ``profiles/default``).
- ``--output-dir DIR``: where results go (default: ``results``).
- ``--genome-dir DIR``: where the prepared reference genomes go (default: ``genomes``).
- ``--analysis-name NAME``: the name of the analysis (``analysis_name``), part of the name of every combined output. It must not contain ``__``, ``/``, spaces or shell-special characters, or start or end with ``_``.
- ``--ref-genome GENOME``: analyse only the samples of ``GENOME``. The other genomes of the sample file are skipped and need no entry in the options file.
- ``--keep-intermediates TIER``: which intermediate files to keep: ``none``, ``standard`` (default), ``custom`` or ``all``. Every tier but ``all`` deletes the processed reads once they are aligned. If you may add a reference genome or change alignment settings in a later run, use ``all``, or ``custom`` with ``keep_trimmed_fastqs: true``; otherwise that run downloads, trims and aligns every sample again.
- ``--te-file PATH``: a TE annotation (``.bed(.gz)`` or ``.gff3(.gz)``, a file or a URL) used instead of the genome's ``te_file`` for this run, for ``--ref-genome`` or for the only genome of the sample file. Its outputs carry a tag taken from the file name, so nothing is overwritten and nothing reruns when you switch back. Combine it with ``--te-analysis``.
- ``--force-bam-realign`` / ``--no-force-bam-realign``: start BAM samples new to the output folder from their reads instead of using their alignment as it is (see :ref:`BAM inputs <ref-bam-inputs>`).
- ``--registration {on,offline,off}`` and ``--hash-local-inputs`` / ``--no-hash-local-inputs``: how input files are looked up (see :ref:`Sample registration <ref-sample-registration>`).
- ``--use-node-tmpdir``: where temporary files go (see :ref:`Temporary files <ref-tmpdir-routing>`).
- ``--verbose`` / ``-v`` prints the command of each step; ``--quiet`` / ``-q`` prints less.
- ``-- SNAKEMAKE_ARGS``: anything after ``--`` is passed to Snakemake as it is.

Changing a setting for one run
------------------------------

These options change a setting of the options file for one run, without editing the file. ``epicc validate`` takes them too, and ``epicc output`` those that change how the data are computed or plotted. :ref:`Named overrides <ref-named-overrides>` in the Configuration page explains each setting.

- Aligners: ``--chip-aligner {bowtie2,chromap}``, ``--atac-aligner {bowtie2,chromap}``, ``--chip-mapping-strategy STRATEGY``, ``--atac-mapping-strategy STRATEGY`` (``default``, ``repeat``, ``repeatall``, ``all``).
- What the analysis includes: ``--full-analysis`` / ``--no-full-analysis``, ``--te-analysis`` / ``--no-te-analysis``, ``--go`` / ``--no-go``, ``--heatmaps KINDS`` and ``--profiles KINDS`` (which heatmaps and metaplots to draw: ``all``, ``none``, or some of ``regions,tss,tes``).
- RNA-seq: ``--rna-deduplicate {none,pe,all}`` (the flag alone means ``pe``) / ``--no-rna-deduplicate``; ``--deg-test {qlf,treat,exact}``, ``--deg-fdr FDR``, ``--deg-min-log2fc L`` for differentially expressed genes, and ``--srna-deg-test``, ``--srna-deg-fdr``, ``--srna-deg-min-log2fc``, ``--srna-deg-normalization {tmm,mapped_reads}`` for sRNA clusters.
- Methylation: ``--methylation-contexts CONTEXTS`` (for example ``CG``; default ``CG,CHG,CHH``), ``--dmr-caller {metilene,dmrcaller}``, ``--dmr-min-diff SPEC`` (``auto``, one number for all contexts such as ``0.2``, or ``CG=0.3,CHG=0.2,CHH=0.1``), ``--dmr-min-cytosines N``, ``--dmr-q-value Q``, ``--dmr-sigma-n N``.
- Peak calling: ``--chip-callpeaks-params STR`` (MACS2 parameters for ChIP-seq), ``--cut-broad-caller {epic2,seacr,macs2}``, ``--cut-narrow-caller {seacr,macs2}``, ``--pseudorep-control {matched,halves,full}`` (see :ref:`Peak calling <ref-peak-calling>`).
- Databases: ``--jaspar-db VALUE`` or ``--jaspar-db GENOME1=VALUE1,GENOME2=VALUE2`` and ``--[no-]jaspar-pin-release`` for motifs (see :ref:`Finding motifs <ref-motifs-usage>`); ``--[no-]rfam-pin-release`` for structural RNAs (see :ref:`Small RNA processing <ref-srna-processing>`).
- Plot looks: ``--heatmap-colors KEY=MAP,...``, ``--browser-colors KEY=VALUE,...``, ``--heatmaps-scales {type,sample,default,shared}``, ``--[no-]heatmap-profile``, ``--plot-group-by {mark,sample}``, ``--sample-order ORDER``, ``--mark-order ORDER`` (see :ref:`Plot appearance <ref-plot-appearance>`).

Running part of the analysis
----------------------------

``--target`` makes only part of the analysis:

- ``map_only``: aligns every sample and makes its quality reports and mapping statistics (see :ref:`Quality control <ref-output-qc>`), nothing more.

  .. code-block:: bash

     epicc run --options my_options.yaml --samples my_samples.tsv --target map_only

- ``coverage_chip``: makes the coverage tracks (bigwig files) of every ChIP-seq, CUT&RUN and CUT&Tag sample (see :ref:`ChIP-seq, CUT&RUN, and CUT&Tag <ref-output-chip>` in the Output page). The bin size is 1 bp unless ``chip_tracks: binsize:`` sets another.

  .. code-block:: bash

     epicc run --options my_options.yaml --samples my_samples.tsv --target coverage_chip

  To make them with 10 bp bins for this run only, pass the bin size to Snakemake after ``--`` (or set ``binsize: 10`` under ``chip_tracks:`` in the options file):

  .. code-block:: bash

     epicc run --options my_options.yaml --samples my_samples.tsv --target coverage_chip -- --config 'chip_tracks={binsize: 10}'

Two more options act on single steps: ``--until STEP`` stops after that step, and ``--forcerun STEP [STEP ...]`` runs those steps again even if their results are up to date. A ``--forcerun`` (or ``--until``) also given after ``--`` is added to this one rather than replacing it.

.. _ref-rerun-analysis:

Rerunning an analysis
---------------------

EPICC reruns what a change affects: after you edit the options file or the sample file, the next run redoes the steps whose settings or samples changed, and only those.

To make one file again, name it after ``--`` with ``--force``:

.. code-block:: bash

   epicc run --options my_options.yaml --samples my_samples.tsv -- results/combined/plots/srna_sizes_stats_myanalysis_sRNA.pdf --force

To redo the combined analyses (not the per-sample steps), delete the checkpoint files in ``results/combined/chkpts/`` and the data type's ``results/<env>/chkpts/<env>_analysis__<analysis_name>__<ref_genome>.done``. ``epicc clean --intermediates`` deletes every checkpoint file, so the next run repeats all the analyses.

If a run was interrupted, the next one redoes the steps that were cut off; ``--no-rerun-incomplete`` skips them instead. If it refuses to start because the folder is locked, see :ref:`epicc unlock <ref-epicc-unlock>`.


.. _ref-additional-output:

``epicc output``
================

``epicc output`` makes one plot or analysis on a file of your own: a list of genes, or a BED file of regions. After ``epicc run``, it reuses the run's results, so only what the new plot or analysis needs is computed. This way, a file generated by ``epicc run`` (e.g. DEGs, peaks, DMRs or sRNA clusters) can be used as the ``--input-file`` for additional analyses. It can also be run first, without ``epicc run``, as long as the input file exists: it then makes everything the plot needs (downloads, alignments, tracks).

.. code-block:: bash

   epicc output --plot-type TYPE --input-file FILE --plot-label LABEL --ref-genome GENOME [options]

- ``--plot-type``: what to make, one of the types below.
- ``--input-file``: your genes or regions, compressed (``.gz``) or not.
- ``--plot-label``: a name for the outputs, without spaces or ``__`` (default: the input file's name without its extension, ``.bed`` or ``.txt.gz`` for example, and with ``_`` in place of what a name can't hold; see :ref:`the rules for names <ref-names>`).
- ``--ref-genome``: the genome of your genes or regions.
- ``--dry-run``: show what would be made, without making it.

Give it the same ``--options`` and ``--samples`` as the run, and the same options for one run that change how the data are computed (``--chip-aligner``, ``--rna-deduplicate``, ``--dmr-caller``, ...; see `Changing a setting for one run`_): with other settings, it would compute the data again. It takes all of them, except those that only choose what a full run makes (``--full-analysis``, ``--te-analysis``, ``--go``, ``--heatmaps``, ``--profiles``). A ``-- --config key=value`` (mind the first ``--``) is combined with the settings ``epicc output`` passes itself.

.. list-table::
   :header-rows: 1
   :widths: auto

   * - ``--plot-type``
     - Makes
   * - ``heatmap``
     - A heatmap of every sample's signal over your regions (`Plotting a heatmap on target regions`_).
   * - ``metaplot``
     - Average profiles of every sample over your regions (`Plotting metaplot profiles on target regions`_).
   * - ``browser``
     - Genome browser views of your regions (`Plotting browser screenshots on target regions`_).
   * - ``rnaseq-histogram``
     - The expression of your genes in every sample (`Plotting RNA-seq expression levels on target genes`_).
   * - ``go``
     - A Gene Ontology enrichment of your genes (`Performing GO analysis on target genes`_).
   * - ``motifs``
     - The DNA motifs enriched in your regions (`Finding motifs on target regions`_).
   * - ``srna-clusters``
     - A differential analysis of small RNAs on your regions (`Performing sRNA differential analysis on target regions`_).


Plotting a heatmap on target regions
------------------------------------

Given a BED file, plots a heatmap: one column per sample, one row per region (:ref:`example <fig-heatmap>`).

.. code-block:: bash

   epicc output --plot-type heatmap \
     --input-file my_regions.bed \
     --plot-label interesting_genes \
     --ref-genome ColCEN \
     --matrix regions \
     --env all

The file is a BED file: chromosome, start, end, and optionally a name, a score and a strand, separated by tabs. A header line is optional. EPICC ships an example on the ColCEN genome, ``data/example_target_genes.bed``, which starts with:

.. literalinclude:: ../../data/example_target_genes.bed
   :language: text
   :lines: 1-3

- ``--matrix`` is ``regions`` (each region scaled to one length), ``tss`` (centred on the start of each region, read on its strand: the transcription start site of a gene) or ``tes`` (centred on its end, read the same way).
- ``--env`` picks the data types: ``all`` puts every data type in one figure (the heatmap a full run makes); ``most`` all but methylation; ``mC``, ``mCG``, ``mCHG`` or ``mCHH`` methylation only; or one of ``ChIP``, ``ATAC``, ``RNA``, ``sRNA``.
- Several BED files joined by commas (``--input-file genes_up.bed,genes_down.bed``) are drawn as groups of rows in one heatmap, in the order given (the first on top), each sorted on its own. A group is named after its file, without the BED extension, and the plot label defaults to those names joined by ``_``. ``--region-labels "Up genes,Down genes"`` names the groups instead, one per file in the same order. Two groups with one name, and a name with a comma, are refused.
- In the BED file, comment lines (``#``, and UCSC ``track`` and ``browser`` lines) are skipped, and a first line that is not a BED row is read as a header. A file where every region has 12 columns (BED12) keeps them, so ``--metagene`` in ``heatmaps.<kind>.base`` scales over the exons; any other file is read as BED6.

The Output page has :ref:`an example of two groups of regions <fig-heatmap-regions>`, with its command.

With ``--env all``, every sample sits in one figure with one row order. ChIP, ATAC, RNA and sRNA columns are smoothed; methylation columns are drawn as blocks, with cytosines without coverage in grey. Rows are sorted on the non-methylation columns, so methylation is read against the other marks; to sort on methylation itself, make the methylation heatmap with ``--env mC``. A full run makes these heatmaps of every data type, one per kind of matrix (``regions``, ``tss`` and ``tes``), on all genes, and on TEs when ``te_analysis`` is true (see :ref:`Heatmaps and metaplots <ref-output-heatmaps>` in the Output page).

Above each column, the average profile of each group of rows is drawn. ``--no-heatmap-profile`` leaves it out.

**Scales.** ``heatmaps_scales`` sets which columns share a colour scale and how its limits are set (``--heatmaps-scales`` for one plot):

- ``"type"`` (used unless you set another): one scale per mark (each ChIP mark, ATAC, RNA-seq, RAMPAGE, each sRNA size, each methylation context), from the 10th to the 90th percentile of its columns. Methylation columns, which have cytosines without coverage, go from 0 to ``heat_mcg``, ``heat_mchg`` or ``heat_mchh``.
- ``"sample"``: one scale per sample, set the same way.
- ``"shared"``: one scale for every column, set the same way as deeptools (from the 1st to the 98th percentile of its values).
- ``"default"``: one scale per data type (all ChIP marks together, all sRNA sizes together, each methylation context apart), using deeptools calculations. For tracks with missing values (e.g. methylation), the scale spans the whole range of the values.


To fix a colour scale yourself, give ``--heatmap-plot-range KEY=MIN:MAX,...``. A key is a data type (``ChIP``, ``ATAC``, ``RNAseq``, ``RAMPAGE``, ``sRNA``, ``mCG``, ...) or one mark (an IP target, ``sRNA_24nt``), which wins over its type: ``--heatmap-plot-range ATAC=0:1,RNAseq=-5:50``. The option can be repeated, each key once. A key matching no data type or mark of the run gets a warning (keys are case-sensitive). ``--profile-plot-range`` does the same for the y axis of the profiles above the columns. Plot ranges are given only on the ``epicc output`` command line, one plot at a time; an options file that sets ``plot_ranges`` is refused.

The Output page has :ref:`an example <fig-heatmap-options>` with one scale per sample, a fixed range, region labels, a colour map per mark, columns grouped by sample and no profile, with its command.

**Row order.** Rows are sorted by their mean signal (``heatmaps_sort_options: "mean"``); ``"median"`` sorts by median, and ``"no"`` keeps the order of the BED file.

**Strands.** If the BED file has a strand column, RNA-seq and sRNA heatmaps show the signal of each region's own strand, so each sample has one column rather than separate plus and minus columns. Regions with neither ``+`` nor ``-`` (``.`` or ``?``) have no strand of their own and form a group of their own, ``<label>_nostrand``. ``stranded_heatmaps: false`` turns this off.

The window around each region (``before``, ``after``, and ``middle`` for scaled regions) and the bin size (``bs``, and ``bs_mc`` for methylation) are set per kind of matrix under ``heatmaps`` in the options file (see :ref:`Heatmaps and metaplots <ref-heatmap-options>`). See :ref:`Plot appearance <ref-plot-appearance>` for colours and column order.


Plotting metaplot profiles on target regions
--------------------------------------------

Given a BED file, plots the average signal of each sample over the regions. It takes the same options as the heatmap:

.. code-block:: bash

   epicc output --plot-type metaplot \
     --input-file my_regions.bed \
     --plot-label interesting_genes \
     --ref-genome ColCEN \
     --matrix regions \
     --env all

It makes three PDF files (:ref:`examples <fig-metaplot>`):

- ``Profile__``: one panel per sample, with a line per group of regions, told apart by dash pattern. Panels are in rows, one row per mark (or per sample with ``plot_order: {group_by: sample}``), at most 6 per row.
- ``Profile_pergroup__``: one panel per group of regions, with a line per sample and mark; the colour names the sample and the dash pattern the mark. With ``--env all`` or ``mC``, each mark (CG, CHG, CHH, each ChIP mark, ...) has a panel of its own on its own y axis, so marks are never drawn on top of each other, with a line per sample, named once in the legend.
- ``Profile_permark__``: one panel per mark (with ``--env all``, every mark, each methylation context included), with a line per sample and groups of regions told apart by dash pattern.

A full run draws them with ``--env all``, on all genes and on TEs when ``te_analysis`` is true (see :ref:`Heatmaps and metaplots <ref-output-heatmaps>` in the Output page).

Profiles show the mean over the regions (``profiles_scale: "mean"``; ``"median"`` for the median). ``heatmaps_scales`` also sets their y axes: one range per mark under ``"type"``, per sample under ``"sample"``, and one for every panel under ``"shared"``, set the same way as deeptools' ``plotProfile`` (fitted to all the curves, with a 5% margin). Under ``"default"``, each panel fits its own curves, using the same calculation (except ``Profile_pergroup__`` outside ``--env all`` and ``mC``, whose panels fit all their curves together). ``--profile-plot-range KEY=MIN:MAX,...`` fixes the y axis of a data type or mark; a curve going beyond it runs along the panel's edge. The style is lines by default; ``plot_theme_overrides: {profile_type: fill}`` (or ``se``, ``std``) changes it.

The Output page has :ref:`examples on two groups of regions <fig-profile-regions>`, plain and with the ``presentation`` theme, a standard-error band, every replicate and a fixed range, with their commands.


Plotting browser screenshots on target regions
----------------------------------------------

Given a file of regions, draws a genome browser view of each, with every sample's tracks, the genes and the TEs, and puts them together in one PDF (:ref:`example <fig-browser-plot>`).

.. code-block:: bash

   epicc output --plot-type browser \
     --input-file my_regions.bed \
     --plot-label target_loci \
     --ref-genome ColCEN \
     --env all

The regions file has these columns, without ``track`` or ``browser`` lines. The bin size is the length, in bp, over which the signal is averaged: 1 for the finest view, more for a long region. It can't be larger than the region.

+------+-------+------+-------+-----------------+----------------------------+----------------------------+
| Chr  | Start | End  | ID    | Binsize (in bp) | Highlight_starts (optional)| Highlight_widths (optional)|
+======+=======+======+=======+=================+============================+============================+
| chr1 | 1000  | 5000 | Peak1 | 1               | 3000,4000                  | 50,200                     |
+------+-------+------+-------+-----------------+----------------------------+----------------------------+

EPICC ships an example on the ColCEN genome, ``data/example_target_loci.bed``, with two genes and some sequence on each side, the gene itself highlighted:

.. literalinclude:: ../../data/example_target_loci.bed
   :language: text

The two highlight columns are optional: they mark parts of the view with coloured boxes, as many as you list, separated by commas. The first box is blue and the others red. Wider boxes are drawn first, so a box inside another one stays visible. Starts are chromosome positions, not positions within the region. In the example, the view of ``chr1:1000-5000`` gets a blue box over ``chr1:3000-3050`` and a red one over ``chr1:4000-4200``.

- ``--env`` picks the data types: ``all``, ``most`` (all but methylation), or one of ``ChIP``, ``ATAC``, ``RNA``, ``sRNA``, ``mC``.
- The genome's TEs are drawn below the genes (``browser_TE_file: true``, the default); ``false`` leaves them out. ``--te-file PATH`` draws another TE file for this plot, and turns the TE track on.
- ``--extra-tracks a.bed,b.bed`` adds BED files (peaks, DMRs, ...) as rows of their own, named with ``--extra-tracks-labels`` and coloured with ``--extra-tracks-colors``. They replace ``browser_extra_tracks`` of the options file for this plot.
- ``--browser-plot-range KEY=MIN:MAX,...`` fixes the y axis of the tracks of a data type or mark (keys as for the heatmap).

The gene track shows every transcript when there is room. In a region with many genes or isoforms, it shows one model per gene, and then a compact track without names, so the plot is always drawn; such a region takes longer. For track colours, see :ref:`Plot appearance <ref-plot-appearance>`.


Plotting RNA-seq expression levels on target genes
--------------------------------------------------

Given a list of genes, plots their expression in every sample (:ref:`example <fig-rna-exp-level>`), colouring the genes differentially expressed in one sample against the others. It needs the run's differential expression analysis. When no sample has a replicate there is none, and no gene is coloured.

The file has one column of gene IDs, as in the genome's annotation, and an optional second column of names to show, separated by a tab. A header line starting with ``GID`` is optional. EPICC ships an example on the ColCEN genome, ``data/example_target_genes.txt``, which starts with:

.. literalinclude:: ../../data/example_target_genes.txt
   :language: text
   :lines: 1-5

.. code-block:: bash

   epicc output --plot-type rnaseq-histogram \
     --input-file my_genes.txt \
     --plot-label my_genes_of_interest \
     --ref-genome TAIR10

The result is one PDF, ``results/RNA/plots/plot_expression__<analysis_name>__<ref_genome>__<label>.pdf`` (parts of output names are separated by two underscores, ``__``).


.. _ref-new-go-analysis:

Performing GO analysis on target genes
--------------------------------------

Given a list of genes (the same file as for the expression levels, above), tests which Gene Ontology terms are enriched among them. It needs two files you prepare for each genome, ``gaf_file`` and ``gene_info_file`` in the genome's entry; ``GO: true`` is not needed, since it only adds GO analyses to a full run. See :ref:`Gene Ontology analysis <ref-help-go-analysis>` for how to make them.

.. code-block:: bash

   epicc output --plot-type go \
     --input-file my_genes.txt \
     --plot-label my_genes_of_interest \
     --ref-genome ColCEN

The genes are compared with all genes of the genome. To compare them with a smaller set, such as the genes expressed in your experiment, add ``--background expressed_genes.txt``, a tab-separated file whose first column holds gene IDs of the genome's annotation (this sets ``rnaseq_background_file`` for this analysis).

Genes of your list that are not in the background are left out, and the log says how many. The analysis stops, with a message naming the file at fault, when there is nothing to test: the list or the background has no gene, none of the list's genes is in the background (often a list with other gene IDs than the annotation's), or the list holds every gene of the background.

The results are two PDF treemaps (:ref:`examples <ref-go-analysis>`) in ``results/RNA/plots/``, ``topGO__<analysis_name>__<ref_genome>__<label>__BP_treemap.pdf`` (biological process) and ``..._MF_treemap.pdf`` (molecular function), and the enrichment tables in ``results/RNA/GO/``.


.. _ref-motifs-usage:

Finding motifs on target regions
--------------------------------

Given a BED file of regions (such as ``data/example_target_genes.bed``), looks for enriched DNA motifs with the MEME suite and compares them with known motifs of the JASPAR database.

.. code-block:: bash

   epicc output --plot-type motifs \
     --input-file my_regions.bed \
     --plot-label my_regions_of_interest \
     --ref-genome ColCEN

The result is the folder ``results/ChIP/motifs/<label>/`` (:ref:`example <ref-motifs-analysis>`), with a ``meme`` folder and, when motifs were found, a ``tomtom`` folder, as described in the `MEME suite documentation <https://meme-suite.org/meme/index.html>`__. Of a region longer than 500 bp, only the middle 400 bp are used.

A full run also looks for motifs (``motifs: true``, the default) in the peaks of every sample with narrow peaks (transcription factors, and ATAC-seq called narrow), and in its IDR peaks when it has two replicates or more. ``motifs_allreps: true`` adds the peaks of each replicate.

**The JASPAR database.** Motifs are compared with JASPAR's CORE non-redundant collection, chosen per genome with ``genomes.<GENOME>.jaspar_db``:

- ``auto`` (default, also when blank): the JASPAR group of the genome's species, found from its NCBI taxonomy: ``plants``, ``fungi``, ``insects``, ``nematodes``, ``urochordates`` or ``vertebrates``. A species in none of them gets the collection of all species, with a warning.
- a group name, or ``all`` for the collection of all species;
- a URL or a MEME motif file of your own.

The files are downloaded once into ``genomes/JASPAR/`` and shared by the genomes of one group, so a run over several species needs nothing more. ``--jaspar-db`` sets the database for one run, for every genome (``--jaspar-db plants``) or genome by genome (``--jaspar-db ColCEN=plants,Hsapiens=vertebrates``). If the taxonomy lookup fails (NCBI unreachable), that step fails and the next run tries again; a TaxId NCBI does not know stops the run and names ``ncbi_taxid``.

The release is JASPAR 2026 (``jaspar_pin_release: true``). ``false``, or ``--no-jaspar-pin-release``, takes the latest release instead; a new release reruns the motif comparison of every motif analysis.


Performing sRNA differential analysis on target regions
-------------------------------------------------------

Given a file of regions, counts the small RNAs of every sample on these regions with ShortStack, then tests which regions differ between samples with edgeR. Each region should have a name, which the results show: the 4th column of a BED file, or the ``ID=`` (else ``Name=``) of a GFF3. The end of the file name tells the format: ``.bed``, ``.gff`` or ``.gff3``; any other file is read as two tab-separated columns, the place (``Chr1:1000-2000``) and the name. Start a header line with ``#``, or leave it out. Each name must be used once: for a miRNA with two loci, write for example ``miR156a_1`` and ``miR156a_2``. EPICC ships an example, the miRNA genes of the ColCEN genome, ``data/example_miRNAs.gff3``, which starts with:

.. literalinclude:: ../../data/example_miRNAs.gff3
   :language: text
   :lines: 1-3

.. code-block:: bash

   epicc output --plot-type srna-clusters \
     --input-file my_regions.gff \
     --plot-label miRNAs \
     --ref-genome ColCEN

The results are in ``results/sRNA/clusters/<analysis_name>__<ref_genome>__on_<label>/`` (:ref:`example <ref-cluster-diff-expression>`; counts, ``FC_*`` and ``DEG_*`` tables), with a summary in ``results/sRNA/reports/`` and volcano plots in ``results/sRNA/plots/``. The test and cutoffs are those of ``srna_deg_options`` (or ``--srna-deg-test``, ``--srna-deg-fdr``, ``--srna-deg-min-log2fc``). When no sample has a replicate, you get the counts only.

ShortStack runs once over all the sRNA libraries of the genome, in ``results/sRNA/shortstack/<ref_genome>__on_<label>__<key>/``, where the key stands for the set of libraries; an analysis under another ``--analysis-name`` over the same samples reuses it.


Plot appearance
---------------

Colours, themes and the order of the columns of heatmaps, metaplots and browsers are set in the options file; see :ref:`Plot appearance <ref-plot-appearance>` in the Configuration page. For one plot, ``epicc output`` also takes ``--heatmap-colors``, ``--browser-colors``, ``--plot-group-by``, ``--sample-order`` and ``--mark-order``.


Making several plots in a loop
------------------------------

``epicc output`` commands can be repeated in a shell loop, for example to compare the heatmap scales:

.. code-block:: bash

   for scale in default sample type; do
     epicc output --plot-type heatmap \
       --input-file my_regions.bed \
       --plot-label interesting_genes_${scale} \
       --heatmaps-scales ${scale} \
       --ref-genome ColCEN \
       --matrix regions \
       --env most
   done


.. _ref-epicc-unlock:

``epicc unlock``
================

While a run is active, Snakemake locks the folder, so that two runs cannot write the same files. If ``epicc`` itself is cut off (a closed terminal, the ``epicc`` process killed), the lock can stay, and the next ``epicc run`` refuses to start and says so. Make sure no other run is active in the folder, then:

.. code-block:: bash

   epicc unlock

Or add ``--auto-unlock`` to ``epicc run``, which removes such a lock and starts. Use either only when no other run is active in the folder.


.. _ref-epicc-clean:

``epicc clean``
===============

``epicc clean`` removes files EPICC no longer needs. Say what to remove:

- ``--tmp``: temporary folders left by steps that were killed (see :ref:`Temporary files <ref-tmpdir-routing>`). A folder is removed only once its step is over and it has been untouched for ``--tmp-min-age`` hours (default 6).
- ``--logs``: old Snakemake logs (the most recent is kept).
- ``--conda-envs``: software environments no step uses any more.
- ``--intermediates``: the checkpoint files, so the next run repeats every analysis (see :ref:`Rerunning an analysis <ref-rerun-analysis>`).
- ``--all``: all of the above.

``--tmp`` and ``--intermediates`` clean the output folder of ``--output-dir``, else the ``output_dir`` of the options file given with ``--options``, else ``results/``. ``--logs`` and ``--conda-envs`` clean ``.snakemake/`` of the EPICC folder (with a copy installed by conda, of the folder you type the command in).


.. _ref-epicc-register:

``epicc register``
==================

At the start of every run, EPICC looks up each sample's input files: the size of a download, the content of a local file (see :ref:`Sample registration <ref-sample-registration>`). ``epicc register`` does only that, without running anything. Use it when the compute nodes of your cluster have no internet access: register from a node that has it, then run without the network:

.. code-block:: bash

   epicc register --options my_options.yaml --samples my_samples.tsv
   epicc run --options my_options.yaml --samples my_samples.tsv --registration offline

``--ref-genome GENOME`` registers only that genome's samples.

``epicc register`` looks inputs up over the network whatever ``sample_registration`` says in the options file. ``--offline`` makes it work as ``--registration offline`` does for a run: it uses no network, registers local files (it reads them to compute their checksum), and stops, listing them, if any remote input (SRA run, URL, S3 object) is not registered yet. Use it on a node without network to check that a later ``epicc run --registration offline`` will find every input.


.. _ref-epicc-cache:

``epicc cache``
===============

``epicc cache status`` lists what is stored for each sample in ``<output_dir>/sample_cache/``: its size, the samples that use it, and the settings behind each folder (see :ref:`The per-sample cache <ref-sample-cache>`). It removes nothing. ``--output-dir`` or ``--options`` picks the output folder, as for ``epicc clean``.

For example, on the *S. pombe* test set (shortened)::

   results/sample_cache: 6.1 GB in 17 UID(s)
   s0jxz5ewj    46.2 MB  WT_ChIP_H3K9me2_rep1
   s9sq0qvy1   880.0 MB  WT_RNA_rep2
   sm07wf292     1.8 GB  WT_ChIP_WCE_rep1
   ...

   Digests:
     an31frd1t  {"bowtie2": "--end-to-end", "fasta": "...", "genome": "Spombe", "layout": "SE", "mapq": 10, "step": "align", "tool": "bowtie2"}
     txpty6je0  {"adapter1": "auto", "layout": "SE", "min_read_length": 20, "quality_threshold": 10, "step": "trim", "trim_front": 0, "trimmed_fastqs": false}
     wmbejmn46  {"binsize": 1, "genome": "Spombe", "step": "tracks", "tool": "bamCoverage"}
     ...

   This tree holds the per-sample data; the results directory links into it. Deleting a UID removes its reads, trimming and alignments for every sample and run that uses it.


.. _ref-epicc-perf:

``epicc perf``
==============

``epicc perf`` reports how long a run took, from the logs Snakemake writes in ``.snakemake/log/`` of the EPICC folder, one per start of a run (``2026-12-21T101500.123456.snakemake.log``, named by the time it started).

By default it prints a report in the terminal: the run's start and end, its wall time, the number of jobs, their total CPU time and how many ran at once on average, then the time of each phase (download, alignment, QC, tracks, peak calling, sRNA, ..., and Other for the steps in none of them), the slowest jobs, and the time of each step. A run that was stopped and started again has several logs; ``epicc perf`` reads every log of the latest run together, recognising them by the output folder and analysis name written in them.

.. code-block:: bash

   epicc perf                      # the latest run, all its logs
   epicc perf results/             # the run whose output folder is results/
   epicc perf --single             # only the newest log
   epicc perf .snakemake/log/2026-12-21T101500.123456.snakemake.log   # this log alone
   epicc perf --html report.html   # the same report as an HTML page, with a timeline of the jobs

For example, on the *S. pombe* test set (shortened):

.. code-block:: text

   # Snakemake Execution Profile

   | Run period | Wall time | Total jobs | Total CPU time | Avg parallelism |
   |------------|-----------|------------|----------------|-----------------|
   | 2026-12-21 10:22:22 — 14:37:11 | 4h 14m 49s | 510 | 25h 28m 33s | 6.0x |

   ## Phase Summary

   | Phase | Jobs | Total time | % of total |
   |-------|------|-----------|------------|
   | Download | 34 | 1h 49m 35s | 42.1% |
   | Alignment | 87 | 53m 54s | 20.7% |
   | Other | 176 | 39m 46s | 15.3% |
   ...

   ## Slowest Individual Jobs

   | # | Rule | Duration | Wildcards |
   |---|------|----------|-----------|
   | 1 | fetch_reads_pe | 45m 40s | uid=sm07wf292 |
   | 2 | align_chip | 17m 5s | uid=sm07wf292, tdig=tcbz622bt, genome=Spombe, adig=a9wma7v8m |
   ...

   ## Per-Rule Breakdown

   | Rule | Count | Total | Mean | Max |
   |------|-------|-------|------|-----|
   | fetch_reads_pe | 7 | 52m 0s | 7m 25s | 45m 40s |
   | fetch_reads_se | 10 | 50m 4s | 5m 0s | 11m 44s |
   ...

A log file given by name is read alone, even when its run has other logs. Its path is read from the EPICC folder, so a path such as ``.snakemake/log/...`` works from anywhere.

``--multi`` makes one HTML page with a tab per log, to compare runs. Give each log as ``LABEL=LOG``: the label is the tab's name, any text you choose, and ``LOG`` one ``.snakemake.log`` file (not a folder), read alone. ``--html`` is required with it:

.. code-block:: bash

   epicc perf --html compare.html --multi \
     bowtie2=.snakemake/log/2026-12-20T090000.000000.snakemake.log \
     chromap=.snakemake/log/2026-12-21T101500.123456.snakemake.log


.. _ref-advanced-topics:

Advanced topics
===============

You do not need this section to run EPICC. It explains how EPICC keeps track of samples, where it stores their files, and where temporary files go, for when you move results, run out of space, or set up a cluster.

.. _ref-sample-registration:

Sample registration
-------------------

At startup, ``epicc run``, ``validate`` and ``output`` register each sample's inputs. An SRA run is looked up at ENA (with NCBI as a fallback), a URL or public S3 object is asked for its size and ETag, and a local file is read once to compute a checksum of its content. Nothing is downloaded. Each sample gets a short ID (a UID such as ``s7k2m9qhx``) made from its input data, never from its name, and recorded in ``<output_dir>/.epicc/manifest.json``. An input is looked up once, so a rerun or a dry-run of a registered sample file uses no network. Later runs read a local file again only when its path, size or modification time changed.

Because a local file is known by its content, moving or copying your FASTQs or BAMs keeps the UID and everything stored for it; changed content gets a new UID. The first registration of large local files reads each one once (roughly 750 MB/s per file, eight files at a time). ``--no-hash-local-inputs`` (``hash_local_inputs: false``) knows them by path and size instead, without reading them, which gives them different UIDs.

An unreachable URL, or an accession neither ENA nor NCBI knows, stops the run before any step starts, listing every failing input. If the compute nodes have no network, see :ref:`epicc register <ref-epicc-register>`.

The modes (``--registration``, or ``sample_registration`` in the options file):

- ``on`` (default): look up new inputs, and stop on an unreachable or missing one.
- ``offline``: use no network. Every remote input must be registered already.
- ``off``: use no network. An SRA run or a local file gets the same UID as under ``on``. A URL or S3 object not registered yet is known by its address alone, so its UID differs from the one ``on`` gives; a later run under ``on`` looks it up.

A registered local input that has since been deleted keeps its record, so removing raw FASTQs after a run does not stop later runs.

``uid_prefix_length`` (default 8) sets the UID length. Raise it only if registration reports two samples sharing a UID. The next run then renames the existing folders in ``sample_cache/``, the links into them and Snakemake's records of their steps, so nothing is redone. The rename is refused while another run on the same output folder is active or still starting, from whichever folder it was started. If a rename is stopped part-way, the next run finishes it, or undoes it if the old length was set back. ``epicc validate`` and other dry-runs rename nothing: they say how many folders the next run will rename.

.. _ref-sra-downloads:

Downloads of SRA runs
---------------------

The reads of an SRA run (``SRR…``, ``ERR…``, ``DRR…``) are kept by two servers, ENA in Europe and SRA in the United States. Which one is faster depends on where you are and on the day. When a run starts and has such reads to download, EPICC downloads from each server for about 10 seconds, says what it found, and uses the faster one for the whole run::

   EPICC: ENA 1.5 MB/s, SRA 48.2 MB/s: SRA first

ENA's files are ready to use, while SRA's have to be extracted and compressed, which takes more CPU and more temporary disk space. So SRA goes first only when it is over 3 times faster. Some runs can't be timed, because SRA keeps them on another of its servers: ENA then goes first, unless it doesn't answer. If a download fails, or SRA sends nothing for 2 minutes, the other server is used for that sample. The sample's log, ``fetch_pe.log`` or ``fetch_se.log`` in ``sample_cache/<UID>/logs/``, says where its reads came from.

To choose yourself, set ``sra_source`` to ``ena`` or ``sra`` in the options file (default ``auto``). This is useful on a cluster where the node that starts EPICC and the nodes that download have different connections. Changing it never repeats a finished download.

.. _ref-sample-cache:

The per-sample cache
--------------------

The work done for each sample (download, trimming, alignment, methylation calls, the tracks of each replicate) is stored under ``<output_dir>/sample_cache/``. Each sample has a folder named by its UID, with sub-folders for the settings that change each step's results. For a ChIP-seq sample, for example::

   sample_cache/s7k2m9qhx/                    downloads (temporary), raw-read FastQC
   sample_cache/s7k2m9qhx/txpty6je0/          trimmed reads, fastp report, FastQC
   sample_cache/s7k2m9qhx/txpty6je0/ColCEN/an31frd1t/   final.bam, alignment reports, logs
   sample_cache/s7k2m9qhx/txpty6je0/ColCEN/an31frd1t/w4c8n2r7k/   coverage.bw (replicate track)

The data files named after your samples in ``results/<env>/`` (for example ``mapped/final__…bam``, each replicate's tracks and the methylation reports) are links into this tree. The reports you read (trimming, alignment and FastQC reports in ``results/<env>/reports/``) are copies, with the sample's name where the cache names only its UID. Merged-replicate tracks and ChIP fold-change tracks are made in ``results/<env>/tracks/``. So:

- Renaming a sample, changing its levels or regrouping samples reruns no per-sample step. The new names link to the same data, and only the report copies are made again.
- Changing a trimming, alignment or other per-sample setting makes a new sub-folder, and only the steps it affects rerun.
- Adding a genome later aligns only for that genome, as long as the reads are still there (see ``keep_trimmed_fastqs``).

``epicc cache status`` lists the tree (see :ref:`epicc cache <ref-epicc-cache>`).

**The cache holds the data.** Deleting ``sample_cache/``, or one UID in it, deletes the alignments ``results/`` links to. When you copy or archive a results folder, keep ``sample_cache/`` and ``.epicc/`` (which holds the registration manifest) with it, or copy the files the links point to (``rsync -L``, ``cp -L``, ``tar -h``). Reports and logs inside the cache name a sample only by its UID; the copies in ``results/`` name it.

With ``keep_final_bams: false`` (set under ``keep_intermediates: custom``, or with ``none``), the ``final__`` links in ``results/`` are removed once peaks, tracks and merging are done, and at the end of a successful run the BAMs behind them are deleted from the cache. A renamed sample still gets its tracks from the cache, but a step that reads its BAM again (peak calling, merging) aligns it again. A BAM is kept while any ``final__`` link in ``results/`` still points at it, and a BAM from a run that failed before linking it is kept for the next run; a failed run deletes nothing. ``keep_cx_reports: false`` does the same for the Bismark CX reports, and the aligned dmC BAMs are removed unless ``keep_dmc_intermediates`` is set.

.. _ref-software-environments:

Software environments
---------------------

The conda environments of the steps are defined in ``workflow/envs/`` and installed by Snakemake into ``.snakemake/conda/`` the first time a step needs them (see :ref:`Installing the software before a run <ref-build-envs>` to install them all at once). After an update of EPICC, environments no step uses any more stay there; ``epicc clean --conda-envs`` removes them. The SLURM profile sets ``conda-cleanup-pkgs: tarballs``, which removes the downloaded package archives once each environment is installed.

With EPICC installed by conda, that ``.snakemake/conda/`` is in the folder you start ``epicc`` from, so each project gets environments of its own, several GB each time. To share them between projects, name one folder for them, on a disk every computer of your cluster can read. Snakemake reads it from ``SNAKEMAKE_CONDA_PREFIX``:

.. code-block:: bash

   export SNAKEMAKE_CONDA_PREFIX=/path/to/epicc_envs
   echo "export SNAKEMAKE_CONDA_PREFIX=/path/to/epicc_envs" >> ~/.bashrc

The second line keeps the setting for the next sessions. Fill the folder once, before starting several projects: run ``epicc validate --build-envs`` with the samples of one of them, and wait for it to finish. Two runs that install the same environment at the same time can remove each other's unfinished files. An update of EPICC may bring new environments: do the same after it. ``epicc clean --conda-envs`` does not clean this shared folder.

.. _ref-tmpdir-routing:

Temporary files
---------------

By default, every step sets ``TMPDIR`` (and ``TMP``, ``TEMP`` and ``TEMPDIR``, which some tools read instead) to a folder of its own under ``<output_dir>/.tmp/``: ``results/.tmp/<SLURM_JOB_ID>.<PID>.XXXXXX``, or ``results/.tmp/local@<host>.<PID>.XXXXXX`` for a step that is not a SLURM job of its own. Tools that write large temporary files there (``samtools sort``, ``fasterq-dump``, deeptools) then use the project's disk rather than the cluster's ``/tmp``. This avoids ``No space left on device`` errors on clusters where ``/tmp`` is a small space in memory sized to the job (for example SLURM ``JobContainerType=job_container/tmpfs``).

To use the cluster's own temporary space instead, pass ``--use-node-tmpdir`` or set ``use_node_tmpdir: true`` in the options file. This does **not** mean "use ``/tmp``": each step's folder is then made under the ``TMPDIR`` it inherits (``<TMPDIR>/epicc.XXXXXX``, removed when the step ends). It is still a folder of its own, since two steps sharing one temporary folder, as they would on a node whose ``/tmp`` is shared, can spoil each other's results. The inherited ``TMPDIR`` is, first found first:

1. ``TMPDIR`` exported in the shell you start the run from (it reaches the jobs, since the SLURM plugin submits with ``sbatch --export=ALL``);
2. ``TMPDIR`` set by the site: a SLURM prolog, ``job_container/tmpfs``, or an environment module;
3. ``TMPDIR`` set by the SLURM profile's ``precommand``, which counts only in this mode, since nothing overwrites it afterwards;
4. ``/tmp``, when nothing above sets one.

So sending temporary files to a node's local disk, or to a less busy filesystem, is just ``export TMPDIR=...`` before the run. A step killed with ``SIGKILL`` leaves its folder there; ``epicc clean --tmp`` does not look outside the output folder.

Some steps keep their temporary files elsewhere in either mode: STAR (index building and RNA-seq alignment) in the ``genomes/`` tree and the sample cache, Bismark in the sample cache. Reads are always downloaded into ``<output_dir>/.tmp/``, since they can be too large for a node's disk. One folder is made and removed per step, which loads the project's filesystem with many small operations. If your administrators report this, ``use_node_tmpdir: true`` and a lower ``jobs:`` setting in the profile reduce it.

Each temporary folder is removed when its step ends, failures included, but ``SIGKILL`` (a SLURM time limit, running out of memory, a node failure) skips that and leaves the folder. Remove such folders with:

.. code-block:: bash

   epicc clean --tmp

It looks in the output folder (``--output-dir``, else ``output_dir`` of the options file, else ``results/``). A folder is removed only once its step is over and it has been untouched for ``--tmp-min-age`` hours (default 6). A SLURM job's folder is kept while the job is queued or running, and if ``squeue`` is unavailable, SLURM folders are skipped rather than assumed finished. A local step's folder is kept while its shell still runs, and one made on another computer is left for ``epicc clean`` run there. Folders left alone are listed with the reason.
