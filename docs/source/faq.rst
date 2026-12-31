.. _faq:

===
FAQ
===

Setting up an analysis
======================

.. _faq-builder:

Do I have to use the EPICC builder?
-----------------------------------

No, but it is the easiest way to start. The builder checks your sample file as you fill it, with the same checks a run makes, and writes an options file with the right syntax. You can also write both files by hand: start from ``config/example_samples.tsv`` and ``config/epicc-options.yaml``. Either way, run ``epicc validate`` before a long run to check them (see :ref:`epicc validate <ref-epicc-validate>`).

More details about how to use :ref:`the builder <ref-epicc-builder>` or how to fill the :ref:`Options file <ref-configuration-file>`.

.. _faq-factors:

What are factors and levels, and how do they decide which samples are compared?
-------------------------------------------------------------------------------

Factors are the variables of your experimental design, such as genotype, tissue, treatment, or time-point. Levels are their values, such as WT and mut, leaf and root, DMSO and Ethanol, or 0, 5 and 10 days. In the sample file, each row lists its levels in the ``Levels`` column as ``factor:level`` pairs (``genotype:WT,tissue:leaf,treatment:DMSO,time point:0d``). In the builder, each factor is a column, and you only type the level. Levels become part of file names: use letters, digits, ``.``, ``-`` and ``_`` only, without spaces (see :ref:`the rules for names <ref-names>`). Factor names are freer, but can't contain ``:``, ``,`` or ``=``.

Samples with the same levels and different ``Replicate_ID`` values are replicates of one another. Pairwise analyses, such as differential expression or differentially methylated regions, compare every combination of levels. With 2 genotypes and 2 tissues, that makes 6 pairs.

Differential expression needs at least one sample with two replicates. Without any, EPICC skips it with a warning and does the rest (see :ref:`Configuration <configuration>`).

See :ref:`"Samples" <ref-builder-samples>` and the ``Levels`` column in :ref:`Sample file <ref-sample-file>`.

.. _faq-options-to-change:

Which options do I really need to change?
-----------------------------------------

Only a few, and every option has a default. You must describe each reference genome you map to (its FASTA and GFF files; see :ref:`Reference genome files <ref-reference-genomes>`). Then check the options that depend on how your libraries were made:

- the adapters, if your kit is not detected automatically;
- the strandedness of RNA-seq and RAMPAGE libraries;
- ``trim_front`` for some methylation kits (Pico, EM-seq);
- ``nextflex_v3_deduplication`` for NextFlex v3 small RNA libraries;
- ``methylation_contexts: ["CG"]`` for animal genomes.

The DMR thresholds suit most plant samples; for others, consider ``min_diff: "auto"``. If you don't know what an option does, leave it as it is.

See :ref:`Output options <ref-output-options>` and the :ref:`Full list of options <ref-full-options>`.

.. _faq-dmr-parameters:

Which DMR parameters should I use?
----------------------------------

Start with the defaults, which suit most plant samples. DMR results always depend on the algorithm and its parameters, whichever tool you use, so report both with your results, and use the same ones for all the samples you compare.

With metilene, the default caller, ``maxseg`` is a tradeoff between speed and accuracy. It cuts the genome into pieces of at most that many cytosines, and DMRs are searched in each piece separately:

- **1000** (the default for CHH) is the lowest value we recommend. It is much faster, but it changes some DMRs, and not only those that lie across a cut. In a test on *Arabidopsis*, going from 10000 to 1000 left 77% of the CHH DMRs exactly the same. Another 17% kept their place with other boundaries, 6% were lost, and about as many new ones (5%) appeared. The total number of DMRs barely changed.
- **A higher value** makes fewer cuts, but takes much longer: doubling it can take up to four times as long.
- **No limit** (``-1``) is fine for CG and CHG, but in CHH it can take days or run out of memory.

See :ref:`Configuration <configuration>` for all the DMR settings.

.. _faq-one-run:

Can I change an option for one run without editing the options file?
---------------------------------------------------------------------

Yes. The most common options have their own ``epicc run`` flag, such as ``--chip-aligner`` or ``--dmr-caller``. Any other option can be passed after ``--``:

.. code-block:: bash

   epicc run --samples my_samples.tsv -- --config chip_mapping_strategy="repeatall"

A flag takes precedence over the options file, for that run only.

See :ref:`Named overrides <ref-named-overrides>`.

Can I start from BAM files?
---------------------------

Yes, for every assay: give the BAM in ``Read_files``, mixed with FASTQs and SRA runs as you like. An aligned BAM is used as it is (no trimming, MAPQ filter or deduplication), and an unaligned one starts from its reads. ``force_bam_realign: true`` (or ``--force-bam-realign``) starts every new BAM sample from its reads instead. See :ref:`BAM inputs <ref-bam-inputs>`.

.. _faq-relative-paths:

How are relative paths read?
----------------------------

It depends on where the path is written.

- **On the command line** (``--options``, ``--samples``, ``--output-dir``, ``--genome-dir``, ``--te-file``, ``--extra-tracks``, and the ``--input-file`` and ``--background`` of ``epicc output``): from the folder you type the command in.
- **Inside the options file** (``sample_file``, ``output_dir``, ``genome_dir``, the genome ``*_file`` fields, the target files) **and inside the sample file** (local paths in ``Read_files``): from the EPICC folder when you run EPICC from a clone of its repository, and from the folder you start ``epicc`` from when EPICC is installed with conda.
- **Defaults** (``config/epicc-options.yaml``, ``results``, ``genomes``): from the EPICC folder in a clone. With conda, ``results`` and ``genomes`` are made in the folder you start ``epicc`` from, and the default options file is the one that comes with EPICC, unless that folder has a ``config/epicc-options.yaml``.
- **Profiles**: ``--profile`` is passed on as given, since it can be a profile name; in a clone, a relative profile folder such as ``profiles/slurm`` is read from the EPICC folder.

When in doubt, use absolute paths.

See :ref:`Output folders <ref-output-folders>` and :ref:`"Options" <ref-builder-options>`.

Running the pipeline
====================

.. _faq-resources:

How do I give jobs more memory or time?
---------------------------------------

Each step of the pipeline has a memory and time limit, set in ``profiles/default/config.yaml``. To change them for your cluster, add the step under ``set-resources:`` in your cluster profile: its values take precedence over the default ones. Steps without their own limit get 1 hour on SLURM (``default-resources``).

See :ref:`Resources and Profiles <ref-resources-profiles>`.

Jobs fail at submission with ``sbatch: error: Unable to open file assigned``. What happened?
------------------------------------------------------------------------------------------------

After a compute node fails, every job submitted afterwards can fail with ``sbatch: error: Unable to open file assigned`` (sometimes followed by a node name, ``assigned,<node>``) and no SLURM log. The run log shows ``--exclude=None assigned`` in the failed ``sbatch`` commands.

This is a bug in ``snakemake-executor-plugin-slurm`` 2.8.0, the plugin that submits EPICC's jobs to SLURM (`issue #485 <https://github.com/snakemake/snakemake-executor-plugin-slurm/issues/485>`_). When a node fails, SLURM puts the job back in the queue, and the plugin then asks which node the job was on so it can avoid that node. The job has no node yet, so SLURM answers ``None assigned``; the plugin takes that text for a node name and adds it, unquoted, to every later ``sbatch`` command, which breaks them. The plugin keeps that list until the run ends, so every job submitted afterwards fails the same way.

**What to do with the run.** Jobs already running are not affected: let them finish. The run then stops on its own (the shipped profile sets ``keep-going: true``). Relaunch it with the same command; it picks up where it stopped and keeps every finished step.

**How to fix it.** The bug is fixed in version 2.8.1 of the plugin, but at the time of writing that release is not on PyPI or Bioconda, so a conda install still gets 2.8.0. Check your version with ``conda list -n epicc snakemake-executor-plugin-slurm``. If it is 2.8.0, install the fixed release from GitHub into the ``epicc`` environment, between runs:

.. code-block:: bash

   conda activate epicc
   pip install --no-deps "git+https://github.com/snakemake/snakemake-executor-plugin-slurm@v2.8.2"

``--no-deps`` keeps pip from changing any other package of the environment: 2.8.2 needs nothing that 2.8.0 didn't. Once Bioconda ships 2.8.1 or later, ``conda update -n epicc snakemake-executor-plugin-slurm`` does the same.

The shipped SLURM profile sets ``slurm-requeue: true``, so the plugin leaves a node failure to SLURM rather than also retrying the job itself. With a site profile that lacks that setting, the old run's job and its retry can both run in the same output directory: ``scancel`` the leftover jobs of the old run before relaunching.

.. _faq-offline:

My compute nodes have no internet access. What can I do?
--------------------------------------------------------

Prepare from a node that has internet access, then run without it:

1. Register the samples: ``epicc register --samples my_samples.tsv``.
2. Build the conda environments: ``epicc validate --build-envs --samples my_samples.tsv``.
3. Run with ``epicc run --samples my_samples.tsv --registration offline``.

Add ``--options my_options.yaml`` to the three commands if you have an options file.

Jobs still download what they need from the internet: SRA runs and URLs in ``Read_files``, genome files given as URLs, and reference data such as Rfam, JASPAR and the NCBI taxonomy. Without network on the nodes, download these first and give local paths.

See :ref:`Sample registration <ref-sample-registration>` and :ref:`Installing the software before a run <ref-build-envs>`.

.. _faq-unknown-options:

EPICC says ``Unknown option`` and stops. What should I do?
----------------------------------------------------------

EPICC checks the names of all options before it starts, so that a typo cannot silently leave a setting at its default. The message names every option it does not know, and where you gave it:

.. code-block:: text

   Unknown options given in /home/me/my_options.yaml: genomes.ColCEN.te_fil, motif. Remove them and start a new run.
   Unknown option given on the command line: --motif. Remove it and start a new run.

A name with dots shows where the option is: ``genomes.ColCEN.te_fil`` is the line ``te_fil`` under ``ColCEN`` under ``genomes``. Correct the name if it is a typo (here ``te_file`` and ``motifs``), or remove the line; the :ref:`Full list of options <ref-full-options>` has every name. Names must be exact, except that a long command-line option may be shortened as long as only one option starts that way (``--analysis-n``).

``Options without `option: value` lines`` is a similar message, for an option that groups others and has none under it (``genomes.B73:`` with nothing below, or ``deg_options: exact``). Write the options under it, one per line and indented, or remove it.

The same goes for a step name in a profile (``Unknown rule ... in <profile>``), often a typo or a step of another version of EPICC, and for a column of the sample file (``Unknown column ... in <sample file>``). A column without a name and with nothing in it is ignored. ``no. 11 (without a name)`` is the 11th column: some row has a cell beyond the last named column, often a note or a tab too many.

The :ref:`EPICC builder <ref-epicc-builder>` does not stop: it drops the options and columns it does not know when it imports a file, and names them.

.. _faq-refused-value:

EPICC says that an option ``must be`` something and stops. What should I do?
----------------------------------------------------------------------------

EPICC checks the values of the options before it starts. The message names each option with a value it does not take, what it takes, and what it got:

.. code-block:: text

   ERROR: chip_aligner must be one of bowtie2, chromap, got 'Chromap'
   ERROR: dmr_thresholds.q_value must be a number above 0 and below 1, got '0,01'

Correct these values in your options file, or on the command line if you gave them there. Words are written exactly as in the message, lower case included, and decimal numbers with a point (``0.01``). A name that looks like a number or a date needs quotes in the options file (``analysis_name: "2024.10"``). The :ref:`Full list of options <ref-full-options>` explains each option.

.. _faq-download-failed:

A download failed, or the run stopped on an unreachable URL. What happened?
---------------------------------------------------------------------------

Download servers sometimes refuse connections or cut long transfers. EPICC retries a refused, cut or stalled URL download up to ten times, 10 seconds apart, before it fails, so a wrong URL takes about two minutes to report. The reads of an SRA accession come from ENA or from SRA, and from the other one if the first fails (see :ref:`Downloads of SRA runs <ref-sra-downloads>`). Inputs are also registered at startup, which stops the run on an unreachable URL or an unknown accession.

Check the URL or accession in the ``Read_files`` column, then run again.

See :ref:`Sample registration <ref-sample-registration>` and the ``Read_files`` column in :ref:`Sample file <ref-sample-file>`.

.. _faq-restart:

A run stopped or was interrupted. How do I restart it?
------------------------------------------------------

Run the same command again. Finished steps are kept, and steps that were interrupted are redone. To stop a run yourself, press ``Ctrl-C`` once and wait: EPICC stops its jobs, those on the cluster included, and unlocks the folder.

If EPICC refuses to start because the folder is locked, make sure no other run is active in it, then run ``epicc unlock``, or add ``--auto-unlock`` to your command.

See :ref:`Rerunning an analysis <ref-rerun-analysis>` and :ref:`epicc unlock <ref-epicc-unlock>`.

.. _faq-turn-off:

How do I keep EPICC running if I want to turn off my computer?
--------------------------------------------------------------

You can't while EPICC runs on your computer itself: the analysis runs there, and it stops when the computer is turned off or goes to sleep. Type the same command again once it is back on; the finished steps are kept (see :ref:`faq-restart`).

To run EPICC without your computer, start it on a cluster or a server you reach with ``ssh``. Closing the connection stops a command started in it, so start ``epicc`` in ``tmux`` (or ``screen``), which keeps running after you disconnect:

.. code-block:: bash

   ssh my-cluster
   tmux new -s epicc
   cd EPICC
   conda activate epicc
   epicc run --options my_options.yaml --samples my_samples.tsv --profile profiles/slurm

With EPICC installed by conda, give the name of the profile you made with ``epicc init-profile`` in place of ``profiles/slurm``, here and below, and skip ``cd EPICC``: start from your project folder.

Press ``Ctrl-b``, then ``d``, to leave the run in the background, then log out and turn off your computer. Later, ``ssh my-cluster`` and ``tmux attach -t epicc`` show the run again. A cluster may have several login nodes: come back to the one you started from (``hostname`` shows its name).

Without ``tmux``, ``nohup`` also keeps a command running after you log out, with its messages in a file you can follow with ``tail -f epicc.log``:

.. code-block:: bash

   nohup epicc run --options my_options.yaml --samples my_samples.tsv --profile profiles/slurm > epicc.log 2>&1 &

See :ref:`Running on a cluster <ref-running-cluster>`.

.. _faq-modify-samples:

I want to modify my samples or add new samples. What should I do?
-----------------------------------------------------------------

Edit your sample file, then run EPICC again with it. In the builder, import it with ``Import TSV``, make your changes, and export it again.

- **New samples**: only the new samples are downloaded, trimmed and aligned. The analyses that combine samples are redone.
- **Renamed samples, changed levels or factors**: nothing is redone per sample, since each sample's data is stored under an ID built from its input files, not from its name.
- **Changed per-sample settings** (trimming, alignment, ...): only the steps they affect are redone.
- **Moved or copied input files**: give the new paths. A local file is known by its content, so nothing is redone (unless ``hash_local_inputs`` is off, which keys files on their path); a file whose content changed is a new sample.
- **Samples to leave out for now**: start their row with ``#`` (``Comment Selected`` in the builder).

Adding a genome later realigns the reads, which must then be downloaded and trimmed again unless they were kept (``keep_trimmed_fastqs``).

See :ref:`"Samples" <ref-builder-samples>` and :ref:`The per-sample cache <ref-sample-cache>`.

.. _faq-disk-space:

How do I save disk space?
-------------------------

``keep_intermediates`` sets which intermediate files are deleted once they are no longer needed. The default, ``standard``, deletes the processed reads and the merged and shifted BAM files. ``none`` deletes the per-replicate BAM files too. ``custom`` lets you choose file type by file type.

``epicc clean`` removes old logs (``--logs``), unused conda environments (``--conda-envs``) and leftover temporary folders (``--tmp``). ``epicc cache status`` shows how much space each sample takes.

See :ref:`Main output options <ref-main-output-options>` and :ref:`The per-sample cache <ref-sample-cache>`.

.. _faq-no-space:

Jobs fail with ``No space left on device``. What should I do?
-------------------------------------------------------------

This usually means a job filled its temporary folder. By default, EPICC puts temporary files in the results folder (``results/.tmp/``), so they don't fill a small ``/tmp`` on the nodes. If you set ``use_node_tmpdir: true``, jobs use the ``TMPDIR`` of your shell or cluster instead: point it at a large disk with ``export TMPDIR=...`` before the run, or set the option back to ``false``. If the results folder itself is full, free space there or move it with ``--output-dir``.

See :ref:`Temporary files <ref-tmpdir-routing>`.

Results and plots
=================

.. _faq-archive:

Can I copy or archive a results folder?
---------------------------------------

Yes, but keep its ``sample_cache/`` and ``.epicc/`` folders with it. Many files under ``results/`` are links into ``sample_cache/``, which holds the data. Deleting ``sample_cache/`` deletes the alignments these links point to. To copy the files themselves instead of the links, use ``rsync -L``, ``cp -L`` or ``tar -h``.

See :ref:`The per-sample cache <ref-sample-cache>`.

.. _faq-plot-look:

How do I change plot colours or the order of samples in plots?
--------------------------------------------------------------

In the options file: ``plot_theme_overrides`` sets heatmap colours, ``browser_colors`` the browser track colours, and ``plot_order`` the order of samples and marks. The builder has the same settings under "Plotting Options". For one plot, ``epicc output`` takes ``--heatmap-colors``, ``--browser-colors``, ``--plot-group-by``, ``--sample-order`` and ``--mark-order``. Changing them redraws the plots only.

See :ref:`Plot appearance <ref-plot-appearance>`.

.. _faq-rerun:

How do I rerun only one analysis or plot?
-----------------------------------------

To make one plot or analysis on your own regions, use :ref:`epicc output <ref-additional-output>`. To force one file to be made again, name it after ``--`` with ``--force``:

.. code-block:: bash

   epicc run --samples my_samples.tsv -- results/combined/plots/<file>.pdf --force

To redo all the analyses that combine samples, ``epicc clean --intermediates`` removes the checkpoint files, and the next run repeats them.

See :ref:`Rerunning an analysis <ref-rerun-analysis>`.

Contributing and citing
=======================

.. _faq-modify-epicc:

I want a different analysis or another tool. Can I change EPICC?
----------------------------------------------------------------

Yes, in several ways, from the simplest to the most involved.

- **Change a tool's settings**: many tools take their options straight from the options file, as text passed to the tool (for example ``chip_callpeaks.params`` for MACS2, ``shortstack_params`` for ShortStack, or the Bowtie2 options in ``bt2_mapping_strategy``). Check the :ref:`Full list of options <ref-full-options>` before changing the pipeline.
- **Run your own analysis on EPICC's results**: the alignments, coverage tracks, peaks, count tables and methylation reports are standard file types, so other software can read them directly. See :ref:`Output Structure <ref-output-structure>` for where each file is, and keep ``sample_cache/`` with the results (see :ref:`The per-sample cache <ref-sample-cache>`).
- **Suggest an analysis or a tool**: open an issue on the `EPICC GitHub repository <https://github.com/cahnlab/EPICC/issues>`__, describing what you want to do and on which data.
- **Add it yourself**: EPICC is a Snakemake pipeline, and contributions are welcome. Fork the repository, make your change on a branch, run the tests, and open a pull request to `cahnlab/EPICC <https://github.com/cahnlab/EPICC>`__. Open an issue first for a large change, so we can agree on how it fits in. :doc:`development` explains each step.
- **Improve this documentation**: its pages are in the ``docs/`` folder of the `EPICC repository <https://github.com/cahnlab/EPICC/tree/main/docs/source>`__. Open a pull request there, or an issue if you'd rather describe the change.

See :doc:`development` and :ref:`License <ref-license>`.

.. _faq-report-bug:

Where do I report a bug or ask a question?
------------------------------------------

Open an issue on the `EPICC GitHub repository <https://github.com/cahnlab/EPICC/issues>`__. Include the version of EPICC (``epicc --version``), the command you ran, the error message, and the log of the failed job (its path is in the error message). Contributions are welcome as pull requests (see :doc:`development`).

See :doc:`help` for preparing Gene Ontology files and a structural RNA file for a new genome.

.. _faq-cite:

How do I cite EPICC?
--------------------

Until EPICC is published under this name, please cite:

  Cahn, J., Regulski, M., Lynn, J. et al. MaizeCODE reveals bi-directionally expressed enhancers that harbor molecular signatures of maize domestication. Nat Commun 15, 10854 (2024). https://doi.org/10.1038/s41467-024-55195-w

Please also cite the tools EPICC uses, listed in :doc:`credits`.

See :ref:`Citation <ref-citation>`.
