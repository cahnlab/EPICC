=====
Usage
=====


.. _ref-running-pipeline:

Running the pipeline
====================

The main entry point is the ``epicc`` CLI wrapper at the repository root. It is a thin argparse wrapper around Snakemake that handles configuration validation, placeholder detection, and TMPDIR routing automatically. The subcommands are ``run``, ``validate``, ``output``, ``unlock``, ``register``, ``cache``, ``perf``, ``clean`` and ``init-profile``; run ``epicc --help`` or ``epicc <subcommand> --help`` for the full option list. Raw ``snakemake ...`` invocations still work but bypass these checks.

1. To run the pipeline locally:

.. code-block:: bash

   epicc run --samples config/my_samples.tsv --cores 12

A local run is also limited to the machine's memory (inside a SLURM allocation, to the allocation's memory): jobs that together would need more wait, and a job asking for more than there is gets what there is. To set another limit, pass it after ``--``: ``epicc run ... -- --resources mem_mb=64000``. Other resources given there without ``mem_mb`` get the machine's memory added. A run sent to a cluster with ``-- --executor ...`` instead of a profile gets no limit.

2. To run the pipeline on a SLURM cluster:

.. code-block:: bash

   epicc run --samples config/my_samples.tsv --profile profiles/slurm

Launch cluster runs from a login or development node, not from inside an ``sbatch`` job (see :ref:`Resources and Profiles <ref-resources-profiles>`). To reduce terminal output, redirect to a log file and run in the background:

.. code-block:: bash

   epicc run --samples config/my_samples.tsv --profile profiles/slurm > epicc.log 2>&1 &

3. To run the pipeline on a UGE cluster (using qsub):

.. code-block:: bash

   epicc run --samples config/my_samples.tsv --profile profiles/uge

If using a profile, review and adapt the profile configuration to your cluster before running. ``epicc init-profile slurm NAME`` (or ``uge``) copies a bundled template to ``~/.config/snakemake/NAME/config.yaml``, after which ``--profile NAME`` selects it; this is the recommended setup for conda-installed copies and for sharing a profile across projects. Use ``--force`` to overwrite an existing profile.

Paths given on the command line (``--options``, ``--samples``, ``--output-dir``, ``--genome-dir``, ``--te-file``, ``--extra-tracks``, and ``epicc output``'s ``--input-file`` and ``--background``) are relative to the directory you type the command in, whether ``epicc`` runs from a clone or an install. Paths written inside the options file (``sample_file``, ``output_dir``, the genome ``*_file`` fields) stay relative to the repository root, as do the defaults (``config/epicc-options.yaml``, ``results``, ``genomes``). ``--profile`` is passed on as given, since it can be a profile name.

Per-rule ``set-resources:`` and ``set-threads:`` entries in the profile you use are merged over the shipped per-rule defaults (``profiles/default``), key by key. A profile that sets only ``runtime: "4d"`` for one rule keeps that rule's default memory and threads. An entry under the old name of a renamed rule gets a warning that names the new rule; for the old per-replicate track rules (``make_coverage_chip``, ``make_mc_bigwig_files``, ...), the run stops and names the rules that replaced them. Any other name that matches no rule, such as a typo, is ignored without a message, so check rule names against the workflow.

When neither ``--profile`` nor ``--cores`` is given, ``epicc run`` uses ``profiles/slurm`` if ``sbatch`` is available and otherwise runs locally on half of the available cores.

4. Key ``epicc run`` flags:

   - ``--options FILE`` — path to the options file (default: ``config/epicc-options.yaml``)
   - ``--samples FILE`` — path to the sample file (overrides the value in the options file)
   - ``--cores N`` — number of cores for local execution (default: half of available CPUs)
   - ``--profile DIR`` — cluster (execution) profile directory or name
   - ``--workflow-profile DIR`` — workflow profile with per-rule resources and threads (default: ``profiles/default``)
   - ``--output-dir DIR`` — results directory prefix (default: ``results``)
   - ``--genome-dir DIR`` — genome directory prefix (default: ``genomes``)
   - ``--analysis-name NAME`` — override ``analysis_name`` (also accepted by ``epicc validate`` and ``epicc output``). It names the run's combined outputs, so it must not contain ``__``, ``/``, whitespace or shell-special characters, or start or end with ``_``
   - ``--keep-intermediates TIER`` — intermediate file retention: ``none``, ``standard`` (default), ``custom``, ``all``. Every tier except ``all`` deletes the processed reads (trimmed FASTQs; for sRNA also the deduplicated and depleted reads) once they are aligned. If you may add a reference genome or change alignment settings in a later run, use ``all``, or ``custom`` with ``keep_trimmed_fastqs: true``; otherwise that run downloads, trims and realigns every sample again
   - ``--ref-genome GENOME`` — analyze only the samples mapped to ``GENOME``. Other genomes of a multi-genome sample file are skipped and need no entry in the options file
   - ``--te-file PATH`` — TE annotation (``.bed(.gz)`` or ``.gff3(.gz)``, local or URL) used instead of ``genomes.<GENOME>.te_file`` for this run. It applies to ``--ref-genome``, or to the sheet's genome when there is only one. Its outputs carry a tag taken from the file name, so the options-file TE file and its results are left alone and nothing reruns when you switch back. Combine with ``--te-analysis``
   - ``--registration {on,offline,off}`` — sample registration mode (see :ref:`Sample registration <ref-sample-registration>`)
   - ``--hash-local-inputs`` / ``--no-hash-local-inputs`` — key local inputs on their content (the default) or on their path and size (also accepted by ``epicc validate``, ``epicc output`` and ``epicc register``; see :ref:`Sample registration <ref-sample-registration>`)
   - ``--use-node-tmpdir`` — make each job's temporary folder under the TMPDIR it inherits instead of the output directory (see :ref:`TMPDIR routing <ref-tmpdir-routing>`)
   - ``--force-bam-realign`` / ``--no-force-bam-realign`` — start BAM samples new to the output directory from their reads instead of using their alignment as it is (also accepted by ``epicc validate`` and ``epicc output``; see :ref:`BAM inputs <ref-bam-inputs>`)
   - ``--target TARGET`` — named target (default: ``all``), e.g. ``map_only``
   - ``--until RULE`` — stop after this rule completes
   - ``--forcerun RULE [RULE ...]`` — force re-execution of specific rules
   - ``--auto-unlock`` — if a stale Snakemake lock is found at startup, clear it and continue. By default the run halts and reports the lock, like Snakemake. Use only when no other run is active in the directory; ``epicc unlock`` clears a lock manually.
   - ``--no-rerun-incomplete`` — skip re-running jobs flagged incomplete by a prior interrupted run
   - ``--verbose`` / ``-v``, ``--quiet`` / ``-q`` — print shell commands, or keep output minimal
   - ``-- SNAKEMAKE_ARGS`` — anything after ``--`` is forwarded verbatim to Snakemake

5. Named overrides for commonly tuned options. These take precedence over the options file and are accepted by both ``epicc run`` and ``epicc validate``:

   - ``--chip-aligner {bowtie2,chromap}``, ``--atac-aligner {bowtie2,chromap}``
   - ``--chip-mapping-strategy STRATEGY``, ``--atac-mapping-strategy STRATEGY`` (``default``, ``repeat``, ``repeatall``, ``all``)
   - ``--full-analysis`` / ``--no-full-analysis``
   - ``--te-analysis`` / ``--no-te-analysis``
   - ``--go`` / ``--no-go``
   - ``--rna-deduplicate {none,pe,all}`` (bare flag = ``pe``) / ``--no-rna-deduplicate``
   - ``--methylation-contexts CONTEXTS`` — comma-separated, e.g. ``CG`` (default ``CG,CHG,CHH``)
   - ``--dmr-caller {metilene,dmrcaller}``
   - ``--dmr-min-diff SPEC`` — ``auto``, a single float for all contexts (e.g. ``0.2``), or ``CG=0.3,CHG=0.2,CHH=0.1``
   - ``--dmr-min-cytosines N``, ``--dmr-q-value Q``, ``--dmr-sigma-n N``
   - ``--chip-callpeaks-params STR`` — MACS2 parameters for ChIP peak calling
   - ``--cut-broad-caller {epic2,seacr,macs2}``, ``--cut-narrow-caller {seacr,macs2}``
   - ``--pseudorep-control {matched,halves,full}`` — control of the pseudo-replicate peak calls (see :ref:`Peak calling <ref-peak-calling>`)
   - ``--deg-test {qlf,treat,exact}``, ``--deg-fdr FDR``, ``--deg-min-log2fc L`` — edgeR calls for RNA-seq genes; ``--srna-deg-test``, ``--srna-deg-fdr``, ``--srna-deg-min-log2fc`` for sRNA clusters (also accepted by ``epicc output``)
   - ``--heatmaps KINDS``, ``--profiles KINDS`` — which heatmaps and metaplots a full run draws: ``all``, ``none`` or a comma list of ``regions,tss,tes``
   - ``--jaspar-db VALUE`` or ``--jaspar-db GENOME1=VALUE1,GENOME2=VALUE2``, ``--[no-]jaspar-pin-release`` — JASPAR database used for motif comparison (also accepted by ``epicc output``; see :ref:`Finding motifs <ref-motifs-usage>`)
   - ``--[no-]rfam-pin-release`` — Rfam release used for structural RNA depletion (also accepted by ``epicc output``: give it the setting the run had, so its sRNA targets use the same release; see :ref:`Small RNA processing <ref-srna-processing>`)
   - Plot looks, all accepted by ``epicc output`` too: ``--heatmap-colors KEY=MAP,...``, ``--browser-colors KEY=VALUE,...``, ``--heatmaps-scales {type,sample,default,shared}``, ``--[no-]heatmap-profile``, ``--plot-group-by {mark,sample}``, ``--sample-order ORDER`` and ``--mark-order ORDER`` (see :ref:`Plot appearance <ref-plot-appearance>`)

   See :ref:`Configuration <ref-named-overrides>` for what each setting does.

6. Validate configuration and optionally generate a workflow graph before running:

.. code-block:: bash

   epicc validate --samples config/my_samples.tsv
   epicc validate --samples config/my_samples.tsv --dag dag.png
   epicc validate --samples config/my_samples.tsv --rulegraph rules.png

``epicc validate`` checks the options file and sample file, then runs a Snakemake dry-run. ``--dag`` and ``--rulegraph`` write the job-level or rule-level graph (format from the file extension; ``png``/``svg``/``pdf`` need Graphviz ``dot``).

A Snakemake lock left by an earlier run does not stop ``epicc validate``, but ``epicc run`` would refuse to start. When the directory is locked, validate says so after "Validation passed" and tells you how to clear it. ``epicc validate`` accepts ``--auto-unlock``, so a run's command line can be reused unchanged, but it never removes the lock, since a run may still be active; ``epicc run --auto-unlock`` or ``epicc unlock`` does.

7. Other subcommands:

   - ``epicc register`` — register the samples' inputs without running anything (see :ref:`Sample registration <ref-sample-registration>`).
   - ``epicc cache status`` — list the per-sample cache (see :ref:`The per-sample cache <ref-sample-cache>`).

   - ``epicc unlock`` — remove Snakemake's directory lock after a failed or interrupted run (equivalent to ``snakemake --unlock``).
   - ``epicc perf [LOGFILE]`` — timing report (per-rule timing, slowest jobs, parallelism) from Snakemake logs. By default all logs from the most recent resumed run are aggregated; pass a ``.snakemake.log`` file or a run's results directory, ``--single`` for the newest log only, or ``--html FILE`` for an HTML report with a Gantt timeline.
   - ``epicc clean`` — remove pipeline artifacts: ``--intermediates`` (checkpoint files, forcing reanalysis on the next run), ``--conda-envs`` (unused conda environments), ``--logs`` (old Snakemake logs, keeping the most recent), ``--tmp`` (see :ref:`TMPDIR routing <ref-tmpdir-routing>`), or ``--all``. They work in the run's output directory: ``--output-dir``, else ``output_dir`` from the options file, else ``results/``.
   - ``epicc output`` — generate a single targeted output (see `Additional Output Options`_). A ``-- --config key=value`` passed after the ``--`` is merged with the options ``epicc output`` sets itself.

For full Snakemake documentation: https://snakemake.readthedocs.io/en/stable/


.. _ref-sample-registration:

Sample registration
===================

At startup, ``epicc run``, ``validate`` and ``output`` register each sample's inputs. An SRA run is looked up at ENA (with NCBI as a fallback), a URL or public S3 object is asked for its size and ETag, and a local file is read once to hash its content. Nothing is downloaded. Each sample gets a short ID (a UID such as ``s7k2m9qhx``) derived from its input data, never from its name. The results go to ``<output_dir>/.epicc/manifest.json``. An input is probed once, so a rerun or a dry-run of an already registered sheet makes no network request. Later runs only ``stat`` local files, and hash one again only when its path, size or modification time changed.

Because a local file is keyed on its content, moving or copying your FASTQs or BAMs keeps the UID and everything cached for it; edited content gets a new UID. The first registration of large local files reads each one once (roughly 750 MB/s per file, eight files at a time). ``--no-hash-local-inputs`` (``hash_local_inputs: false``) keys them on their path and size instead, without reading them, which gives them different UIDs.

An unreachable URL, or an accession that neither ENA nor NCBI knows, stops the run before any job starts and lists every failing input. If compute nodes have no outbound network, register from a node that has it, then run without the network:

.. code-block:: bash

   epicc register --samples your_samples.tsv
   epicc run --samples your_samples.tsv --registration offline

The modes (``--registration`` or ``sample_registration`` in the options file):

- ``on`` (default): probe new inputs, and stop on an unreachable or missing one.
- ``offline``: use no network. Every remote input must already be registered.
- ``off``: use no network. An SRA run or a local file gets the same UID as under ``on``. A URL or S3 object that is not registered yet is keyed on its string alone, so its UID differs from the one ``on`` gives. A later run under ``on`` probes it.

A local input that was registered and has since been deleted keeps its registered record, so removing raw FASTQs after a run does not stop later runs.

``uid_prefix_length`` (default 8) sets the UID length. Raise it only if registration reports two samples sharing a UID. The next run then renames the existing folders in ``sample_cache/``, the links into them and Snakemake's records of their jobs, so nothing is redone. The rename is refused while another run on the same output directory holds a lock or is still planning, from whichever directory it was started. If a rename is stopped part-way, the next run finishes it, or undoes it if the old length was set back. ``epicc validate`` and other dry-runs rename nothing: they say how many folders the next run will rename.

.. _ref-sample-cache:

The per-sample cache
====================

Per-sample work (download, trimming, alignment, methylation calling, per-replicate tracks) runs under ``<output_dir>/sample_cache/``. Each sample has a directory named by its UID, with sub-directories for the settings that change the output of each step. For example, for a ChIP-seq sample::

   sample_cache/s7k2m9qhx/                    downloads (temporary), raw-read FastQC
   sample_cache/s7k2m9qhx/txpty6je0/          trimmed reads, fastp report, FastQC
   sample_cache/s7k2m9qhx/txpty6je0/ColCEN/an31frd1t/   final.bam, alignment reports, logs
   sample_cache/s7k2m9qhx/txpty6je0/ColCEN/an31frd1t/w4c8n2r7k/   coverage.bw (replicate track)

The data files with sample names under ``results/<env>/`` (for example ``mapped/final__…bam``, the bigwig tracks of each replicate and the methylation reports) are relative links into this tree. The reports you read (trimming, alignment and FastQC reports in ``results/<env>/reports/``) are copies, with the sample's name where the cache's copy names only its UID or a generic file such as ``trim__R1.fastq.gz``. Merged-replicate tracks and ChIP fold-change tracks are made in ``results/<env>/tracks/``. This has three consequences:

- Renaming a sample, changing its levels or regrouping samples reruns nothing per sample. The new names link to the same data, and only the report copies are made again.
- Changing a trimming, alignment or other per-sample setting makes a new sub-directory, and only the steps it affects rerun.
- Adding a genome later aligns only for that genome, as long as the reads are still available (see ``keep_trimmed_fastqs``).

``epicc cache status`` lists the tree: the size of each UID, the samples that use it, and the settings behind each sub-directory. It removes nothing.

**The cache holds the data.** Deleting ``sample_cache/`` or one UID in it deletes the alignments that ``results/`` links to. When you copy or archive a results directory, keep ``sample_cache/`` and ``.epicc/`` (which holds the registration manifest) with it, or follow the links (``rsync -L``, ``cp -L``, ``tar -h``). Reports and logs inside the cache name a sample only by its UID; the copies in ``results/`` name it.

With ``keep_final_bams: false`` (set it under ``keep_intermediates: custom``, or use ``none``), the ``final__`` links in ``results/`` are removed once peaks, bigwigs and merging are done. At the end of a successful run, the BAMs behind them are deleted from the cache. A renamed sample still gets its tracks from the cache, but a step that reads its BAM again (peak calling, merging) realigns it. A BAM is kept while any ``final__`` link under ``results/`` still points at it, and a BAM from a run that failed before linking it is kept for the next run. A failed run deletes nothing. ``keep_cx_reports: false`` does the same for the Bismark CX reports, and dmC aligned BAMs are removed unless ``keep_dmc_intermediates`` is set.

Conda environment maintenance
==============================

Rule-specific conda environments are defined under ``workflow/envs/`` and are created automatically on first use by Snakemake. To clean up orphaned environment directories that accumulate under ``.snakemake/conda/`` after pipeline upgrades:

.. code-block:: bash

   snakemake --sdm conda --conda-cleanup-envs

The shipped SLURM profile sets ``conda-cleanup-pkgs: tarballs``, which frees downloaded package archives after each environment is built without removing the installed environment.

.. _ref-build-envs:

Pre-building environments before sbatch-wrapped runs
-----------------------------------------------------

On some clusters, ``conda env create --prefix`` fails when invoked from inside a SLURM job allocation while the same command works from a login node. If you launch ``epicc run`` via ``sbatch``, build all rule environments once from a login or development node first:

.. code-block:: bash

   epicc validate --build-envs --samples your_samples.tsv

This runs standard configuration checks and a dry-run, then calls ``snakemake --conda-create-envs-only`` to populate ``.snakemake/conda/``. Subsequent sbatch-wrapped runs will reuse the pre-built environments and skip the failing creation step. If you do this, launch the run itself from the login node too, rather than from inside a job (see :ref:`Resources and Profiles <ref-resources-profiles>`).


.. _ref-tmpdir-routing:

TMPDIR routing
==============

By default, every pipeline job sets ``TMPDIR`` (and ``TMP``, ``TEMP`` and ``TEMPDIR``, which some tools read instead) to a folder of its own under ``{output_dir}/.tmp/``: ``results/.tmp/<SLURM_JOB_ID>.<PID>.XXXXXX``, or ``results/.tmp/local@<host>.<PID>.XXXXXX`` for a job outside a SLURM job of its own. Tools that spill large temporary data through ``TMPDIR`` — such as ``samtools sort``, ``fasterq-dump``, and deeptools — therefore write to the project filesystem rather than the cluster's ``/tmp``. This avoids ``ENOSPC`` errors on sites where ``/tmp`` is a tmpfs sized to the job's RAM allocation (e.g. SLURM ``JobContainerType=job_container/tmpfs``).

To use the cluster's own temporary space instead, pass ``--use-node-tmpdir`` on the command line or set ``use_node_tmpdir: true`` in the options file. This does **not** mean "use ``/tmp``": each job's folder is then made under the ``TMPDIR`` it inherits (``<TMPDIR>/epicc.XXXXXX``, removed when the job ends). It is still a folder of its own, since two jobs sharing one temporary folder, as they would on a node whose ``/tmp`` is shared, can corrupt each other's output. The inherited ``TMPDIR`` is, in order of precedence:

1. ``TMPDIR`` exported in the shell you launch from (it reaches the jobs, since the SLURM plugin submits with ``sbatch --export=ALL``)
2. ``TMPDIR`` set by the site: a SLURM prolog, ``job_container/tmpfs``, or an environment module
3. ``TMPDIR`` set by the SLURM profile's ``precommand``, which takes effect only in this mode because nothing overwrites it afterwards
4. ``/tmp``, when nothing above set one

So directing temporary files at node-local scratch, or at a filesystem under less metadata pressure, is just ``export TMPDIR=...`` before the run. A job killed with ``SIGKILL`` leaves its folder there; ``epicc clean --tmp`` does not look outside the output directory.

Some steps opt out in either mode: STAR (index building and RNA-seq alignment) keeps its temporary files in the ``genomes/`` tree and the sample cache, and Bismark keeps its temporary files in the sample cache. The routing therefore trades cluster ``/tmp`` pressure for metadata load on the project filesystem (one directory created and removed per job). If your filesystem administrators report metadata contention, ``use_node_tmpdir: true`` and a lower ``jobs:`` setting in the profile reduce EPICC's contribution.

Each scratch directory is removed by an ``EXIT`` trap when its job finishes, including on most failures, but ``SIGKILL`` (a SLURM timeout, an OOM kill, or a node failure) bypasses the trap and leaks the directory. Reclaim leaked directories with:

.. code-block:: bash

   epicc clean --tmp

It looks in the run's output directory: ``--output-dir``, else ``output_dir`` from the options file, else ``results/``. A directory is removed only when its job is over and it has been untouched for ``--tmp-min-age`` hours (default 6). A SLURM job's directory is kept while the job is queued or running; if ``squeue`` is unavailable, SLURM-named directories are skipped rather than assumed dead. A local job's directory is kept while the shell named in it still runs, and one made on another host is left for ``epicc clean`` run there. Directories left alone are listed with the reason.


Intermediate Target Rules
=========================

Two named intermediate targets are available when only part of the analysis is needed:

- ``map_only`` — performs alignment only for all samples; returns BAM files, QC files, and mapping metrics.

  .. code-block:: bash

     epicc run --samples config/my_samples.tsv --target map_only

- ``coverage_chip`` — creates bigwig coverage tracks for all ChIP, CUT&RUN and CUT&Tag samples. Bin size defaults to 1 bp (configurable via ``chip_tracks: binsize:`` in the options file).

  .. code-block:: bash

     epicc run --samples config/my_samples.tsv --target coverage_chip


.. _ref-additional-output:

Additional Output Options
=========================

The following outputs can be generated once the whole pipeline has run at least once. Use ``epicc output --plot-type TYPE --input-file PATH [options]`` to generate them. ``--plot-type`` is one of ``rnaseq-histogram``, ``go``, ``motifs``, ``srna-clusters``, ``heatmap``, ``metaplot``, ``browser``; ``--plot-label`` names the output files (default: the input file's basename). ``--analysis-name NAME`` overrides ``analysis_name`` and ``--dry-run`` prints the Snakemake plan without running.


Plotting RNAseq expression levels on target genes
-------------------------------------------------

Given a list of genes (and optional labels), plots expression levels across all samples in the analysis. Genes uniquely differentially regulated in one sample versus others are color coded. Requires the RData file created during the differential expression analysis.

Provide a target gene list file (one column of gene IDs matching the GTF of the reference genome; an optional second column provides gene labels) and run:

.. code-block:: bash

   epicc output --plot-type rnaseq-histogram \
     --input-file data/target_genes.txt \
     --plot-label my_genes_of_interest \
     --ref-genome TAIR10

Output is a single PDF file: ``results/RNA/plots/plot_expression__<analysis_name>__<ref_genome>__<label>.pdf``

The separator between variables is two underscores ``__``.

See :ref:`Example output <fig-rna-exp-level>`.

.. _ref-new-go-analysis:

Performing GO analysis on target genes
--------------------------------------

Given a file containing a list of genes, performs Gene Ontology enrichment analysis (optionally against a custom background; default is all genes in the reference genome).

By default, GO analysis is not performed because it needs two files that you prepare for each genome. To activate it, set ``GO: true`` in the options file and define ``gaf_file`` and ``gene_info_file`` under the corresponding genome block (or pass ``--go``). See :ref:`Gene Ontology analysis <ref-help-go-analysis>` for how to create them.

.. code-block:: bash

   epicc output --plot-type go \
     --input-file data/target_genes.txt \
     --plot-label my_genes_of_interest \
     --ref-genome ColCEN

By default the enrichment background is all genes in the genome. To restrict it (e.g. to the genes expressed in your experiment), pass a tab-delimited file whose first column is gene IDs matching the reference GFF with ``--background``; this sets ``rnaseq_background_file`` for this run:

.. code-block:: bash

   epicc output --plot-type go \
     --input-file data/target_genes.txt \
     --plot-label my_genes_of_interest \
     --ref-genome ColCEN \
     --background data/expressed_genes.txt

Output includes two PDF treemaps under ``results/RNA/plots/``: ``topGO__<analysis_name>__<ref_genome>__<label>__BP_treemap.pdf`` (biological process) and ``topGO__<analysis_name>__<ref_genome>__<label>__MF_treemap.pdf`` (molecular function), plus corresponding enrichment tables under ``results/RNA/GO/``.

See :ref:`Example output <ref-go-analysis>`.


.. _ref-motifs-usage:

Finding motifs on target regions
--------------------------------

Given a BED file of regions, performs motif analysis with the MEME suite.

With ``motifs: true`` (the default), a full run analyses the motifs of the selected peaks of every sample with narrow peaks (TFs, ATAC called narrow), and of its IDR peaks when it has two replicates or more. ``motifs_allreps: true`` adds the peaks of each replicate; with ``motifs: false`` it is ignored, with a warning. For ``epicc output --plot-type motifs``, the genome of the regions is ``--ref-genome`` (``motif_ref_genome`` in the options file).

The motifs found are compared with JASPAR's CORE non-redundant collection by TOMTOM. Each genome takes its own database, ``genomes.<GENOME>.jaspar_db``:

- ``auto`` (default, also when blank or absent): the JASPAR group of the genome's taxonomy. EPICC reads the lineage of the NCBI TaxId it already looks up for GO and picks ``plants``, ``fungi``, ``insects``, ``nematodes``, ``urochordates`` or ``vertebrates``. A genome in none of them gets the all-taxa collection, with a warning.
- a group name (``plants``, ``fungi``, ``insects``, ``nematodes``, ``urochordates``, ``vertebrates``), or ``all`` for the all-taxa collection;
- a URL or a local MEME motif file, used as given.

Group files are downloaded once into ``genomes/JASPAR/`` and shared by every genome of the group. A run over several taxa needs nothing more: each motif analysis uses the database of its own genome. ``--jaspar-db`` sets the database for one run, for every genome or genome by genome (``--jaspar-db plants`` or ``--jaspar-db ColCEN=plants,Hsapiens=vertebrates``). If the taxonomy lookup fails (NCBI unreachable), that job fails and the next run retries. A TaxId NCBI does not recognise stops the run and names ``ncbi_taxid``.

The release is pinned to JASPAR 2026 (``jaspar_pin_release: true``). Set it to ``false``, or pass ``--no-jaspar-pin-release``, for the latest release; a new release changes the database file and reruns the TOMTOM comparison of every motif analysis. EPICC no longer ships a JASPAR file. A top-level ``jaspar_db`` in an older options file stops the run with a message giving the line to write under each genome entry instead.

.. code-block:: bash

   epicc output --plot-type motifs \
     --input-file data/target_peaks.bed \
     --plot-label my_regions_of_interest \
     --ref-genome ColCEN

Output is the folder ``results/ChIP/<label>`` containing a ``meme`` subdirectory and optionally a ``tomtom`` subdirectory, as described in the `MEME suite documentation <https://meme-suite.org/meme/index.html>`__.

For regions over 500 bp, only the middle 400 bp will be used.

See :ref:`Example output <ref-motifs-analysis>`.


Performing sRNA differential analysis on target regions
-------------------------------------------------------

Given a BED or GFF file, runs ShortStack followed by differential expression with edgeR, limiting mapping and counts to the provided loci. ShortStack runs once over all the sRNA libraries of the genome, in ``results/sRNA/shortstack/<ref_genome>__on_<label>__<key>/``. The key is a short code for the set of libraries, so a run under another ``--analysis-name`` over the same samples reuses it. The test and cutoffs come from ``srna_deg_options`` (or ``--srna-deg-test``, ``--srna-deg-fdr`` and ``--srna-deg-min-log2fc``).

.. code-block:: bash

   epicc output --plot-type srna-clusters \
     --input-file data/miRNA.gff \
     --plot-label miRNAs \
     --ref-genome ColCEN

Output: ``results/sRNA/clusters/<analysis_name>__<ref_genome>__on_<label>/`` (counts, ``FC_*`` and ``DEG_*`` tables), with a summary in ``results/sRNA/reports/`` and volcano plots in ``results/sRNA/plots/``.

The BED or GFF file **must have** a column called "Name" (the 4th column of a BED file or the 9th column of a GFF3).

See :ref:`Example output <ref-cluster-diff-expression>`.


Plotting heatmap on target regions
----------------------------------

Given a BED file, plots a heatmap. The matrix is computed with deeptools ``computeMatrix`` and the heatmap is drawn in R. Edit ``heatmap_target_file`` and ``heatmap_target_file_label`` in the options file, or pass them via the ``--input-file`` and ``--plot-label`` flags.

.. code-block:: bash

   epicc output --plot-type heatmap \
     --input-file data/target_genes.bed \
     --plot-label interesting_genes \
     --ref-genome ColCEN \
     --matrix regions \
     --env all

- ``--matrix`` can be ``regions`` (scaled features), ``tss`` (reference point on TSS), or ``tes`` (reference point on TES).
- ``--env`` selects the data types: ``all`` puts every data type in one figure (this is the heatmap a full analysis makes); ``most`` includes all data types except mC; ``mC``, ``mCG``, ``mCHG`` or ``mCHH`` make methylation-only heatmaps; other choices are ``ChIP``, ``ATAC``, ``RNA``, ``sRNA``.
- Several BED files joined by commas (``--input-file genes_up.bed,genes_down.bed``) are drawn as region groups of one heatmap, in the order given (the first on top). Each group is sorted on its own. A group is named after its file, without the BED extension, and the plot label defaults to the names joined by ``_``. ``--region-labels "Up genes,Down genes"`` names the groups instead, one per file in the same order. Two groups with one name, and a name with a comma, are refused. In the options file, ``heatmap_target_file`` takes the same list and ``heatmap_target_labels`` the names.
- Comment lines in a target BED (``#``, and UCSC ``track`` and ``browser`` lines) are skipped, and a first line that is not a BED row is read as a header. A browser regions file must not hold ``track`` or ``browser`` lines. A file where every region has 12 columns (BED12) keeps them, so ``--metagene`` in ``heatmaps.<kind>.base`` scales over the exons; any other file is read as BED6.

With ``--env all``, every sample column sits in one figure with one row order. ChIP, ATAC, RNA and sRNA columns are smoothed in their colour ramp. mC columns are drawn as blocks, with uncovered cytosines in grey. The rows are sorted on the non-mC columns, so methylation is read against the other marks. To sort on methylation itself, make the mC-only heatmap with ``--env mC``. A full analysis makes ``Heatmap__{regions,tss,tes}__all__…`` on all genes (and on TEs when ``te_analysis`` is true), and the metaplots the same way, for ``all``. The ``heatmap_sort_mc_after_others`` option and the ``Heatmap_sorted__`` plots no longer exist; an options file that sets the option stops the run.

Each column has the average profile of its region groups drawn above it. Turn this off with ``--no-heatmap-profile``.

By default, heatmaps are scaled by data type (``heatmaps_scales: "type"``: each ChIP mark, ATAC, RNA-seq, RAMPAGE, each sRNA size and each mC context on its own scale). Change it to ``"default"`` for automatic limits per data type, ``"shared"`` for one range over every column, or ``"sample"`` for per-sample scaling. ``--heatmaps-scales`` sets it for one run.

To fix the colour scale, give ``--heatmap-plot-range KEY=MIN:MAX,...``. A key is a data type (``ChIP``, ``ATAC``, ``RNAseq``, ``RAMPAGE``, ``sRNA``, ``mCG``, ...) or one mark (an IP target, ``sRNA_24nt``), which wins over its type. Example: ``--heatmap-plot-range ATAC=0:1,RNAseq=-5:50``. The flag can be repeated, but a key only once. A key that names no data type or mark of the run gets a warning (keys are case-sensitive). ``--profile-plot-range`` does the same for the y axis of the profiles above the columns; the two are separate because a colour scale and a mean profile rarely share a range. Both apply to one ``epicc output`` plot at a time and are given only as flags: ``epicc run``, ``validate`` and ``output`` all refuse an options file that sets ``plot_ranges``.

By default, regions are sorted by mean signal (``heatmaps_sort_options: "mean"``). Change to ``"median"`` or ``"no"`` to preserve the BED file order.

If the BED file is stranded, heatmaps use the sense-strand track for properly stranded data types (RNAseq, sRNA), so each region contributes one column per sample rather than separate plus and minus columns. Regions whose strand column is neither ``+`` nor ``-`` (GFF3 ``?``, or ``.``) have no sense strand and are plotted as their own region group (named ``<label>_nostrand``); a TE annotation with a handful of these is still treated as stranded. Disable with ``stranded_heatmaps: false`` in the options file.

Window sizes (``before``, ``after``, scaled-region ``middle``) and bin size (``bs``, and ``bs_mc`` for mC) are configurable in ``heatmaps`` per matrix type in the options file (see :ref:`Heatmaps and metaplots <ref-heatmap-options>`). See :ref:`Plot appearance <ref-plot-appearance>` for colours and column order.

See :ref:`Example output <fig-heatmap-deeptools>`.


Plotting metaplot profiles on target regions
--------------------------------------------

Given a BED file, plots metaplot profiles. They are drawn in R from the same deeptools matrix as the heatmap. Uses the same ``heatmap_target_file`` / ``heatmap_target_file_label`` options file entries as the heatmap above.

.. code-block:: bash

   epicc output --plot-type metaplot \
     --input-file data/target_genes.bed \
     --plot-label interesting_genes \
     --ref-genome ColCEN \
     --matrix regions \
     --env all

``--matrix`` and ``--env`` options are identical to the heatmap command above. Use ``--env all`` to include all samples including mC. Several BED files (``--input-file a.bed,b.bed``) are region groups, as for the heatmap.

Output is three PDF files. A full analysis draws them with every data type (``--env all``), on all genes and on TEs when ``te_analysis`` is true; profiles of one data type, or of all but mC (``--env most``), come from ``epicc output``.

- ``Profile__``: one panel per sample, with a line per region group, told apart by dash pattern. Panels are in rows, one row per mark (or per sample with ``plot_order: {group_by: sample}``), wrapped at 6 panels per row.
- ``Profile_pergroup__``: one panel per region group, with a line per sample and mark. The colour names the sample and the dash pattern the mark. For mC and ``all``, there is one panel per mark (CG, CHG, CHH, each ChIP mark, ...) in each region-group row, each on its own y axis, so marks are never overlaid.
- ``Profile_permark__``: one panel per mark (with ``--env all``, every mark on its own, each mC context included), with a line per sample in its colour and region groups told apart by dash pattern.

``--profile-plot-range KEY=MIN:MAX,...`` fixes the y axis of the panels of a data type or mark. A panel with several columns spans the ranges given, widened to the range of its other columns, and a curve beyond the range runs along the panel's edge.

By default, profiles are scaled by data type (``heatmaps_scales: "type"``). By default, profiles represent the mean across all regions (``profiles_scale: "mean"``; change to ``"median"``), and the y-axis limits use the same average. The style defaults to lines; set ``plot_theme_overrides: {profile_type: fill}`` (or ``se``, ``std``) for another. The old ``profiles_plot_params`` option no longer exists; an options file that sets it stops the run.

Window sizes and bin size are configured in ``heatmaps`` per matrix type in the options file (same settings as heatmap).

See :ref:`Example output <fig-metaplot-deeptools>`.


Plot appearance
---------------

Colours, themes, sample colours and the column order of heatmaps, metaplots and browsers are options of the options file. See :ref:`Plot appearance <ref-plot-appearance>` in the Configuration page. For one run, ``epicc output`` also takes ``--heatmap-colors``, ``--browser-colors``, ``--plot-group-by``, ``--sample-order`` and ``--mark-order``.


Plotting browser screenshots on target regions
----------------------------------------------

Given a region file, plots browser screenshots using R packages. Edit ``browser_target_file`` and ``browser_target_file_label`` in the options file.

.. code-block:: bash

   epicc output --plot-type browser \
     --input-file data/target_loci.bed \
     --plot-label target_loci \
     --ref-genome ColCEN \
     --env all

The target file is a BED-like file with the following columns:

+------+-------+------+-------+-----------------+----------------------------+----------------------------+
| Chr  | Start | End  | ID    | Binsize (in bp) | Highlight_starts (optional)| Highlight_widths (optional)|
+======+=======+======+=======+=================+============================+============================+
| chr1 | 1000  | 5000 | Peak1 | 1               | 3000,4000                  | 50,200                     |
+------+-------+------+-------+-----------------+----------------------------+----------------------------+

Each region is printed individually and merged into a final PDF.

Highlight columns are optional; they mark regions of the browser view with colored boxes. As many highlights as needed can be provided as comma-separated lists — the first highlight is blue and all others are red. Positions in ``Highlight_starts`` are absolute chromosome coordinates (not relative to the region ``Start``). For example, for a region ``chr1:1000-5000``, ``col6=3000,4000`` and ``col7=50,200`` produces a blue box at ``chr1:3000-3050`` and a red box at ``chr1:4000-4200``.

Use ``--env all`` to include all samples, ``most`` for all data types except mC, or any single environment (``ChIP``, ``ATAC``, ``RNA``, ``sRNA``, ``mC``).

By default (``browser_TE_file: true``), the genome's TE annotation (``genomes.<GENOME>.te_file``) is drawn as a track below the genes; set it to ``false`` to leave it out. ``--te-file PATH`` draws another TE file for one run and turns the TE track on.

The gene track shows every transcript when there is room. In a region with many genes or isoforms, it falls back to one collapsed model per gene (labelled by gene ID), and then to a dense track without labels, so the plot is always drawn. A region that needs the fallback takes longer to plot.

Extra BED tracks (peaks, DMRs, ...) can be drawn as annotation rows with ``--extra-tracks a.bed,b.bed``, and ``--extra-tracks-labels`` and ``--extra-tracks-colors`` name and colour them. They replace ``browser_extra_tracks`` for that run. Extra tracks are drawn on the plotted chromosome whatever the chromosome naming of the genome (``Chr1``, ``I``, ``scaffold_1``).

``--browser-plot-range KEY=MIN:MAX,...`` fixes the y axis of the tracks of a data type or mark, in place of the range ``browser_scales`` works out (keys as for the heatmap). For track colours, see :ref:`Plot appearance <ref-plot-appearance>`.

See :ref:`Example output <fig-browser-plot>`.


.. _ref-rerun-analysis:

Rerunning a specific analysis
-----------------------------

Changing parameters in the options file or sample file will trigger a rerun of affected outputs. To force Snakemake to recreate a specific target:

.. code-block:: bash

   epicc run --samples config/my_samples.tsv -- results/combined/plots/srna_sizes_stats_myanalysis_sRNA.pdf --force

If only the combined analysis needs to be rerun (not data-type-specific steps), delete the checkpoint files in ``results/combined/chkpts/`` and in the relevant environment directory ``results/<env>/chkpts/<env>_analysis__<analysis_name>__<ref_genome>.done``.

Alternatively, ``epicc clean --intermediates`` removes all checkpoint files so the next run repeats the analyses.

Several ``epicc output`` invocations can be chained in a script to iterate over parameter values:

.. code-block:: bash

   for scale in default sample type; do
     epicc output --plot-type heatmap \
       --input-file data/target_genes.bed \
       --plot-label interesting_genes_${scale} \
       --ref-genome ColCEN \
       --matrix regions \
       --env most
   done
