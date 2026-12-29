.. _ref-development:

===========
Development
===========

EPICC is developed in the open on GitHub, at `cahnlab/EPICC <https://github.com/cahnlab/EPICC>`__, and contributions are welcome: bug fixes, new options, new analyses, tests and documentation. This page explains how to set up a copy of the code, run the tests and submit a change.

To report a bug or suggest an analysis without changing the code, open an `issue <https://github.com/cahnlab/EPICC/issues>`__ (see :ref:`faq-report-bug`).

How to contribute
=================

1. **Open an issue first for a large change** (a new data type, a new tool, a change of behaviour or of output paths), so we can agree on how it fits in before you write it. Small fixes can go straight to a pull request.
2. **Fork** `cahnlab/EPICC <https://github.com/cahnlab/EPICC>`__ on GitHub and clone your fork.
3. **Make a branch** off an up-to-date ``main``, named after the kind of change: ``fix/<slug>``, ``feat/<slug>``, ``docs/<slug>``, ``perf/<slug>`` or ``test/<slug>``.
4. **Make the change, with its tests and documentation** in the same pull request (see `What a pull request includes`_).
5. **Run the tests** (see `Running the tests`_). There is no automatic test run on GitHub, so this step is yours.
6. **Open a pull request** to ``main`` of ``cahnlab/EPICC``. A maintainer reviews it, and it is merged by hand once approved.

Each pull request holds one change, from one branch. Commit messages start with a short subject in the imperative (``Fix the control merge of CUT&Tag IgGs``, optionally prefixed ``fix(scope):``, ``feat(scope):`` or ``docs(scope):``), and their body says why the change was needed, then what it does, in plain prose. Add ``Closes #N`` when it closes an issue.

What a pull request includes
----------------------------

- **Tests** for new or changed logic: unit tests in ``tests/unit/test_<module>.py``, and a dry-run test in ``tests/integration/`` when the change alters which jobs a run plans.
- **This documentation** (``docs/source/``) for anything a user could notice or use: sample-file columns and values, options and their defaults, ``epicc`` subcommands and flags, output files and paths, plots, error messages, and behaviour changes. Look for every page that mentions what you changed (``grep -rn <name> docs/source/``), and fix or remove each sentence the change made wrong. See `Building the documentation`_.
- **The README**, when the change touches what it describes (installation, quick start, data types).
- **A design-decision entry** in ``dev/docs/design-decisions.md`` for a design choice: what was decided, why, and the alternatives considered. Add it at the end of the topic section it belongs to.
- **The changelog**, ``CHANGELOG.md``: one short line on what the change brings, under the release in preparation. Remove the item it completes from the TODO list (``dev/docs/TODO.md``), if it was listed.
- **A Testing section** in the pull request's description, with the tests run, their pass and skip counts, and what was not run (for example, no full run on a cluster).

From release 1.0, changes must stay backward compatible: options files, sample files and results folders made with an earlier version must keep working, and a change of the code must rerun only the steps of existing results it affects. Until then, a change may rename or remove an option, a column or an output path without supporting the old form. A change of a *setting* must always rerun only the steps it affects: a plot setting reruns plots, never alignments.

Where to find things
====================

The code
--------

- ``epicc``: the command-line wrapper (``run``, ``validate``, ``output``, ``register``, ``cache``, ``clean``, ...) around Snakemake.
- ``workflow/Snakefile``: reads the options and the sample file, registers samples and includes the rule files.
- ``workflow/rules/``: the rules, one file per data type (``ChIPseq.smk``, ``ATACseq.smk``, ``RNAseq.smk``, ``smallRNA.smk``, ``mC.smk``), plus reference genome preparation (``environment_setup.smk``), the per-sample cache (``sample_tree.smk``, ``sample_tracks.smk``) and the combined analyses and plots (``combined_analysis.smk``).
- ``workflow/scripts/``: the Python, R and shell scripts the rules run; ``workflow/scripts/sample_sheet.py`` holds the sample-file logic and ``workflow/scripts/config_validation.py`` the checks of the options.
- ``workflow/envs/``: the conda environment of each kind of rule.
- ``config/``: the default options file (``epicc-options.yaml``), the sample file template and the ``epicc`` environment.
- ``profiles/``: the default resources of each rule and the cluster profile templates.
- ``tools/epicc-builder.html``: the :ref:`EPICC builder <ref-epicc-builder>`, a single HTML page. Open it in a browser to try a change; its tests run in Node.js (``tests/unit/js/``). Once merged into ``main``, it is published at https://cahnlab.github.io/EPICC/.

Developer notes
---------------

The ``dev/docs/`` folder holds the notes for developers:

- `README.md <https://github.com/cahnlab/EPICC/blob/main/dev/docs/README.md>`__: setting up the development environments, running the tests, profiling a run, and the conventions.
- ``TODO.md``: the work planned. Before starting on a change, check whether it is already listed there.
- `design-decisions.md <https://github.com/cahnlab/EPICC/blob/main/dev/docs/design-decisions.md>`__: why things are built the way they are, by topic. Read the entries on the part you change before changing it.
- `upstream_blockers.md <https://github.com/cahnlab/EPICC/blob/main/dev/docs/upstream_blockers.md>`__: version pins and workarounds tied to bugs in other tools, and when each can go.
- ``sample-sheet-spec.md``: the specification of the sample file.
- ``benchmarks.md``: how the default resources of each step were set.

``CLAUDE.md``, at the top of the repository, gives the layout of the pipeline and the rules every change follows, and ``.claude/rules/`` holds a detailed reference of how each part works, one file per topic. They are written for development with Claude Code, and are also useful to read on their own. ``tests/README.md`` lists every test file and what it checks.

Running the tests
=================

Set up the environments
-----------------------

The ``epicc`` environment, created with the extra test tools, runs Snakemake, pytest and samtools:

.. code-block:: bash

   conda create -n epicc -y -c conda-forge -c bioconda \
       --file config/epicc-env.txt pytest samtools
   conda activate epicc

Many unit tests also run the pipeline's R scripts, deeptools, bedtools, the UCSC bigwig tools, STAR or ShortTracks. Without them, those tests are reported as skipped, with what they need. They go in a second environment, ``epicc-test``, so that ``epicc`` stays as ``config/epicc-env.txt`` builds it. Its package list is in `dev/docs/README.md <https://github.com/cahnlab/EPICC/blob/main/dev/docs/README.md#side-env-for-the-r-and-deeptools-tests>`__. Put its programs on the ``PATH`` after those of ``epicc``:

.. code-block:: bash

   conda activate epicc
   export PATH="$PATH:$(conda run -n epicc-test sh -c 'echo $CONDA_PREFIX')/bin"

Run them
--------

From the top of the repository:

.. code-block:: bash

   # Unit tests: no download, several minutes
   pytest tests/unit/ -v

   # Dry-runs: plan the workflow on the test sample files and check the jobs
   pytest tests/integration/test_pombe_dryrun.py -v
   pytest tests/integration/test_ChIP_dryrun.py -v   # one per data type

   # One test file, class or function
   pytest tests/unit/test_sample_sheet.py::TestLevelsToLabel -v

Before a pull request, run the unit tests and the dry-runs of the data types the change touches, and say which in the pull request. A change to documentation only needs none.

A full run on real data checks what dry-runs cannot. ``scripts/validate_pombe.sh`` runs the small *S. pombe* test case (ChIP-seq, RNA-seq and sRNA) end to end and checks its outputs:

.. code-block:: bash

   scripts/validate_pombe.sh --all

It downloads its reads (SRA runs) the first time; its genome is in the repository. On a cluster, give it your profile (``--profile <name>``). The larger test cases, *A. thaliana* ColCEN and human chr21, cover most data types between them and are described in ``tests/README.md``.

Building the documentation
==========================

These pages are built with Sphinx from ``docs/source/``. Build them in a virtual environment of their own (Python 3.13 or later), never in the ``epicc`` environment, whose packages Snakemake runs with:

.. code-block:: bash

   python3 -m venv ~/.venvs/epicc-docs
   ~/.venvs/epicc-docs/bin/pip install -r docs/requirements.txt
   ~/.venvs/epicc-docs/bin/sphinx-build -W --keep-going -b html docs/source docs/_build/html

The build must end with no warning. Open ``docs/_build/html/index.html`` to read the result. Read the Docs also builds a preview of every pull request, linked from its checks.

**Who the pages are for.** These pages are written for beginners in bioinformatics first, and for experts second. Explain things in simple words, and explain a term the first time it is needed. Describe what to do step by step, so a reader can actually run the pipeline by following the page. Put the simple, common case first and the details and advanced options after it, further down the page or in a section of their own, so a beginner can stop reading once they have what they need.

A new page goes in the table of contents of ``docs/source/index.rst``. In the text:

- Write in ``code`` style (double backquotes) anything typed or read as it is: options and their values, file names and paths, commands, sample-file columns and values, messages EPICC prints, and the builder's buttons (``+ Add``, ``Export YAML``).
- Put the names of the builder's pages, sections and fields in double quotes ("Reference Genomes", "Optional files").
- Use bold for the lead word of a paragraph or list item.
- In a table, the first column holds the name (a subcommand, an option, a value): ``docs/source/_static/tables.css`` keeps it on one line. Give a ``list-table`` ``:widths: auto``.
- Describe what users see and do (options, defaults, examples, paths), not rule names or internal helpers. Check defaults against ``config/epicc-options.yaml`` and ``epicc <subcommand> --help``.
