Installation
------------

EPICC needs conda. If you do not have it yet, follow the directions `on the conda website linked here`_.

.. _on the conda website linked here: https://docs.conda.io/projects/conda/en/stable/user-guide/install/

1. Install EPICC, in one of two ways:

- **With conda** (the simplest): one command installs EPICC and everything it needs to start.
- **From a clone of its repository**: to use the latest changes before they are released, or to change EPICC yourself.

**With conda**

.. note::

   The conda package comes with release 1.0, which is not out yet. Until then, install EPICC from a clone, as described below.

.. code-block:: bash

   conda create -n epicc -y -c conda-forge -c bioconda epicc
   conda activate epicc
   epicc --version

The last command shows the version installed. The ``epicc`` command now works in any folder, each time you have activated the environment.

Make a folder for your project and start ``epicc`` from there: the results, the genomes and the logs are written in the folder you start it from. EPICC's own files, such as the default options and the example sample file, are in ``$CONDA_PREFIX/share/epicc/``. Do not edit them there, since an update replaces them: copy what you need into your project.

.. code-block:: bash

   mkdir my_project
   cd my_project
   cp "$CONDA_PREFIX/share/epicc/config/epicc-options.yaml" my_options.yaml
   cp "$CONDA_PREFIX/share/epicc/config/example_samples.tsv" my_samples.tsv

Where these pages name a file such as ``config/epicc-options.yaml`` or ``tools/epicc-builder.html``, look for it in that folder.

To update EPICC later, with its environment activated:

.. code-block:: bash

   conda update -c conda-forge -c bioconda epicc

Then go on to step 2.

**From a clone**

Clone the repository:

.. code-block:: bash

   git clone https://github.com/cahnlab/EPICC.git

Or via SSH:

.. code-block:: bash

   git clone git@github.com:cahnlab/EPICC.git

Then enter the directory:

.. code-block:: bash

   cd EPICC

Install Snakemake and other required packages from the dependency file and activate the environment:

.. code-block:: bash

   conda create -n epicc -y -c conda-forge -c bioconda --file config/epicc-env.txt
   conda activate epicc

Name both channels: Snakemake and its executor plugins come from bioconda, and a Miniforge install searches only conda-forge, so unless bioconda is already in your conda configuration, the command fails without ``-c bioconda``.

``config/epicc-env.txt`` installs Snakemake (9.0 or later) and the SLURM and generic-cluster executor plugins (the latter is used by the UGE profile). It leaves out release 0.6.1 of the SLURM jobstep plugin; see :ref:`Resources and Profiles <ref-resources-profiles>`. If you want to run the pipeline on another platform, also install the corresponding Snakemake executor plugin (`executor plugin options here`_).

.. _executor plugin options here: https://snakemake.github.io/snakemake-plugin-catalog/index.html

Then make the ``epicc`` command available from any folder, by adding the EPICC folder to your ``PATH`` (type this in the EPICC folder). The first line is for this session; the second adds it to ``~/.bashrc`` for the next ones (with zsh, the default shell on macOS, write ``~/.zshrc`` instead):

.. code-block:: bash

   export PATH="$PWD:$PATH"
   echo "export PATH=\"$PWD:\$PATH\"" >> ~/.bashrc

2. Test the installation and pre-build the rule environments (optional, but required if you will launch runs from inside a cluster job).

In a clone:

.. code-block:: bash

   epicc validate --build-envs --options tests/integration/data/test_options_pombe.yaml

This checks the installation on the small *S. pombe* test set shipped with EPICC (ChIP-seq, RNA-seq and small RNA samples): it validates the options file and sample file, runs a Snakemake dry-run, then creates the rule-specific conda environments defined in ``workflow/envs/``. It needs internet access, to look up the test samples' SRA accessions and to download the packages, but downloads no reads. It builds five of the six environments; only the methylation environment is left, and it is created the first time you analyse WGBS, PBAT, EM-seq or dmC samples. Building them takes from 5 to 30 minutes, depending on your conda settings and cluster performance, and about 6.5 GB of disk space, in ``.snakemake/conda/`` of the EPICC folder.

The test set is not part of the conda package. With EPICC installed by conda, or to build only the environments your own samples need, run the same command with your files instead (step 4 says how to make them):

.. code-block:: bash

   epicc validate --build-envs --options my_options.yaml --samples my_samples.tsv

Without this step, each environment is created automatically the first time a rule needs it. That fails on some clusters when the run is launched from inside a job (for example with ``sbatch``): there, build the environments with the command above from a login node first. See :ref:`Installing the software before a run <ref-build-envs>`.

With EPICC installed by conda, these environments are built again in each folder you start ``epicc`` from. To build them once for all your projects, see :ref:`Software environments <ref-software-environments>`.

3. If you run EPICC on a cluster, set up your scheduler profile.

A profile tells Snakemake how to submit jobs to your scheduler. EPICC ships templates for SLURM (``profiles/slurm/``) and for UGE/SGE (``profiles/uge/``). Without ``--profile``, ``epicc`` uses the SLURM profile when ``sbatch`` is available, and otherwise runs locally on half of the available cores (set another number and force local execution with ``--cores``). To use the UGE profile, pass ``--profile profiles/uge`` in a clone. With EPICC installed by conda, these two folders are not in your project: make a copy with ``epicc init-profile`` (below) and give its name.

In a clone, you can edit the shipped profile in place, in ``profiles/slurm/config.yaml``. With EPICC installed by conda, or to keep your site settings outside the EPICC folder (so that updating EPICC does not touch them, and one profile serves several projects), install a copy under a name of your choice:

.. code-block:: bash

   epicc init-profile slurm my-cluster    # SLURM
   epicc init-profile uge my-cluster      # UGE/SGE

This copies the template to ``~/.config/snakemake/my-cluster/config.yaml``; pass ``--profile my-cluster`` to ``epicc run`` and ``epicc validate`` to use it.

In either file, look at the lines marked ``EDIT:``. In the SLURM profile they are commented out; uncomment and fill in the ones your cluster needs, such as the SLURM account (``slurm_account``) if your cluster requires one. In the UGE profile they explain the two parts of the ``qsub`` command whose names change from one cluster to another: the parallel environment and the memory request. You can also change the number of jobs submitted at once (``jobs:``, 16 by default) and the default wall time, and add per-rule resources or extra scheduler flags (a QoS, for example) under ``set-resources:``.

Per-rule memory and run times are set in ``profiles/default/config.yaml`` and apply everywhere; settings in your cluster profile take precedence. See :ref:`Resources and Profiles <ref-resources-profiles>` for all options.

4. Prepare your sample file and options file (see :ref:`Configuration <configuration>`).

The `EPICC builder`_ is the recommended way to write both files. It runs in your browser, checks the sample file and options file as the pipeline does, and exports files ready for ``epicc run``. The same page comes with EPICC as ``tools/epicc-builder.html``, and can be opened directly from there.

.. _EPICC builder: https://cahnlab.github.io/EPICC/

You can also write or edit the files by hand, starting from the annotated examples in the `config folder`_: ``config/example_samples.tsv`` for the sample sheet and ``config/epicc-options.yaml`` for the options.

.. _config folder: https://github.com/cahnlab/EPICC/tree/main/config
