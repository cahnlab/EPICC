Installation
------------

1. Clone the repository:

.. code-block:: bash

   git clone https://github.com/cahnlab/EPICC.git

Or via SSH:

.. code-block:: bash

   git clone git@github.com:cahnlab/EPICC.git

Then enter the directory:

.. code-block:: bash

   cd EPICC

2. Install Snakemake and other required packages from the dependency file and activate the environment:

.. code-block:: bash

   conda create -n epicc -y -c conda-forge -c bioconda --file config/epicc-env.txt
   conda activate epicc

If you do not have conda yet, follow the directions `on the conda website linked here`_.

.. _on the conda website linked here: https://docs.conda.io/projects/conda/en/stable/user-guide/install/

Name both channels: Snakemake and its executor plugins come from bioconda, and a Miniforge install searches only conda-forge, so unless bioconda is already in your conda configuration, the command fails without ``-c bioconda``.

``config/epicc-env.txt`` installs Snakemake (9.0 or later) and the SLURM and generic-cluster executor plugins (the latter is used by the UGE profile). It leaves out release 0.6.1 of the SLURM jobstep plugin; see :ref:`Resources and Profiles <ref-resources-profiles>`. If you want to run the pipeline on another platform, also install the corresponding Snakemake executor plugin (`executor plugin options here`_).

.. _executor plugin options here: https://snakemake.github.io/snakemake-plugin-catalog/index.html

Then make the ``epicc`` command available from any folder, by adding the EPICC folder to your ``PATH`` (type this in the EPICC folder). The first line is for this session; the second adds it to ``~/.bashrc`` for the next ones (with zsh, the default shell on macOS, write ``~/.zshrc`` instead):

.. code-block:: bash

   export PATH="$PWD:$PATH"
   echo "export PATH=\"$PWD:\$PATH\"" >> ~/.bashrc

3. Test the installation and pre-build the rule environments (optional, but required if you will launch runs from inside a cluster job):

.. code-block:: bash

   epicc validate --build-envs --options tests/integration/data/test_options_pombe.yaml

This checks the installation on the small *S. pombe* test set shipped with EPICC (ChIP-seq, RNA-seq and small RNA samples): it validates the options file and sample file, runs a Snakemake dry-run, then creates the rule-specific conda environments defined in ``workflow/envs/``. It needs internet access, to look up the test samples' SRA accessions and to download the packages, but downloads no reads. It builds five of the six environments; only the methylation environment is left, and it is created the first time you analyse WGBS, PBAT, EM-seq or dmC samples. Building them takes from 5 to 30 minutes, depending on your conda settings and cluster performance, and about 6.5 GB of disk space, in ``.snakemake/conda/`` of the EPICC folder.

To build only the environments your own samples need, run the same command with your files instead:

.. code-block:: bash

   epicc validate --build-envs --options my_options.yaml --samples my_samples.tsv

Without this step, each environment is created automatically the first time a rule needs it. That fails on some clusters when the run is launched from inside a job (for example with ``sbatch``): there, build the environments with the command above from a login node first. See :ref:`Installing the software before a run <ref-build-envs>`.

4. If you run EPICC on a cluster, set up your scheduler profile.

A profile tells Snakemake how to submit jobs to your scheduler. EPICC ships templates for SLURM (``profiles/slurm/``) and for UGE/SGE (``profiles/uge/``). Without ``--profile``, ``epicc`` uses the SLURM profile when ``sbatch`` is available, and otherwise runs locally on half of the available cores (set another number and force local execution with ``--cores``). To use the UGE profile, pass ``--profile profiles/uge``.

You can edit the shipped profile in place, in ``profiles/slurm/config.yaml``. To keep your site settings outside the EPICC folder (so that updating EPICC does not touch them, and one profile serves several projects), install a copy under a name of your choice instead:

.. code-block:: bash

   epicc init-profile slurm my-cluster    # SLURM
   epicc init-profile uge my-cluster      # UGE/SGE

This copies the template to ``~/.config/snakemake/my-cluster/config.yaml``; pass ``--profile my-cluster`` to ``epicc run`` and ``epicc validate`` to use it.

In either file, look at the lines marked ``EDIT:``. In the SLURM profile they are commented out; uncomment and fill in the ones your cluster needs, such as the SLURM account (``slurm_account``) if your cluster requires one. In the UGE profile they explain the two parts of the ``qsub`` command whose names change from one cluster to another: the parallel environment and the memory request. You can also change the number of jobs submitted at once (``jobs:``, 16 by default) and the default wall time, and add per-rule resources or extra scheduler flags (a QoS, for example) under ``set-resources:``.

Per-rule memory and run times are set in ``profiles/default/config.yaml`` and apply everywhere; settings in your cluster profile take precedence. See :ref:`Resources and Profiles <ref-resources-profiles>` for all options.

5. Prepare your sample file and options file (see :ref:`Configuration <configuration>`).

The `EPICC builder`_ is the recommended way to write both files. It runs in your browser, checks the sample file and options file as the pipeline does, and exports files ready for ``epicc run``. The same page is in your EPICC folder as ``tools/epicc-builder.html``, and can be opened directly from there.

.. _EPICC builder: https://cahnlab.github.io/EPICC/

You can also write or edit the files by hand, starting from the annotated examples in the `config folder`_: ``config/example_samples.tsv`` for the sample sheet and ``config/epicc-options.yaml`` for the options.

.. _config folder: https://github.com/cahnlab/EPICC/tree/main/config
