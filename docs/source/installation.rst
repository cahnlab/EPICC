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

Name both channels: Snakemake and its executor plugins come from bioconda, and a
Miniforge install searches only conda-forge, so the command can fail without
``-c bioconda``.

``config/epicc-env.txt`` installs Snakemake (9.0 or later) and the SLURM and
generic-cluster executor plugins (the latter is used by the UGE profile). The
SLURM jobstep plugin is pinned below 0.6.1; see :ref:`Resources and Profiles
<ref-resources-profiles>`. If you want to run the pipeline on another platform,
also install the corresponding Snakemake executor plugin (`executor plugin options here`_).

.. _executor plugin options here: https://snakemake.github.io/snakemake-plugin-catalog/index.html

3. Optional: Test install and pre-build the rule-specific conda environments:
.. code-block:: bash

   epicc validate --samples your_samples.tsv --build-envs

!! replace with test !!

This step will create all environments necessary for any data type to be analyzed, and takes around !! replace with average install time !!.
You can use your-samples.tsv instead if you want to limit to the strickly necessary environments.
Rule-specific conda environments (under ``workflow/envs/``) are otherwise created automatically on first run, but if you intend to run snakemake from a node, 
you will need to run this command first to pre-build your environments before starting your run. 
!! improve wording and link to FAQ about this issue !!

4. If needed, set-up your scheduler profile

On a cluster, set up a scheduler profile with
``epicc init-profile`` first; see :ref:`Resources and Profiles
<ref-resources-profiles>`. 
!! Add details about the profiles, the different options, and advise on how to edit them !!

5. Prepare your metadata samplefile and your configuration file !! ref: configuration !!

Using the epicc-builder !!link to epicc-builder!! is recommended to help prepare these files. It contains the same checks than the pipeline, so it would set you up for success.
You can otherwise directly create/edit the metadata and configuration files following the examples in !! link to folder with example!!

