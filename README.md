# Epigenetic Pipeline for Integrative Chromatin Characterization (EPICC)

EPICC is a Snakemake pipeline that takes (epi)genomics data from raw reads to analyses and figures, for each data type and across them: ChIP-seq, CUT&RUN, CUT&Tag, ATAC-seq, RNA-seq, RAMPAGE, small RNA-seq, bisulfite and enzymatic methylation sequencing, and direct methylation from long reads.

- **Documentation:** [epicc-documentation.readthedocs.io](https://epicc-documentation.readthedocs.io/en/latest/) (sources in [`docs/`](docs/source/))
- **Sample sheet and options builder:** [cahnlab.github.io/EPICC](https://cahnlab.github.io/EPICC/)

## What EPICC does

Each row of the sample sheet is one library. Its `Assay` decides how it is processed:

| Assay | Main steps |
|---|---|
| `ChIP`, `CUT_RUN`, `CUT_TAG` | Bowtie2 (or Chromap) alignment, coverage and fold-change tracks, peaks (MACS2 for ChIP-seq; epic2 and SEACR by default for CUT&RUN and CUT&Tag), pseudo-replicates and IDR, differential peaks (MAnorm), motifs on narrow peaks (MEME-ChIP, Tomtom with JASPAR) |
| `ATAC` | Bowtie2 (or Chromap) alignment, Tn5-shifted tracks, MACS2 peaks, differential peaks, motifs |
| `RNAseq` | STAR alignment, coverage tracks (per strand for stranded libraries), gene counts (featureCounts), differential expression (edgeR), RPKM tables, optional Gene Ontology analysis |
| `RAMPAGE` | STAR alignment, TSS tracks and TSS calls |
| `sRNA` | Structural RNA depletion (Infernal and Rfam), ShortStack clusters and miRNAs, one track per read size, differential clusters (edgeR) |
| `WGBS`, `WGBS_nd`, `PBAT`, `EMseq` | Bismark alignment and methylation calls, one track per context, DMRs (metilene or DMRcaller) |
| `dmC` | modBAM (Oxford Nanopore, PacBio) or bedMethyl input, modkit pileup, then the same tracks as bisulfite data, and DMRs (metilene or DMRcaller) |

Across data types, EPICC draws heatmaps, metaplots, genome browser shots, UpSet plots and PCA plots, and every sample gets quality reports (FastQC and fastp for samples with reads, mapping statistics, or read-size statistics for sRNA). Inputs can be SRA accessions, local or remote FASTQ files, or BAM files. One sample can be mapped to several reference genomes.

## Installation

From release 1.0 on, with conda (the package is not out yet):

```bash
conda create -n epicc -y -c conda-forge -c bioconda epicc
conda activate epicc
```

From a clone of this repository, for the latest changes or to develop EPICC, and until release 1.0:

```bash
git clone https://github.com/cahnlab/EPICC.git
cd EPICC
conda create -n epicc -y -c conda-forge -c bioconda --file config/epicc-env.txt
conda activate epicc
export PATH="$PWD:$PATH"   # makes the epicc command available (see Installation to keep it)
```

The rule environments are created by Snakemake the first time they are needed. See [Installation](https://epicc-documentation.readthedocs.io/en/latest/installation.html) for testing the install, building the environments ahead of time, and setting up a cluster profile.

## Quick start

1. Write a sample sheet and an options file with the [builder](https://cahnlab.github.io/EPICC/), or start from `config/example_samples.tsv` and `config/epicc-options.yaml`. A sample sheet is a tab-separated file with one row per library (the accessions here are placeholders):

   ```
   Assay	Genome	Levels	Replicate_ID	Read_files	Read_layout	IP_target	Control	Peak_type
   ChIP	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12345	PE	H3K9me2	WT_leaf_ChIP_Input_rep1	broad
   ChIP	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12346	PE	Input
   RNAseq	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12347	PE
   ```

   The options file names each reference genome (its FASTA and GFF files) under `genomes:`, and any option you change from the defaults. See [Configuration](https://epicc-documentation.readthedocs.io/en/latest/configuration.html).

2. Check the setup with a dry-run:

   ```bash
   epicc validate --options my_options.yaml --samples my_samples.tsv
   ```

3. Run the pipeline, locally or on a cluster:

   ```bash
   epicc run --options my_options.yaml --samples my_samples.tsv --cores 12
   epicc run --options my_options.yaml --samples my_samples.tsv --profile profiles/slurm
   ```

   For a cluster, first adapt the profile to your site, in `profiles/slurm/config.yaml` or in a copy made with `epicc init-profile slurm my-cluster`. A UGE/SGE profile is in `profiles/uge/`. See [Resources and Profiles](https://epicc-documentation.readthedocs.io/en/latest/configuration.html#resources-and-profiles) for the settings to adapt and how to give rules more memory or time.

4. Once a run is done, make more plots on regions or genes of your choice:

   ```bash
   epicc output --plot-type heatmap --input-file my_regions.bed --ref-genome ColCEN --env all
   ```

   See [Usage](https://epicc-documentation.readthedocs.io/en/latest/usage.html) for every subcommand and plot type, and [Output](https://epicc-documentation.readthedocs.io/en/latest/output.html) for what the results folder holds.

## Documentation

- [Installation](https://epicc-documentation.readthedocs.io/en/latest/installation.html): install, test, environments and cluster profiles
- [Configuration](https://epicc-documentation.readthedocs.io/en/latest/configuration.html): the builder, the sample sheet, every option, resources and profiles
- [Usage](https://epicc-documentation.readthedocs.io/en/latest/usage.html): a quick start, then each `epicc` subcommand and its options, extra outputs with `epicc output`, the sample cache
- [Output](https://epicc-documentation.readthedocs.io/en/latest/output.html): the results folder, quality reports, and the outputs of each data type
- [FAQ](https://epicc-documentation.readthedocs.io/en/latest/faq.html)
- [Help - GO and Rfam](https://epicc-documentation.readthedocs.io/en/latest/help.html): preparing Gene Ontology files and a structural RNA file
- [Development](https://epicc-documentation.readthedocs.io/en/latest/development.html): how to contribute, run the tests and build the documentation
- [Credits](https://epicc-documentation.readthedocs.io/en/latest/credits.html): citation and the tools EPICC uses

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request. [Development](https://epicc-documentation.readthedocs.io/en/latest/development.html) explains how to set up, test and submit a change. The user documentation is in [`docs/`](docs/source/); a change that users would notice updates it in the same pull request.

## License

This project is licensed under the MIT License, a permissive license that allows use, modification, and distribution (including commercially), provided the copyright notice and license text are retained. See the [LICENSE](LICENSE) file for full details.

## Citation

Until EPICC (formerly the Epigenetic Button) is published under its own name, if you use it in your research, please cite:

```
Cahn, J., Regulski, M., Lynn, J. et al. MaizeCODE reveals bi-directionally expressed enhancers that harbor molecular signatures of maize domestication. Nat Commun 15, 10854 (2024). https://doi.org/10.1038/s41467-024-55195-w
```

EPICC is built on many tools developed by others; please cite the ones your analysis used. They are listed, with their references, in [Credits](https://epicc-documentation.readthedocs.io/en/latest/credits.html#references).

## Contact

For questions or support, please open an issue in the GitHub repository.
