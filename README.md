# Epigenetic Pipeline for Integrative Chromatin Characterization (EPICC) 
# aka Epigenetic Button

A Snakemake-based pipeline for analyzing and integrating various types of (epi)genomics datasets, including histone and transcription factor ChIP-seq, RNA-seq, RAMPAGE, small RNA-seq, and methylC-seq.

## Complete documentation: [Read the docs](https://epicc-documentation.readthedocs.io/en/latest/) (sources in [`docs/`](docs/source/))

## Sample sheet and options builder: [cahnlab.github.io/EPICC](https://cahnlab.github.io/EPICC/)

## Overview

EpigeneticButton is a comprehensive pipeline that processes and analyzes multiple types of genomics data. It provides an automated workflow for:
- Data preprocessing and quality control
- Read mapping and alignment
- Peak calling and differential expression analysis
- Data integration and visualization

## Features

- **Multiple Data Types Support**:
  - ChIP-seq — histone marks (broad peaks) and transcription factors (narrow peaks)
  - CUT&RUN / CUT&Tag — broad and narrow peak calling
  - ATAC-seq
  - RNA-seq
  - RAMPAGE
  - small RNA-seq
  - MethylC-seq — Bisulfite sequencing via Bismark (WGBS, WGBS_nd, PBAT, EMseq)
  - Direct Methylation (dmC) — Long-read native methylation (ONT, PacBio)

- **Automated Analysis**:
  - Reference genome preparation
  - Sample-specific processing
  - Data type-specific analysis
  - Combined analysis across samples
  - Quality control and reporting
  - Additional output options such as heatmaps, metaplots and browsers

- **Flexible Configuration**:
  - Local HTML builder (`tools/epicc-builder.html`) to build and validate sample sheets and options files
  - Customizable mapping parameters
  - Configurable analysis options
  - Resource management
  - Parallel processing

## Installation

1. Clone the repository:
```bash
git clone https://github.com/cahnlab/EPICC.git
```
or for ssh connection
```bash
git clone git@github.com:cahnlab/EPICC.git
```
```bash
cd EPICC
```

2. Install snakemake and other required packages from the dependency file. Snakemake and its executor plugins come from the bioconda channel, so name it along with conda-forge: a Miniforge install searches only conda-forge, and the command fails without it:
```bash
conda create -n epicc -y -c conda-forge -c bioconda --file config/epicc-env.txt
conda activate epicc
```
If you want to run the pipeline on a different platform than locally or slurm, you will need to also install the corresponding snakemake-executor-plugin

## Usage

### Configuration

For new users, it is recommended to use the HTML builder, online at https://cahnlab.github.io/EPICC/ or locally at `tools/epicc-builder.html` (open directly in a browser; it loads its Tabulator and js-yaml libraries from a CDN, so it needs an internet connection) to build and validate your sample metadata file and choose analysis options.

1. Prepare your sample metadata file (start from the documented template at `config/example_samples.tsv` and pass yours via `epicc run --samples ...`) with the required columns below (see Input requirements for more details specific to each data-type):
   - `Assay`: Type of assay — the experimental method only [`ChIP` | `CUT_RUN` | `CUT_TAG` | `ATAC` | `RNAseq` | `RAMPAGE` | `sRNA` | `WGBS` | `WGBS_nd` | `PBAT` | `EMseq` | `dmC`].
   - `Genome`: Reference genome name (e.g. `ColCEN`, `Spombe`), or a comma-separated list (e.g. `B73,W22`) to map the same reads to several references
   - `Levels`: Experimental conditions as comma-separated `factor:level` pairs (e.g. `genotype:WT,tissue:leaf`)
   - `Replicate_ID`: Replicate identifier (e.g. `rep1`, `rep2`)
   - `Read_files`: Path to FASTQ files, SRA accession (e.g. `SRR12345678`), HTTP(S) URL, or public `s3://bucket/key` URI; a BAM for any assay (see [BAM inputs](#bam-inputs)), and a modBAM or bedMethyl for dmC. For PE FASTQs, comma-separate R1 and R2 paths. Use `+` to merge multiple SRA accessions or FASTQ files (e.g. `SRR111+SRR222`, or `a.fq.gz+b.fq.gz`); BAM/bedMethyl inputs must be merged upstream. SAM files are not accepted (convert them with `samtools view -b`).
   - `Read_layout`: [`PE` | `SE`]
   - `IP_target`: Required for pulldown assays (`ChIP`/`CUT_RUN`/`CUT_TAG`) — the IP target (e.g. `H3K9me2`) or control type (e.g. `Input`, `WCE`, `IgG`). Leave blank for other assays.
   - `Control`: Sample_ID of the control sample for this IP (e.g. `WT_leaf_ChIP_Input_rep1`). Sample_IDs are derived from the other columns — see [Sample file configuration](#sample-file-configuration). Required for pulldown and RAMPAGE IP samples. Leave blank for plain controls and non-pulldown assays.
   - `Peak_type`: [`broad` | `narrow`] — the peak-calling type, kept separate from the assay. Required on `ChIP`/`CUT_RUN`/`CUT_TAG` rows that call peaks (those with a `Control`); optional on a control-only row, which calls no peaks; blank on every other assay.
   - `Comments`: Optional free text for your own notes. Never read by the pipeline. The column may be omitted entirely.

2. Update `config/epicc-options.yaml` with your paths and parameters:
   - Sample file: pass via `epicc run --samples` on the command line, or set `sample_file:` in the options file
   - Reference genome files: define each genome under the `genomes:` namespace (see [below](#common-to-all-types-of-samples) for format details)
   - Analysis parameters / options
   - Species-specific parameters
   - Resources allocation
   
3. If you are running the pipeline on a cluster, set up a cluster execution profile. EPICC ships templates for SLURM (`profiles/slurm/config.yaml`) and UGE/SGE (`profiles/uge/config.yaml`). Two setup paths:

   **Option A — `epicc init-profile` (recommended; works for both git-clone and conda-install):**
   ```bash
   epicc init-profile slurm my-cluster    # SLURM
   epicc init-profile uge my-cluster      # UGE/SGE
   ```
   This copies the template to `~/.config/snakemake/my-cluster/config.yaml`. Open that file and edit every line marked `EDIT:` for your site (SLURM account, TMPDIR routing, per-rule resource overrides). Then run the pipeline with `--profile my-cluster`.

   **Option B — edit the bundled template in place (git-clone only):**
   Edit `profiles/slurm/config.yaml` directly and pass `--profile profiles/slurm` to `epicc run`. Convenient for single-user setups; not portable across conda-installed instances.

   The SLURM profile defaults to 16 parallel jobs (`jobs: 16`). Per-rule resource overrides go in `set-resources:` (and thread counts in `set-threads:`) within the profile, e.g. `runtime: "4d"` or `slurm_partition: "long"` for one rule. `epicc` merges them over the shipped per-rule defaults (`profiles/default`) key by key, so the rule's other resources keep their defaults. An entry naming a rule the workflow doesn't have, a typo for instance, gets a warning listing the unknown names (Snakemake would ignore it without a word). Memory units are in MB.

4. Default options: 
   - Full analysis: By default, a full analysis is performed form raw data to analysis plots. Change `full_analysis` in the options file ([see below](#main-output-options)).
   - No Gene Ontology analysis: Due to the difficulty in automating building a GO database, this option is OFF by default. Change `GO` option in the options file. Please refer to Additional output options #2 below and [Help GO](Help/Gene_Ontology.md) before setting it to `true` as it requires 2 other files. These files are available for Arabidopsis thaliana (Tair10 / ColCEN assembly) and Maize B73 (v5 or NAM assembly) in the `data` folder.
   - No TE analysis: By default, no analysis on transposable elements is performed. Change `te_analysis` in the options file ([see below](#main-output-options)).
   - For ChIP-seq and ATAC-seq: the default aligner is bowtie2. Set `chip_aligner`/`atac_aligner` to `"chromap"` for ~10x faster mapping — recommended for SE-only datasets; PE data shows only 11–28% properly-paired reads with chromap vs 99%+ with bowtie2 (chromap maps ends independently, causing one mate to be MAPQ-filtered). Mapping strategy options are available via `chip_mapping_strategy` ([see below](#chip-mapping-parameters)). When using `repeat` or `repeatall` strategies, bowtie2 is used automatically regardless of the aligner setting.
   - For sRNA-seq: the default is not based on NEXTflex v3 library preparation. If your data was made with this kit, an additional deduplication and read trimming is required. To turn it ON, set `nextflex_v3_deduplication: true` in the options file. The deduplication then cuts the 4 random nt from each end of a read and keeps inserts of at least `min_read_length` (sRNA, default 15 nt), so that length is the shortest read mapped with or without NEXTflex. With `trimmed_fastqs: true` the reads go straight to mapping as given and the deduplication does not run (a warning says so). See [Known issues #2](#known-potential-issues) below if you have mixed libraries.
   - For sRNA-seq, read sizes: `min_read_length` (sRNA) is the shortest read kept. One bigwig track is made per read size from `srna_min_size` to `srna_max_size` (the track sizes), and `srna_heatmap_sizes` picks the sizes drawn as heatmap columns. The max track size must be at least the min, the min track size at least the min read length, and each heatmap size must lie within the min and max track sizes and be listed once, since a heatmap column is drawn from its size's bigwig track (sizes may be quoted, and `srna_heatmap_sizes` may be a single size); a run stops at startup otherwise, with or without sRNA samples, and the builder checks the same before export. So the smallest heatmap size is always set by the min track size. With `trimmed_fastqs: true` no length filter runs, so the min track size can go down to 1 nt, but mapping reads shorter than 15 nt is not advisable: ShortStack aligns with one mismatch, and by chance alone a 12-nt read matches a 135 Mb plant genome at several hundred places and a 15-nt read at about ten; chance matches become rare from about 18 nt.
   - For sRNA-seq: structural RNAs are filtered out before ShortStack analysis. The structural RNA FASTA is derived automatically with Infernal/Rfam, and only the Rfam classes in `structural_rna_classes.filter` are depleted — by default rRNA, tRNA and all snRNAs (snoRNAs included), so miRNA and other Rfam families are kept. Classes in `structural_rna_classes.keep` are exempt from `filter` (keep wins over filter); `filter: []` turns depletion off entirely (it replaced `structural_rna_depletion: false`; that old toggle now stops the run). Genomes are annotated with Rfam 15.1, downloaded once into `genomes/rfam/15.1/` (`rfam_pin_release: true`). Set it to `false` (or pass `--no-rfam-pin-release`) for the current Rfam release, read from Rfam at each start and recorded in `results/.epicc/rfam_release.json` (never older than 15.1; while another run is going in the same EPICC folder, the recorded release is used and nothing is queried). A new release reruns the Rfam annotation (cmscan) of every genome depleted against Rfam, then depletion and ShortStack for its sRNA samples. Each release's annotation, class selection and index are kept in `genomes/structural_RNAs/<GENOME>/rfam_<release>/`, so going back to a release reuses them. Files from before the pin are no longer used and can be deleted: `Rfam.cm*`, `Rfam.clanin` and `family.txt.gz` directly under `genomes/rfam/` (about 1 GB), and the files directly under `genomes/structural_RNAs/<GENOME>/` with the `genomes/structural_RNAs/<GENOME>_bt2_index/` folders. The Rfam scan (cmscan) of a genome is one job with the threads and memory the profile gives the `build_structural_rna_db` rule (16 threads and 32 GB in the default profile): it scans several chromosomes at once, the largest first, each with as many threads as that memory allows (about 0.7 GB plus 125 MB per thread), so a site profile that gives the rule less memory gets fewer threads per chromosome rather than a failed job. It also keeps to the memory the machine has free, and when the job is not confined to its own cores (a local run with `--cores` below the machine's), to the threads the rule was given, running as many chromosomes at once as is fastest for their sizes. A genome where no structural RNA is found (or where `structural_rna_classes` keeps none) is not depleted: its sRNA reads go to ShortStack as they are, and the log warns about it. To supply your own FASTA, set `structural_rna_fafile` for the genome (see [Help structural RNAs](Help/Structural_RNAs_Rfam.md)); it is used as given.
   - For sRNA-seq: the default is to only perform *de novo* micro RNA identification (`--dn_mirna` argument in ShortStack). If you also want the known microRNAs, download the fasta file from [miRbase](https://www.mirbase.org), filter it for your species of interest, and add to the `shortstack_params` entry in the options file `--known_miRNAs <path/to/known_miRNA_file.fa>`. Each library's ShortStack output (the miRNA calls in `MIRNAs/`, `Results.gff3`, the strucVis plots) is in `results/sRNA/mapped/<sample>/shortstack/`, a link into the sample cache; its files are named after the sample's cache ID rather than its name.

### Running the Pipeline

The main entry point is the `epicc` CLI wrapper at the repository root. It handles configuration validation, TMPDIR routing, and cluster profile detection automatically.

1. To run the pipeline locally:
```bash
epicc run --samples config/my_samples.tsv --cores 12
```

A local run is also limited to the machine's memory: `epicc` passes it to Snakemake as `--resources mem_mb=` (inside a SLURM allocation, the allocation's memory), so jobs that together would need more wait, and a job asking for more than the machine has gets what it has. To set another limit, pass it after `--`: `epicc run ... -- --resources mem_mb=64000` (other resources given there without `mem_mb` get the machine's added). A run sent to a cluster with `-- --executor ...` instead of a profile gets no limit.

2. To run the pipeline on a SLURM cluster:
```bash
epicc run --samples config/my_samples.tsv --profile profiles/slurm
```

To reduce terminal output, redirect to a log and run in the background:
```bash
epicc run --samples config/my_samples.tsv --profile profiles/slurm > epicc.log 2>&1 &
```

3. To run the pipeline on a UGE cluster (using qsub):
```bash
epicc run --samples config/my_samples.tsv --profile profiles/uge
```

*If using a profile, review and adapt the profile config to your cluster before running.*

Paths given on the command line (`--options`, `--samples`, `--output-dir`, `--genome-dir`, `--te-file`, `--extra-tracks`, and `epicc output`'s `--input-file` and `--background`) are relative to the directory you type the command in, whether `epicc` runs from a clone or an install. Paths written inside the options file (`sample_file`, `output_dir`, the genome `*_file` fields) stay relative to the repository root, as are the defaults (`config/epicc-options.yaml`, `results`, `genomes`). `--profile` is passed on as given, since it can be a profile name: in a clone a relative profile directory is read from the repository root (`profiles/slurm`).

4. Additional `epicc run` flags:
   - `--options FILE` — options YAML (default: `config/epicc-options.yaml`)
   - `--output-dir DIR` — results directory prefix (default: `results`)
   - `--genome-dir DIR` — genome directory prefix (default: `genomes`)
   - `--analysis-name NAME` — override `analysis_name` from the options file (also on `epicc validate` and `epicc output`). It names the run's combined outputs, so it must not contain `__`, `/`, whitespace or shell-special characters, or start/end with `_`
   - `--keep-intermediates TIER` — intermediate file retention: `none`, `standard` (default), `custom`, `all`. Every tier but `all` deletes the processed reads (trimmed FASTQs; for sRNA also the deduplicated and depleted reads) once they are aligned, to save disk space. If you are likely to add a reference genome or change alignment settings in a later run, use `all`, or `custom` with `keep_trimmed_fastqs: true`: otherwise that run downloads and trims every sample's reads again and realigns them for the genomes already done
   - `--use-node-tmpdir` — put each job's temporary folder under the cluster's TMPDIR instead of the output directory (see TMPDIR routing below)
   - `--target TARGET` — named target (default: `all`), e.g. `map_only`
   - `--until RULE` — stop after this rule completes
   - `--forcerun RULE [RULE ...]` — force re-execution of specific rules. A `--forcerun` (or `--until`) also given after `--` is added to this one rather than replacing it
   - `--no-rerun-incomplete` — skip re-running Snakemake-flagged incomplete jobs from prior interrupted runs
   - These four are also on `epicc validate`, whose dry-run (and `--dag`, `--rulegraph`, `--build-envs`) then plans the same jobs as the run
   - `--ref-genome GENOME` — analyze only the samples mapped to `GENOME` (sets `only_genome`); other genomes in a multi-genome sample sheet are skipped and need no entry in the options file
   - `--te-file PATH` — TE annotation (`.bed(.gz)` or `.gff3(.gz)`, local or URL) for the analyzed genome, used in place of `genomes.<GENOME>.te_file` for this run. It applies to `--ref-genome`, or to the sample sheet's genome when there is only one. The file is prepared under a tag taken from its name (`genomes/<GENOME>/<GENOME>__TE_file_<tag>.bed`), and the TE outputs it produces are named `all_TEs_<tag>`, so the options-file TE file and its results are left as they are and nothing reruns when you switch back. Combine with `--te-analysis` to turn the TE analyses on
   - `--jaspar-db VALUE` or `--jaspar-db GENOME1=VALUE1,GENOME2=VALUE2` — JASPAR motif database tomtom compares the motifs with: one value for every genome, or one per genome. A value is what `genomes.<GENOME>.jaspar_db` takes (`auto`, a JASPAR group, `all`, a URL or a MEME file; see Finding motifs below). Also on `epicc validate` and `epicc output`
   - `--no-jaspar-pin-release` / `--jaspar-pin-release` — use the latest JASPAR release instead of the pinned 2026 (sets `jaspar_pin_release`)
   - `--force-bam-realign` / `--no-force-bam-realign` — start every BAM sample new to the output directory from its reads (taken out of the BAM, then trimming, alignment and every other step) instead of using its alignment as it is (sets `force_bam_realign`; see [BAM inputs](#bam-inputs)). Also on `epicc validate` and `epicc output`.
   - `--no-rfam-pin-release` / `--rfam-pin-release` — annotate structural RNAs with the current Rfam release instead of the pinned 15.1 (sets `rfam_pin_release`). Also on `epicc validate` and `epicc output`: give `output` the flag the run had, so its sRNA targets use the run's release
   - `-- SNAKEMAKE_ARGS` — anything after `--` is forwarded directly to Snakemake

5. Optional: validate configuration and generate a workflow graph before running:
```bash
epicc validate --samples config/my_samples.tsv --dag dag.png
epicc validate --samples config/my_samples.tsv --rulegraph rules.png
```

*For a full list of epicc subcommands run `epicc --help` or `epicc <subcommand> --help`. For Snakemake's own options: https://snakemake.readthedocs.io/en/stable/*

### Conda environment maintenance

Rule-specific conda environments are defined under `workflow/envs/` and are created automatically on first use by Snakemake. When YAML files are updated (e.g. after a pipeline upgrade), orphaned environment directories may accumulate under `.snakemake/conda/`. To clean them up:
```bash
snakemake --sdm conda --conda-cleanup-envs
```

The shipped SLURM profile (`profiles/slurm/config.yaml`) sets `conda-cleanup-pkgs: tarballs`, which frees downloaded package archives after each environment is built without removing the installed environment itself.

#### Pre-building envs before sbatch-wrapped runs

On some clusters, `conda env create --prefix` fails when invoked from inside a SLURM job allocation, while the same command works from a login node. If you launch `epicc run` via `sbatch`, build all rule envs once from a login or dev node first:

```bash
epicc validate --build-envs --options config/epicc-options.yaml --samples your_samples.tsv
```

This runs the standard configuration checks and dry-run, then calls `snakemake --conda-create-envs-only` to populate `.snakemake/conda/`. Subsequent sbatch-wrapped runs will reuse the pre-built envs and skip the failing creation step.

### TMPDIR routing

By default, every pipeline job sets `TMPDIR` (and `TMP`, `TEMP` and `TEMPDIR`, which some tools read instead) to a folder of its own under `{output_dir}/.tmp/`, named after the job and the shell that runs it: `results/.tmp/<SLURM_JOB_ID>.<PID>.XXXXXX`, or `results/.tmp/local@<host>.<PID>.XXXXXX` for a job outside a SLURM job of its own. Tools that spill large temporary data through `TMPDIR` — such as samtools sort, fasterq-dump, and deeptools — therefore write to the project filesystem rather than the cluster's `/tmp`. This avoids `ENOSPC` errors on sites where `/tmp` is a tmpfs sized to the job's RAM allocation.

To use the cluster's own temporary space instead, pass `--use-node-tmpdir` on the command line or set `use_node_tmpdir: true` in `config/epicc-options.yaml`. This does **not** mean "use `/tmp`": each job's folder is then made under the `TMPDIR` it inherits from the environment (`<TMPDIR>/epicc.XXXXXX`, removed when the job ends). It is still a folder of its own: rules write fixed file names in `TMPDIR`, and two jobs sharing one, as they would on a node whose `/tmp` is shared, can corrupt each other's output (two `samtools sort` runs given the same temp prefix both exit 0 with reads missing). The inherited `TMPDIR` is, in order:

1. `TMPDIR` exported in the shell you launch from — it reaches the jobs, because the SLURM plugin submits with `sbatch --export=ALL`
2. `TMPDIR` set by the site: a SLURM prolog, `job_container/tmpfs`, or an environment module
3. `TMPDIR` set by the SLURM profile's `precommand` — this is the case where it finally takes effect, since nothing overwrites it afterwards
4. `/tmp`, which Snakemake exports when nothing above set one

So directing temp work at node-local NVMe scratch, or at a filesystem that isn't under metadata pressure, is just `export TMPDIR=...` before the run. `fasterq-dump` is explicit about this (`--temp "${TMPDIR:-/tmp}"`), and sort, samtools and deeptools follow `TMPDIR` the same way. A job killed with `SIGKILL` leaves its folder there; `epicc clean --tmp` does not look outside the output directory.

Some rules opt out in either mode: `make_STAR_indices` and `align_rna` deliberately keep STAR's temp work in the `genomes/` tree and the sample cache to stay off any tmpfs, and Bismark (`align_bismark`, `extract_bismark`) keeps its temp work in the sample cache. So `use_node_tmpdir` reduces project-filesystem load without eliminating it.

Each scratch directory is removed by an `EXIT` trap when its job finishes, including on most failures — but `SIGKILL` escapes the trap, so jobs killed by a SLURM timeout, an OOM kill, or a node failure leak one each. To reclaim them:

```bash
epicc clean --tmp
```

It looks in the run's output directory: `--output-dir`, else `output_dir` from the options file (`--options`, default `config/epicc-options.yaml`), else `results/`. `--intermediates` uses the same one.

This only removes a directory when both safety conditions hold: its job is over, and it has not been modified for `--tmp-min-age` hours (default 6). A SLURM job's directory is kept while the job is queued or running; if `squeue` is unavailable, every SLURM-named directory is skipped rather than assumed dead. A local job's directory is kept while the shell named in it still runs, and one made on another host is left for `epicc clean` run there, since only that host can see its processes. Directories it leaves alone are listed with the reason.

Note that this routing trades cluster `/tmp` pressure for metadata load on the project filesystem — one directory created and removed per job, across as many jobs as run concurrently. On a shared parallel filesystem that is worth knowing about: if the filesystem administrators report metadata contention, `use_node_tmpdir: true` and a lower `jobs:` setting in the profile are the two levers that reduce EPICC's contribution.

### Sample registration

At startup, `epicc run`, `validate` and `output` register each sample's inputs: an SRA run is looked up at ENA (falling back to NCBI), a URL or public S3 object is asked for its size and ETag, and a local file is read once to hash its content. Nothing is downloaded. Each sample gets a short UID derived from its input data, never from its name, and the results go to `<output_dir>/.epicc/manifest.json`. An input is probed once; later runs only look at new inputs (and `stat` local files, which costs nothing, hashing one again only when its path, size or modification time changed), so a dry-run or a rerun makes no network requests for a sheet already registered. Because a local file is keyed on its content, moving or copying your FASTQs keeps the UID and everything cached for it; edited content gets a new UID. The first registration of large local files reads each once (roughly 750 MB/s per file, eight files at a time); `--no-hash-local-inputs` (`hash_local_inputs: false`) keys them on path and size instead, which gives them different UIDs.

An unreachable URL or an accession neither ENA nor NCBI knows stops the run before any job starts, with every failing input listed. Where compute nodes have no outbound network, register from a node that has it, then run without the network:

```bash
epicc register --samples your_samples.tsv
epicc run --samples your_samples.tsv --registration offline
```

`--registration off` (or `sample_registration: off` in the options file) uses no network: an SRA run or a local file gets the same UID as under `on`, but a URL or S3 object not registered yet is keyed on its string alone, so its UID differs from the one `on` gives (a later run under `on` probes it). A local input that was registered and has since been deleted keeps its registered record, so removing raw FASTQs after a run does not stop later ones.

If registration reports two samples sharing a UID, raise `uid_prefix_length` in the options file. The next run renames the existing folders in `sample_cache/`, the links into them and Snakemake's records of their jobs, so nothing is redone. It is refused while another run on the same output directory holds a lock or is still planning (from whichever directory it was started). If a rename is stopped part-way, the next run finishes it, or undoes it if the old length was set back. `epicc validate` and other dry-runs rename nothing: they say how many folders the next run will rename.

### The per-sample cache (`sample_cache/`)

ChIP-seq, CUT&RUN, CUT&Tag and ATAC samples are downloaded, trimmed and aligned under `<output_dir>/sample_cache/`, in a directory named by the sample's UID, then by digests of the settings that change each step's output:

```
sample_cache/s7k2m9qhx/                    downloads (temporary), raw-read FastQC
sample_cache/s7k2m9qhx/txpty6je0/          trimmed reads, fastp report, FastQC
sample_cache/s7k2m9qhx/txpty6je0/ColCEN/an31frd1t/   final.bam, alignment reports, logs
```

The files under `results/<env>/` with sample names (`mapped/final__…bam`, `tracks/…bw`, …) are relative links into this tree, and the reports (`reports/trim_pe__…json`, the FastQC pages, the alignment and Bismark reports) are copies of the tree's, with the sample's name where the tree's name the sample's UID or a generic file such as `trim__R1.fastq.gz`. Renaming a sample, changing its levels or regrouping samples therefore reruns nothing per-sample: the new names link to the same data, and only the report copies are made again. Changing a trimming or alignment setting gives a new digest, and only the steps it affects rerun. `epicc cache status` lists the tree: the size of each UID, the samples that use it, and the settings behind each digest.

**The tree is the data.** Deleting `sample_cache/` (or a UID in it) deletes the alignments that `results/` links to. Apart from the `keep_final_bams: false` cleanup below, nothing removes entries automatically. When copying or archiving a results directory, keep `sample_cache/` (and `.epicc/`, which holds the registration manifest) with it, or follow the links: `rsync -L` / `cp -L` / `tar -h`. Reports and logs inside the tree name a sample only by its UID (the copies in `results/` name it); the data itself carries no name. The per-sample BAMs here are what a later run reuses. With `keep_final_bams: false` (under `keep_intermediates: custom`, or `none`), the `final__` links in `results/` are removed once peaks, bigwigs and merging are done, and at the end of a successful run the BAMs behind them are deleted from `sample_cache/`; a renamed sample then realigns. A BAM is kept while any `final__` link under `results/` still points at it (another analysis in the same output directory, for example), and a BAM whose link was never made (its run failed first) is kept for the next run. A failed run deletes nothing. A BAM whose alignment is used as it is is imported into the tree too (see [BAM inputs](#bam-inputs)).

### Launching from a login node, not from inside a job

Start `epicc run` from a login or dev node rather than wrapping it in `sbatch`. When Snakemake detects it is already inside a SLURM allocation, `snakemake-executor-plugin-slurm` deletes every `SLURM_*` environment variable — `SLURM_CONF` included. On clusters where `SLURM_CONF` is the only route to `slurm.conf`, every submitted job then fails with `srun: fatal: Could not establish a configuration source`. If submitting from within a job is unavoidable, restore the path via the profile's `precommand`; see the comments in `profiles/slurm/config.yaml` and `dev/docs/upstream_blockers.md`.

The same failure has a second cause that a login-node launch does *not* avoid: `snakemake-executor-plugin-slurm-jobstep` 0.6.1 strips `SLURM_CONF` from the environment it hands the inner `srun`, so every job fails no matter where the run was started, and `precommand` cannot restore it. `config/epicc-env.txt` pins the plugin below that release. If you built your environment before this pin was added, fix an existing one with `conda install -n epicc 'snakemake-executor-plugin-slurm-jobstep<0.6.1'`.

Note that this interacts with the pre-building step above: if `conda env create` fails inside allocations on your cluster, run `epicc validate --build-envs` from the login node and then launch the run from the login node too.

## Sample file configuration

### Overview

The sample metadata file is a tab-separated file (TSV) with 10 columns. Each row defines one biological sample.

| Assay | Genome | Levels | Replicate_ID | Read_files | Read_layout | IP_target | Control | Peak_type | Comments |
|-------|--------|--------|--------------|------------|-------------|-----------|---------|-----------|----------|

Each sample's **Sample_ID** is not a column: it is derived from the row as
`{level values}_{tag}_{IP_target}_{Replicate_ID}` for the pulldown assays, the tag being `ChIP`,
`CR` (`CUT_RUN`) or `CT` (`CUT_TAG`) — control rows included (e.g. `WT_leaf_ChIP_H3K9me2_rep1`,
`WT_leaf_ChIP_Input_rep1`, `WT_leaf_CR_IgG_rep1`) — and
`{level values}_{assay}_{Replicate_ID}` otherwise, where `{assay}` is `ATAC`, `RNA`, `RAMPAGE`,
`sRNA`, `WGBS`, `WGBS_nd`, `PBAT`, `EMseq` or `dmC` (e.g. `WT_leaf_RNA_rep1`). It names the
sample's files and is what `Control` refers to; the builder shows it read-only. Two rows must
not derive the same name for the same genome: give distinct libraries different `Replicate_ID`s
(or `IP_target`s), and list several sequencing runs of one library in one row with `+`. A sheet
that still has a `Sample_ID` column is rejected: remove the column and set each `Control` to the
derived name of its control row (the builder shows them).

The four trailing columns (`IP_target`, `Control`, `Peak_type`, `Comments`) are optional and may be left blank or omitted from the right-hand end of a row — a WGBS row can stop after `Read_layout`. See the documented template at `config/example_samples.tsv`.

A line whose first non-whitespace character is `#` is skipped, so you can park samples without deleting them: prefix the row with `#`. A `#` inside a field (e.g. a URL fragment) is kept. The builder imports `#`-prefixed rows as greyed-out *commented* samples that stay editable, toggles them with **Comment Selected** (or the row menu), and writes them back with their `#`; other comment lines and blank lines are kept in place, so importing and exporting a sheet leaves it unchanged. Commented samples are left out of validation, except that an active row whose `Control` is a commented sample is an error (the pipeline would not find that control).

### Common to all types of samples

- **Sample_ID** (derived, not a column): see above. Because level values, `IP_target` and `Replicate_ID` become part of file names, they must be filesystem-safe (no whitespace, `/` or shell metacharacters) and must not contain `__` or start or end with `_`.
- **Levels**: Comma-separated `factor:level` pairs describing experimental conditions (e.g. `genotype:WT,tissue:leaf` or `genotype:Col0,treatment:control`). The combination of levels is used for comparisons. All samples must have the same number of factors with the same factor names. Factor names and levels must not contain `=`.
- **Replicate_ID**: Any value to identify replicates (e.g. `rep1`, `repA`, `1`). Replicates with the same Assay, Levels, IP_target, and Genome are merged for downstream analysis.
- **Read_files**: Path to input data. Supports:
  - SRA accession: `SRR27821931` (will be downloaded automatically)
  - Multiple SRA accessions to merge: `SRR27821931+SRR27821932` (separated by `+`)
  - Local FASTQ path: `/archive/fastq/sample_R1.fq.gz` (SE) or `/archive/fastq/sample_R1.fq.gz,/archive/fastq/sample_R2.fq.gz` (PE, comma-separated)
  - Local BAM path: a modBAM for dmC, or a BAM for any other assay, aligned or not (see [BAM inputs](#bam-inputs)): `/archive/bams/sample.bam`. SAM files are not accepted; convert them with `samtools view -b -o sample.bam sample.sam`.
  - HTTP(S) URL: `https://example.org/data/sample_R1.fq.gz`
  - Public S3 URI: `s3://bucket/key/sample.bam`. **Public (authentication-free) objects only** — there is no request signing, no credentials, and no dependency on the `aws` CLI. Requester-Pays buckets (including SRA's Original-Format buckets such as `s3://sra-pub-src-*`) therefore will not work; use the plain SRA accession instead.
- **Read_layout**: `PE` for paired-end data or `SE` for single-end data. For SRA accessions this must match the run's real layout: the download rule checks what `fasterq-dump` produced and stops with the accession name if the two disagree, rather than carrying an empty FASTQ through mapping.
- **Peak_type**: `broad` or `narrow`, for the three pulldown assays only (`ChIP`, `CUT_RUN`, `CUT_TAG`). This is an *analytical* choice — how peaks are called — kept separate from the assay, which records what was done at the bench. The same libraries can therefore be re-analyzed under the other peak type by editing one column. Leave blank for every other assay: ATAC's peak type is fixed, and the rest call no peaks. Peak type still appears in output filenames.
- **Comments**: Free text for your own notes (e.g. `resequenced 2026-03; higher duplication than rep2`). Completely inert — never read by the pipeline and never part of analysis names or output paths. Tabs and newlines are stripped on builder export so the TSV stays intact.
- **Genome**: Name of the reference genome (e.g. `ColCEN`, `Spombe`). To map one sample to several references, comma-separate them (e.g. `B73,W22`) — or tick them in the builder's Genome cell. The reads are downloaded and trimmed once, then aligned to each reference; every output from alignment onward is tagged with the genome (`final__WT_ChIP_H3K9me2_rep1__B73.bam`), so the two analyses never collide. A genome name must not contain `__`. Each genome is defined under the `genomes:` namespace in `config/epicc-options.yaml`:
```yaml
genomes:
  ColCEN:
    genus: "Arabidopsis"
    species: "thaliana"
    fasta_file: "path/to/ColCEN.fa.gz"       # local path or HTTP(S) URL; .fa/.fasta(.gz)
    gff_file: "path/to/ColCEN_genes.gff3.gz" # local path or HTTP(S) URL; .gff*(.gz)
    #gtf_file: "path/to/ColCEN.gtf"          # optional; auto-derived from GFF via gffread if omitted
    te_file: "path/to/ColCEN_TE.gff3.gz"     # optional; .bed(.gz) or .gff3(.gz)
    gaf_file: "data/ColCEN_infoGO.tab.gz"    # only required when GO: true
    gene_info_file: "data/ColCEN_genes_info.tab.gz" # only required when GO: true
    ncbi_taxid: "3702"
    #genomesize: 1.3e8        # optional; auto-computed from FASTA if omitted
    #star_index: "--genomeSAindexNbases 12"  # optional; auto-computed if omitted
    #structural_rna_fafile: "<auto>"         # optional; auto-derived via Infernal/Rfam if omitted
    #jaspar_db: "auto"                       # optional; JASPAR motif database for tomtom (see Finding motifs)
    #conversion_control_chroms: [Pt, ChrC, chrC]  # optional; unmethylated chromosomes for the mC false positive rate
```
Several fields are auto-derived at runtime and do not need to be specified in most cases: `gtf_file` (generated from GFF via gffread), `genomesize` (total non-N bases in FASTA), `star_index` parameters, `structural_rna_fafile` (fetched from Rfam via Infernal), and `ncbi_taxid` (looked up from NCBI Datasets CLI). Any value provided explicitly in the options file overrides the computed value.

All `*_file` fields accept local paths (absolute or relative to the repo root) or HTTP(S) URLs; gzipped inputs are handled transparently. The `te_file` field accepts `.bed(.gz)` (used as-is) or `.gff3(.gz)` (auto-converted to BED6 using the `ID=` attribute as the name column).

Reference genomes must be defined under the `genomes:` namespace shown above.

### ChIP-seq (Histones and Transcription Factors)

- **Assay**: `ChIP`.
- **Peak_type**: `broad` for histone marks with broad peaks (e.g. H3K9me2, H3K27me3) or `narrow` for marks with narrow peaks (e.g. H3K4me3) and transcription factors (e.g. TB1, FLC). The [ENCODE histone ChIP-seq target categorization](https://www.encodeproject.org/chip-seq/histone/) is a good starting point: broad-domain marks (H3K27me3, H3K36me3, H3K9me1/2, H3K79me2/3, H4K20me1, H3K4me1) use `broad`; punctate marks and TFs (H3K4me2/3, H3K27ac, H3K9ac, H2AFZ) use `narrow`. **Note that H3K27ac is narrow** despite being on the same residue as the broad mark H3K27me3. H3K9me3 is nominally broad but heavily enriched in repeats and benefits from a focused analysis — see ENCODE's note. Some targets profit from running both passes and comparing: RNA Pol II has sharp TSS peaks plus broader gene-body coverage, and H3K27me3 Polycomb domains can contain internal islands.
- **IP_target**: Required for all ChIP samples including controls. The name of what was pulled down — e.g. `H3K9me2` or `TB1` for IP, or `Input`/`WCE`/`IgG` for controls.
- **Control**: For IP samples, the Sample_ID of the control sample. Multiple IP samples can share the same control. A control may itself declare a `Control` — the *dual-role* case, where a sample is both another row's control and an analysis target in its own right (e.g. H3 serving as H3K9me2's control while itself being normalized against Input). Such a sample gets the full analysis treatment: peaks, fold-change tracks, and a merged analysis group. For a sample with two or more replicates, the merged peak calls and the merged fold-change track are made against the merged control (exactly the controls its replicates name: a single control replicate is used as it is, and several are pooled: `merged__ChIP__WT__Input__<genome>.bam` when they are all the replicates of one control, with the same Assay, Levels, IP_target and Genome, the peak type aside, and `merged__<sample>__controls.bam` otherwise (shared by the samples that name the same controls), e.g. when the replicates name controls of different layouts), and its pseudo-replicates against a control derived from it (see `pseudorep_control` below); each replicate's own calls use the control its row names. Chaining stops there: the control's control must not declare one. A pulldown row with no `Control` at all is not peak-callable and is dropped from peak and analysis targets.

Histone example:
```
ChIP	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12345	PE	H3K9me2	WT_leaf_ChIP_Input_rep1	broad
ChIP	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12346	PE	Input		broad
```

Transcription factor example:
```
ChIP	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12347	PE	TB1	WT_leaf_ChIP_Input_rep1	narrow
ChIP	ColCEN	genotype:WT,tissue:leaf	rep1	SRR12348	PE	Input		narrow
```

To use different controls for different marks (e.g. H3 for one mark, H4 for another), simply assign the appropriate control Sample_ID in the `Control` column.

- Option: Differential nucleosome sensitivity (DNS-seq) can be analyzed with `Assay=ChIP` and `Peak_type=broad`, using `MNase` as IP_target for the light digest and `Input` for the heavy digest.

### CUT&RUN / CUT&Tag

- **Assay**: `CUT_RUN` or `CUT_TAG`. Both route through the ChIP env.
- **Peak_type**: `broad` for diffuse marks (H3K27me3, H3K9me2, etc.); `narrow` for sharp marks and TFs (H3K4me3, CTCF, etc.).
- **IP_target**: Required for all CUT&x samples including controls. Use the antibody target (e.g. `H3K27me3`, `CTCF`) for IPs and `IgG` for controls.
- **Control**: For IP samples, the Sample_ID of the IgG control sample. Multiple IPs commonly share a single IgG (the typical CUT&RUN convention is one IgG per batch, not per replicate). Control replicates are merged by assay, Levels, IP_target and Genome, ignoring the peak type, so one IgG serves broad and narrow IPs at once; a CUT&RUN IgG and a CUT&Tag IgG are never merged together, even with the same Levels.
- **Peak callers**: defaults are peak-shape-aware — `broad` → epic2, `narrow` → SEACR. MACS2 is available as a fallback. Override via `cut_callpeaks.broad_caller` / `narrow_caller` in `config/epicc-options.yaml`. SEACR normalises the control to the target by default (`cut_callpeaks.seacr_norm: "norm"`, SEACR's recommendation unless the two are already normalised to each other, e.g. by spike-in); set `"non"` to skip it. Earlier versions defaulted to `"non"`. Each peak-calling job now takes only its own caller's settings, so this version calls every ChIP-seq, CUT&RUN and CUT&Tag peak set once more, and from then on a change to one caller's settings (`seacr_*`, `epic2_params`, a MACS2 string) reruns only that caller's peak calls.

CUT&RUN example (sharing a single IgG across reps):
```
CUT_RUN	ColCEN	genotype:WT,tissue:endosperm	rep1	SRR8310960	PE	H3K27me3	WT_endosperm_CR_IgG_rep1	broad
CUT_RUN	ColCEN	genotype:WT,tissue:endosperm	rep2	SRR8310958	PE	H3K27me3	WT_endosperm_CR_IgG_rep1	broad
CUT_RUN	ColCEN	genotype:WT,tissue:endosperm	rep1	SRR8310961	PE	IgG		broad
```

CUT&Tag for a TF (single-end, defaulting to SEACR for narrow peak calling):
```
CUT_TAG	hg38	genotype:WT,tissue:leaf	rep1	SRR12345	SE	CTCF	WT_leaf_CT_IgG_rep1	narrow
CUT_TAG	hg38	genotype:WT,tissue:leaf	rep1	SRR12346	SE	IgG		narrow
```

### RNA-seq

- **Assay**: `RNAseq`
- **IP_target**: Leave blank.
- **Control**: Leave blank.

### RAMPAGE

- **Assay**: `RAMPAGE`
- **IP_target**: Leave blank.
- **Control**: Sample_ID of the corresponding RNAseq sample (used for normalization).

### small RNA-seq

- **Assay**: `sRNA`
- **IP_target**: Leave blank.
- **Control**: Leave blank.

### Whole Genome Bisulfite Sequencing

- **Assay**: `WGBS`, `WGBS_nd`, `PBAT`, or `EMseq`. These labels identify the conversion chemistry and inform Bismark alignment parameters:
  - `WGBS` — standard directional WGBS (e.g. TruSeq, Swift HTP)
  - `WGBS_nd` — non-directional WGBS (e.g. Zymo Pico Methyl-Seq, Swift Accel-NGS)
  - `PBAT` — post-bisulfite adapter tagging
  - `EMseq` — enzymatic methyl-seq (NEB EM-seq kit)
- **IP_target**: Leave blank.
- **Control**: Leave blank.
- **Conversion control**: the `False_positive_rate` column of each sample's mapping stats (`mC/reports/summary_mC_{PE,SE}_mapping_stats_<sample>.txt`) is the percentage of methylated calls on the genome's conversion-control chromosomes, whose cytosines are unmethylated: the chloroplast of a plant, or a lambda or pUC19 spike-in added to the library. Name them per genome as they are in the FASTA, `genomes.<GENOME>.conversion_control_chroms: [ChrC, Lambda]`; without the key, `Pt`, `ChrC` and `chrC` are used, and `[]` means none. Names are matched exactly, and may not hold a quote. The next column, `False_positive_source`, says how the rate was measured and from which chromosomes: `bisulfite non-conversion rate from ChrC` (`enzymatic non-conversion rate` for EM-seq). When none of the chromosomes has a call, the rate is `NA` and the source `not applicable`. If chromosomes were listed (none of them in the reference, or none covered), the stats job's log, `mC/logs/mapping_stats_{PE,SE}__<sample>.log`, also warns that no conversion control was found. That includes the default names on a genome without a plastid: set `conversion_control_chroms: []` for a genome with no control, and the rate is `NA` without a warning. Both columns are also in the run's combined mC table, `combined/reports/summary_mapping_stats_<analysis>_mC.txt`. For a spike-in, add its sequence to the reference FASTA. The key is read only for genomes with mC samples, and a change of it reruns only the stats jobs.

### Direct Methylation (Long-Read Sequencing)

- **Assay**: `dmC`. For samples with native base modifications (Oxford Nanopore, PacBio) that have not undergone bisulfite conversion.
- **Read_files**: Path to input file or directory. Supports:
  - **modBAM**: BAM files with MM/ML methylation tags from basecalling (e.g., Dorado, Guppy)
  - **bedMethyl**: Pre-computed methylation calls in bedMethyl format (e.g., from modkit pileup)
- **Read_layout**: Only `SE` is currently supported (long-read sequencing).
- **IP_target**: Leave blank.
- **Control**: Leave blank.
- Note: The pipeline automatically detects modBAM vs bedMethyl format. modBAM files are aligned and processed through modkit pileup. Both formats are converted to Bismark-compatible CX_report format for downstream analysis.
- The mapping stats' `False_positive_rate` (see Whole Genome Bisulfite Sequencing) is computed for dmC only when the genome sets `conversion_control_chroms`: the methylated calls on those unmethylated chromosomes, with `False_positive_source` `estimated from ChrC`. Without the key it is `NA` (`not applicable`), without a warning; with the key set but no call on those chromosomes, `mC/logs/mapping_stats_dmC__<sample>.log` warns.

## Configuration Options

More details can be found in the `config/epicc-options.yaml` file (all options are commented inline) or via the local HTML builder at `tools/epicc-builder.html`.

### Main output options
- `full_analysis`: When `false`, only the mapping and the bigwigs will occur. When `true` (default), will also be performed: single-data analyses (e.g. peak calling for ChIP, differential expression for RNAseq, DMRs for mC) and combined analyses (e.g. Upset plots for ChIP, heatmaps and metaplots on all genes).
- `te_analysis`: When `true`, generates additional combined-analysis heatmaps and metaplots over the configured `te_file` annotation in addition to the standard gene-centered plots. Requires `te_file` to be set under the corresponding genome block in the options file (BED6 or GFF3, gzipped or not — see Sample file configuration). The name of each feature (4th column of the BED, or the `ID=` attribute for GFF3) must be unique. Default is `false`.
- `plot_heatmaps` / `plot_profiles`: Which heatmaps and metaplots a full run draws, by matrix kind: `regions` (scaled gene/TE bodies), `tss`, `tes`. Default all three; `[]` turns a family off. They are drawn on all genes, and on TEs with `te_analysis`, each with every data type of the genome in one figure (`--env all`: `Heatmap__<kind>__all__…`, `Profile__<kind>__all__…`, `Profile_pergroup__…` and `Profile_permark__…`); plots of one data type, or of all but mC (`--env most`), come from `epicc output`. On large genomes the matrices behind them (deeptools `computeMatrix`) are the slow part, and they are only computed for what is drawn. Any single heatmap or metaplot can still be made later with `epicc output`. On the command line: `--heatmaps` / `--profiles` with `all`, `none` or a comma list (`--heatmaps none --profiles tss`).
- `diffpeaks_params`: MAnorm options for the pairwise differential-peak comparisons (ChIP pairs with the same IP target and peak type; every ATAC pair). A pair where both samples are paired-end always runs with `--pe` (fragment centres), and a paired-end/single-end pair is compared as single-end reads (first mates of the PE sample). Each data type gets a summary, `results/{ChIP,ATAC}/reports/summary_diffpeaks__<analysis_name>__<ref_genome>.txt`, with the peaks higher in each sample and unbiased for every pair, counted from MAnorm's `output_filters` (so at its own `-m`/`-p` cutoffs); a pair MAnorm skipped is listed with the reason.
- `deg_options`: How edgeR calls differentially expressed genes between every pair of sample groups. `test` is `qlf` (default: quasi-likelihood F-test, `glmQLFit` + `glmQLFTest`, then the fold-change cutoff), `treat` (`glmTreat`, which tests against the fold-change cutoff itself, so the FDR accounts for it) or `exact` (`exactTest`, the method EPICC used before). A gene is called when its FDR is at most `fdr` (default 0.05) and its |log2 fold change| at least `min_log2fc` (default 1, i.e. 2-fold). Each comparison also gets a volcano plot (`results/RNA/plots/Volcano__…pdf`) whose x axis is the log2 fold change shrunk with `prior_count` (default 2); the tables keep the tested log2 fold change. Every test needs replicates (at least one sample with two libraries): edgeR estimates its dispersions from them. The MDS plot of the samples is one PDF per genome (`results/combined/plots/MDS_RNAseq_<analysis>_<genome>.pdf`, and `MDS_sRNA_…__on_<target>.pdf` for sRNA clusters) with four pages: dimensions 1 and 2 with points, then with replicate labels, then dimensions 2 and 3 the same two ways (only the first two pages with three libraries; with two, one page saying an MDS plot needs at least three). `srna_deg_options` takes the same keys for differential sRNA clusters, and any key it leaves out follows `deg_options`. On the command line (`epicc run`, `validate` and `output`): `--deg-test`, `--deg-fdr`, `--deg-min-log2fc`, and `--srna-deg-test`, `--srna-deg-fdr`, `--srna-deg-min-log2fc` for sRNA clusters.
- Gene expression levels: every RNA-seq run also writes `results/RNA/DEG/genes_rpkm__<analysis>__<genome>.txt` (columns `GID`, `Sample`, `RPKM`), one row per gene and sample. Each library's count is divided by the gene's length in kb, as featureCounts reports it (its exons, overlaps counted once), and by the library's size in millions, the reads (fragments for paired-end) assigned to a gene; `RPKM` is the mean over the sample's libraries. The counts are the ones the DEGs use (`rna_deduplicate` applies). No TMM normalisation: for counts per million normalised between samples, use the expression plots (`epicc output --plot-type rnaseq-histogram`). The `FC_*` tables list every tested gene (the `DEG_*` tables the genes called up or down), both with the chromosome, start (0-based), end and strand of the gene's exons as featureCounts counted them.
- FastQC: every sample's raw and trimmed reads (and, for sRNA, the deduplicated and structural-RNA-depleted reads) get a FastQC report in `results/<env>/reports/`. There is no option to turn it off: the reads are temporary, so a report asked for after the run would remake them and rerun the alignment.

### Intermediate input formats
- `trimmed_fastqs`: When `false` (default), the analysis runs from raw, untrimmed fastq files and performs adapter trimming. If you already have trimmed fastqs, you can switch this config entry to `true` and no additional trimming will be performed (still compatible with nextflex_v3 deduplication and structural RNAs filtering for small RNAs).
- Note: `trimmed_fastqs` applies to *all* samples in the analysis. If you have some samples to analyze from scratch and others already trimmed:
	- 1) run the pipeline once with the samples to run from scratch - potentially switching `full_analysis` to `false` for less output.
	- 2) add the samples you already have intermediate files for in the samplefile and change the corresponding parameters in the options file.
	- 3) run the pipeline normally again.
	BAM files need no such steps: a sheet mixes them freely with FASTQs and SRA runs (see [BAM inputs](#bam-inputs)).

### BAM inputs
Read_files may give a BAM (a local path, an HTTP(S) URL or a public `s3://` URI) for any assay, in any row: ChIP, CUT&RUN, CUT&Tag, ATAC, RNA-seq, RAMPAGE, sRNA and bisulfite mC (WGBS, WGBS_nd, PBAT, EMseq). A sheet may mix BAMs with FASTQs and SRA runs. dmC is apart: its BAM is a modBAM, which keeps its own route. SAM files are refused (convert them with `samtools view -b`), as are a `+`-merge of BAMs and two BAMs in one row. `Read_layout` must say whether the BAM holds pairs.

What happens to a BAM sample is decided once, the first time it runs in an output directory:
- **An aligned BAM is used as it is** (the default). Its alignment is imported into the sample cache and every step after alignment reads it: tracks, peaks, gene counts, sRNA clusters, methylation calls. Nothing is trimmed, filtered by MAPQ, deduplicated or depleted of structural RNAs: filter it first if you need any of these. At startup EPICC lists these samples in a warning.
- **`--force-bam-realign`** (`epicc run`, `validate` and `output`; options key `force_bam_realign: true`; the builder's "Re-align BAM inputs from scratch?") starts every new BAM sample from its reads instead. They are taken out of the BAM (its primary records, unmapped reads included; pairs collated; a ShortStack-condensed BAM expanded by its read counts) and go through every step as FASTQs would: trimming, NEXTflex deduplication and structural-RNA depletion for sRNA, alignment, FastQC and mapping stats. The extracted reads go through the steps that are on for the run, as any reads do: fastp trimming (unless `trimmed_fastqs` is on) and, for sRNA, NEXTflex deduplication when `nextflex_v3_deduplication` is on, which removes duplicate sequences and cuts 4 nt off each end. If a BAM's reads already went through one of these steps (trimmed, or NEXTflex reads already deduplicated and stripped of their random ends), turn that step off for the run; otherwise it runs on them again. The re-alignment can also only use the reads the BAM kept: unmapped reads are missing if the aligner dropped them (STAR's default), duplicates if the BAM was deduplicated, reads of a pair whose mate is missing are dropped (the fetch log counts them), and hard-clipped bases are gone.
- **An unaligned BAM** (no `@SQ` header line) always starts from its reads, flag or not. EPICC reads the header at startup: a local file directly, a remote one from the start of its download (with `sample_registration: on`; without the network a remote BAM is taken as aligned, and its import stops if it is not).
- **A sample already run keeps how it was run**, whatever the flag says now: its alignment stays in use if it was imported, its own alignment if it started from its reads. To change it, delete its folder under `sample_cache/` (`epicc cache status` names the folder of each sample); the next run decides its route again as for a new sample. Rerunning with `--forceall` keeps the route: the cache's own files still show it.

An aligned BAM used as it is:
- must be aligned to the row's one `Genome`, exactly: its `@SQ` lines must name the reference's sequences with their lengths, no more and no fewer. The sample cache checks this when it imports the BAM, after the genome is prepared (so a changed `fasta_file` is prepared again first) and before any step reads it. A row naming several genomes stops the run at startup; with `--force-bam-realign` its reads are aligned to each.
- gets a row in the mapping-stats table and plot like any sample, marked "pre-aligned BAM" in the table's `Input` column and with a `*` on the plot. Every read it holds counts as passing filtering; reads are multi-mapped when they have a secondary alignment or an `NH` tag above 1. Its `samtools flagstat` is in `results/<env>/reports/flagstat_<pe|se>__<sample>__<genome>.txt` (ChIP, ATAC, RNA, mC). Reads the BAM holds unmapped count as unmapped. An mC sample's row also has its coverage and `False_positive_rate`, from its methylation calls. In the sRNA size plot, its reads are split by size into mapped and unmapped (it had no trimming, deduplication or depletion step to show).
- per data type:
  - ChIP and ATAC: tracks, peaks and the rest as aligned reads give them, without the MAPQ filter and duplicate removal EPICC applies to its own alignments.
  - RNA-seq and RAMPAGE: gene counts from featureCounts on the BAM and tracks from STAR, which counts an alignment without an `NH` tag as unique, so give BAMs that carry `NH` (STAR, HISAT2 and most RNA aligners write it). A paired-end RAMPAGE BAM must have its mates in the order EPICC aligns them: EPICC gives STAR read 2 first (`rna_tracks: RAMPAGE: file_order: rampage`), so that mate 1 is the read whose 5' end marks the TSS, which the TSS tracks (`read1_5p`) and `strandedness: forward` assume. Align it the same way (read 2 file first); a BAM aligned in file order puts the TSS on the wrong read and flips its strands, and nothing in the BAM tells the two apart.
  - sRNA: clusters from ShortStack on the BAM (`--bamfile`), which places multi-mapped reads as your aligner did; EPICC tags each alignment as one read so that ShortStack's joint run can merge these BAMs. Give one primary alignment per read: extra alignments flagged secondary (0x100, as STAR and bowtie2 write them) are ignored by ShortStack and the tracks, but an aligner that writes them as further primary records (bowtie 1 with `-k` or `-a`) has each one counted as a read, which inflates the counts and the tracks without any error.
  - Bisulfite mC: the BAM must come from Bismark (the methylation extractor reads its `XM`/`XR`/`XG` tags; a BAM without them stops at the import). A paired-end Bismark BAM that is coordinate-sorted is sorted by read name in the cache, as the extractor requires; deduplicate it first (`deduplicate_bismark`) if it should be.
- is imported per genome under `sample_cache/<uid>/<genome>/g…/` (mC: `e…/`). A coordinate-sorted local BAM is linked there rather than copied (a downloaded one is kept in the cache), so keep it where it is: a later step that reads it, after a new analysis or once `keep_final_bams: false` released it, needs the file at its path again. If you move it, give the new path in the sample sheet: its content keeps its UID, and the next run points the link at the new place, so nothing is imported again. With `keep_final_bams: false`, only that link or copy is removed at the end of a run, never your file.

### Trimming parameters
- `quality_threshold`, `min_read_length`, `trim_front`, `adapter1` and `adapter2` set fastp's trimming for each data type: `ChIP` (which also covers CUT&RUN and CUT&Tag), `RNA`, `mC`, `sRNA` and `ATAC`. An adapter set to `"auto"` is detected by fastp. Each of these blocks can also name an Assay (`CUT_RUN`, `CUT_TAG`, `PBAT`, `RAMPAGE`, ...), and that entry then applies to that assay's samples while the others keep their data type's value. CUT&Tag libraries, for example, are Tn5-tagmented, so their adapters can differ from ChIP-seq's: `adapter1: {ChIP: "auto", CUT_TAG: "CTGTCTCTTATACACATCT"}`.

###  Intermediate Target Rules
- `map_only`: Only performs the alignement of all samples. It returns bam files, QC files and mapping metrics.
- `coverage_chip`: Creates bigwig files of coverage for all ChIP samples. The binsize is by default 1bp (can be updated in the options file `chip_tracks: binsize: 1`).

###  Plotting parameters
- `plot_allreps`: When `true`, all individual replicates are shown on heatmaps, metaplots and browsers (can be heavy). When `false` (default), one sample with all merged replicates is used for each sample.
- `upset_allreps`: When `true`, each replicate is its own set in the peak and TSS UpSet plots. When `false` (default), they use the merged-replicate peaks.
- `srna_upset_allreps`: When `true` (default), each library is its own set in the sRNA cluster UpSet plot. When `false`, each sample's replicates are pooled into one set.
- `srna_upset_require_all_reps`: with `srna_upset_allreps: false`. When `true`, a sample has a cluster as a size class only if every replicate has it as that class; a cluster found in some replicates only drops out of that sample's sets; on the mixed-size page (clusters found as several size classes) such a sample is drawn as its `Not consistent` set. Default `false` (one replicate is enough).
- PCA plots (`combined/plots/PCA__{ChIP,ATAC,all_chip,mCG,…}__…pdf`, with 3 replicates or more) place every replicate, controls included. ChIP and ATAC use the replicate coverage tracks (CPM by default, `chip_tracks` / `atac_tracks`), averaged over `pca_bs`-bp bins every `pca_step` bp and log2-transformed, so a deep library (often a WCE or Input) doesn't stand apart for its depth alone; mC uses the methylation level of each context as it is. `PCA__all_chip__` (ChIP and ATAC together) is drawn only when the genome has both.
- The "Distance to closest gene" violins of the UpSet plots are on a log scale that starts at 1 bp (a region overlapping a gene). ShortStack 4.1.2 rounds its cluster cutoff (`--mincov` reads per million) to 0 reads for a library under 500,000 reads, which makes every chromosome one cluster ([ShortStack#179](https://github.com/MikeAxtell/ShortStack/issues/179)). EPICC aligns each library first, counts its reads as ShortStack does, and clusters it with the `--mincov` of `shortstack_params`, or with the lowest one that makes the cutoff 1 read when that one would give 0. The joint run over all libraries does the same.
- `upset_n_intersections`: the number of intersections drawn on each UpSet page (default 30, at most 500), for peaks, TSS and sRNA clusters.
- The sRNA cluster UpSet plot (`combined/plots/Upset_combined_clusters__sRNA__…pdf`) has several pages: all size classes together; one page per size class, with the clusters found only as that class; and one with the clusters found as several size classes, dots coloured by class. A cluster's size class always comes from every library, whatever the sets.
- The peak and TSS UpSet plots (`Upset_combined_peaks__…`, `Upset_combined_TSS__…`) share the sRNA layout: a title with the number of regions and of intersections shown, sets grouped by mark then in natural label order, one grey or white band per sample (its replicates together), dotted guides on every other intersection column, and a page sized to the rows drawn.
- Sample labels on the combined plots (heatmaps, metaplots, browsers, PCA and UpSet) show only what tells the samples in that plot apart. A label is built from each `Levels` value, the mark (IP_target, methylation context or RNA type), the assay (with its peak type only when that is what differs) and, when replicates are plotted individually, the replicate. A part that differs between any of the plotted samples appears on every label; a part that is the same for all of them is left off. So with `genotype:Col0,tissue:seedling` and `genotype:Col0,tissue:flower` methylomes from EMseq and WGBS, the labels read `seedling_mCG_WGBS`, `flower_mCG_EMseq` and so on: the genotype is dropped, the assay is shown on every label. The assay is never repeated when the mark already names it (`ATAC`, `RNAseq`, `sRNA_24nt`), a plot of one sample is labelled by its full `Levels`, and two samples that still match get their Sample_ID appended. Colours follow the full `Levels`, so a genotype keeps its colour whatever its label shows. Labels are cosmetic: changing how samples are labelled reruns only the plots, never the matrices or summaries behind them.

### ChIP Mapping Parameters
- `default`: Standard mapping parameters
- `repeat`: Centromere-specific mapping (more sensitive)
- `repeatall`: Centromere mapping with relaxed MAPQ
- `all`: Relaxed mapping parameters

### Pseudo-replicate peak calls (ChIP-seq, CUT&RUN, CUT&Tag)
Selected peaks are the peaks of the sample (merged replicates, or its one replicate) that its two pseudo-replicates, random halves of its reads, also find. `pseudorep_control` in `config/epicc-options.yaml` (or `epicc run --pseudorep-control`) sets the control each half is called against. The starting point is the control of the sample's own call: for a sample with replicates, the merged control of its replicates' controls (`merged__ChIP__WT__Input__<genome>.bam`); for a single replicate, the control its row names.
- `matched` (default): a random sample of that control with as many reads as the IP half (counted per fragment, as MACS2 counts them: a read pair counts once), or all of it when it has fewer reads (`matchedctrl_pseudo1__<sample>.bam`), so each half meets a control of its own depth.
- `halves`: the control split in two as the sample is (`pseudo1__<control>.bam`).
- `full`: the whole control, as the ENCODE pipeline does.

### DMRs parameters
- By default, DNA methylation data is analyzed in all three sequence contexts (CG, CHG, and CHH, where H = A, T, or C). This is controlled by the `methylation_contexts` list in `config/epicc-options.yaml` (default: `["CG", "CHG", "CHH"]`). For animal genomes where non-CpG methylation is negligible, set `methylation_contexts: ["CG"]` to skip the empty CHG/CHH bigwigs, DMR calls, and PCA plots. Subcontexts (CAG, CAA, etc.) are not currently supported.
- DMR calling thresholds are configured via the `dmr_thresholds:` block in `config/epicc-options.yaml`. Defaults are tuned for Arabidopsis leaves ([Catoni et al. 2018](https://academic.oup.com/nar/article/46/19/e114/5050634)); cross-species and cross-tissue methylation varies widely (e.g. maize CHH is very low; pollen differs from leaf), so adjust as needed:
  ```yaml
  dmr_thresholds:
    min_diff:       {CG: 0.3, CHG: 0.2, CHH: 0.1}  # min mean methylation difference
    min_cytosines:  5      # min CpG/cytosine count per DMR window (both callers)
    q_value:        0.01   # FDR q-value significance cutoff (both callers)
    min_size:       50     # min DMR length in bp (both callers)
    bin_size:       200    # DMRcaller: window size (bp)
    min_gap:        200    # DMRcaller: min gap between DMRs (bp)
    min_reads:      3      # DMRcaller: min reads per cytosine
    maxdist:        300    # metilene: max distance between CpGs in a segment, nt (-M)
    valley:         {CG: 0.7, CHG: 0.7, CHH: 0.3}  # metilene: valley filter (-v)
    maxseg:         {CG: -1, CHG: -1, CHH: 10000}   # metilene: max segment cap (-G)
  ```
  `min_diff` and `min_cytosines` apply to both callers; the remaining keys are caller-specific and ignored by the other.
- To let the pipeline estimate `min_diff` automatically from the data, set `min_diff: "auto"` (string). For each comparison pair and context a short calibration step runs first and computes `sigma_n × σ`, where σ is the SD of per-position between-group methylation differences (noise-floor dominated at most genome positions). This scales naturally with baseline methylation: CG positions are typically highly methylated (high σ → higher threshold) while CHH positions are near zero (low σ → lower threshold), so per-context differentiation emerges without hard-coded values. A floor of 0.05 prevents pathological values at extreme coverage. Tune `sigma_n` (default 3.0) to tighten or relax sensitivity. `auto` is recommended when working outside Arabidopsis leaf tissue — maize or duckweed somatic CHH methylation is far lower than Arabidopsis, and pollen/endosperm methylation landscapes differ substantially from leaf.
- A deeper analysis is available to try different parameters and methods to call the DMRs. Toggle the `use custom_script_dmrs` on the options file to use it. Feel free to edit it as well for different parameters.

##  Additional output options
Below is a list of *cool* outputs that can be generated once the whole pipeline has run at least once. Use `epicc output --plot-type TYPE --input-file PATH [options]` to generate them, or pass the raw Snakemake target file directly via `snakemake --cores 1 <target>` for advanced use.

### **1. Plotting RNAseq expression levels on target genes**
Given a list of genes (and optional labels), it will plot the expression levels in all the different samples in the samplefile and analysis name defined. Genes uniquely differentially regulated in one sample versus one or more samples are color coded. It is based on a Rdata file created during the Differential Expression analysis.\
To run it, provide the target gene list file (one column of gene IDs matching the GTF of the reference genome used; an optional second column provides gene labels) and run:
```bash
epicc output --plot-type rnaseq-histogram \
  --input-file data/target_genes.txt \
  --plot-label my_genes_of_interest \
  --ref-genome TAIR10
```
Output is a single pdf file named `results/RNA/plots/plot_expression__<analysis_name>__<ref_genome>__<label>.pdf` where each gene of the list is on an individual page. The separator between variables is two underscores `__`.

### **2. Performing GO analysis on target genes**
Given a file containing a list of genes to do GO analysis on, and optionally a background file (default to all genes in the reference genome), it will perform Gene Ontology analysis.\
By default, GO is not performed since it requires manual input to build a database. To activate it, `GO` needs to be switched to `true` in the options file, and `gaf_file` and `gene_info_file` must be defined under the corresponding genome block in the options file. See [Gene_Ontology.md](Help/Gene_Ontology.md) for more details on how to create the GO database.\
To run it, provide the gene list file and run:
```bash
epicc output --plot-type go \
  --input-file data/target_genes.txt \
  --plot-label my_genes_of_interest \
  --ref-genome ColCEN
```
By default the enrichment background (the reference gene set tested against) is
all genes in the genome. To restrict it — e.g. to only the genes expressed in
your experiment — pass a gene-ID file with `--background`:
```bash
epicc output --plot-type go \
  --input-file data/target_genes.txt \
  --plot-label my_genes_of_interest \
  --ref-genome ColCEN \
  --background data/expressed_genes.txt
```
(`--background` sets `rnaseq_background_file` for this run; it is a tab-delimited
file whose first column is gene IDs matching the reference GFF.)
Output includes two pdf treemaps under `results/RNA/plots/` (`topGO__<analysis_name>__<genome>__<label>__BP_treemap.pdf` for biological process and `topGO__<analysis_name>__<genome>__<label>__MF_treemap.pdf` for molecular function) and the corresponding enrichment tables (`topGO__<analysis_name>__<genome>__<label>__{BP,MF}_{GOs,GIDs}.txt`) under `results/RNA/GO/`.

### **3. Finding motifs on target regions**
Given a bed file containing different regions, it will perform a motifs analysis with meme.\
With `motifs: true` in the options file, motifs analysis is performed on the final selected peaks of every sample with narrow peaks (TFs, ATAC called narrow), and on its IDR peaks when it has two replicates or more. With motifs on, `motifs_allreps: true` adds motifs analysis on the peaks of each replicate (`peaks_{pe,se,atac}__final__<Sample_ID>__<GENOME>_peaks`); with motifs off it is ignored, with a warning. Change `motif_ref_genome` to match the samples.\
The motifs found are compared with JASPAR's CORE non-redundant collection by tomtom. Each genome takes its own database, `genomes.<GENOME>.jaspar_db`:
- `auto` (the default, also when blank or absent): the JASPAR group of the genome's taxonomy. EPICC reads the lineage of the NCBI TaxId it already looks up for GO (from `genus` and `species`, or `ncbi_taxid` when set) and picks `plants` (Viridiplantae), `fungi`, `insects`, `nematodes`, `urochordates` (Tunicata) or `vertebrates`; a genome in none of them gets the all-taxa collection, with a warning in `results/logs/jaspar_group__<GENOME>.log`.
- a group (`plants`, `fungi`, `insects`, `nematodes`, `urochordates`, `vertebrates`), or `all` for the all-taxa collection;
- a URL or a local MEME motif file, used as given.

Group files are downloaded once into `genomes/JASPAR/` under JASPAR's own names (`JASPAR2026_CORE_plants_non-redundant_pfms_meme.txt`) and shared by every genome of the group; a URL is downloaded there too. A run over several taxa needs nothing more: each motif analysis takes the database of its own genome. `epicc run/validate/output --jaspar-db` sets the database for one run, for every genome or genome by genome.\
If the taxonomy lookup itself fails (NCBI unreachable), that job fails and the next run retries; a genome with no TaxId on record is looked up again by genus and species. A TaxId NCBI doesn't recognise stops the run and names `ncbi_taxid`.\
The release is pinned to JASPAR 2026 (`jaspar_pin_release: true`). Set it to `false` (or pass `--no-jaspar-pin-release`) for the latest release whose files are all on JASPAR's site, read at each start and recorded in `results/.epicc/jaspar_release.json`; while another run is going in the same EPICC folder, the recorded release (or 2026) is used and nothing is queried. A new release changes the database file, so the comparison step (tomtom, not meme-chip) of every motif analysis on a downloaded database reruns. EPICC no longer ships a JASPAR file; a top-level `jaspar_db` left in an older options file stops the run, with a message giving the line to write under each genome entry instead (the builder names it when it imports the file, and leaves it out).\
To run the analysis:
```bash
epicc output --plot-type motifs \
  --input-file data/target_peaks.bed \
  --plot-label my_regions_of_interest \
  --ref-genome ColCEN
```
Output is the folder `results/ChIP/<label>` containing a subdirectory called `meme` and potentially one called `tomtom` with all the results, as described in https://meme-suite.org/meme/index.html.\
Use a reference genome that has already been used in a prior run for the motif analysis. For the target file, if the regions are over 500bp, only the middle 400bp will be used.

### **4. Performing sRNA differential analysis on regions**
Given a bed or gff file, it will perform the small RNA analysis with shortstack followed by differential analysis with edgeR, using all the samples from the sample file but limiting the mapping and counts to the loci in the target file. To run the analysis:
```bash
epicc output --plot-type srna-clusters \
  --input-file data/miRNA.gff \
  --plot-label miRNAs \
  --ref-genome ColCEN
```
ShortStack runs once over all the sRNA libraries of the genome, limited to these loci, in `results/sRNA/shortstack/<ref_genome>__on_<label>__<key>/`. The key is a short digest of the set of libraries, so a run under another `--analysis-name` over the same samples reuses it, and ShortStack reruns only when the libraries, the loci file or the Dicer range (`--dicermin`/`--dicermax` in `shortstack_params`) change. Its `Counts.txt` and `Results.txt` are copied to `results/sRNA/clusters/<analysis_name>__<ref_genome>__on_<label>/`, followed by the differential cluster analysis with edgeR: `FC_*` and `DEG_*` tables for every pair of samples in the same folder, a summary in `results/sRNA/reports/`, and volcano plots in `results/sRNA/plots/`. The test and cutoffs come from `srna_deg_options` (see `deg_options`), or from `--srna-deg-test`, `--srna-deg-fdr` and `--srna-deg-min-log2fc` on the command line. Every test needs replicates (at least one sample with two libraries).

The bed or gff file of regions **MUST HAVE** a header with a column called "Name" (the 4th column of a bed file or the 9th column of a gff3).

### **5. Plotting heatmap on regions**
Given a bed file, it will plot a heatmap (drawn in R with ComplexHeatmap from the deeptools `computeMatrix` matrix).
Edit `heatmap_target_file` and `heatmap_target_file_label` in the options file, or pass them on the command line. To run the analysis:
```bash
epicc output --plot-type heatmap \
  --input-file data/target_genes.bed \
  --plot-label interesting_genes \
  --ref-genome ColCEN \
  --matrix regions \
  --env all
```
- `--matrix` can be `regions` (scaled features), `tss` (reference point on TSS), or `tes` (reference point on TES).
- `--env` selects the data types to include: `all` includes every data type in one figure (the default heatmap of a full analysis); `most` includes all data types except mC; use `mC`, `mCG`, `mCHG`, or `mCHH` for methylation-only heatmaps; other choices are `ChIP`, `ATAC`, `RNA`, `sRNA`.
- Several BED files joined by commas (`--input-file genes_up.bed,genes_down.bed`) are drawn as region groups of one heatmap, in the order given (the first on top), each group sorted on its own as `heatmaps_sort_options` says. Each group is named after its file, without its BED extensions (in a stranded heatmap, a file's regions with no strand form a `<name>_nostrand` group of their own, unless the file has no stranded region at all), and the plot label defaults to the names joined by `_`. `--region-labels "Up genes,Down genes"` names the groups instead, one per file in the same order; two groups of one name, and a name with a comma, are refused. In the options file, `heatmap_target_file` takes the same list and `heatmap_target_labels` the names. A new name redraws the plots without recomputing the matrices. Comment lines are skipped only in heatmap and metaplot inputs: a browser regions file must not hold `track` or `browser` lines.
- Comment lines in a target BED (`#…`, and UCSC `track` / `browser` lines) are skipped wherever they are, and a first line that isn't a BED row is read as a header. deeptools 3 read a `#` line as the end of a region group; deeptools 4 refuses such lines, so EPICC makes groups from separate files instead. A file whose every region has 12 columns (BED12) keeps them, so `--metagene` in `heatmaps.<kind>.base` scales over the exons; any other file is read as BED6.
- `--heatmap-plot-range KEY=MIN:MAX,…` fixes the colour scale of the columns of a data type (`ChIP`, `ATAC`, `RNAseq`, `RAMPAGE`, `sRNA`, `mCG`, …) or of one mark (an IP_target, `RAMPAGE`, `sRNA_24nt`, which wins over its type), e.g. `--heatmap-plot-range ATAC=0:1,RNA=-5:50`; the flag can be given several times, a key only once. A key that names no data type or mark of the run is reported with a warning (keys are case-sensitive). `--profile-plot-range` fixes the y axis of the profiles above those columns, in the same form; the two are separate since a colour scale and an average profile rarely share a range. Both are set for one `epicc output` plot at a time: an options file that sets `plot_ranges` is refused, since one range per type rarely fits genes, TEs and peaks alike.
- `--no-heatmap-profile` (also on `epicc run`/`validate`; `plot_theme_overrides: {heatmap_profile: false}`) leaves out the average profile above each column.

With `--env all`, every sample column sits in one figure, in one row order: ChIP, ATAC, RNA and sRNA columns smoothed in their colour ramp next to mC columns drawn as blocks, with uncovered cytosines in grey. The rows are sorted on the non-mC columns, so methylation is read against the other marks; to sort on methylation itself, make the mC-only heatmap with `--env mC`. A full analysis makes `Heatmap__{regions,tss,tes}__all__…` on all genes (and on TEs with `te_analysis`). The `heatmap_sort_mc_after_others` option and the `Heatmap_sorted__` plots are gone; an options file that still sets the option stops the run.

Output is a pdf file, plus the regions in the order drawn (`combined/matrix/Heatmap__…_sorted_regions.bed`).\
By default, heatmaps are scaled by data type (`heatmaps_scales: "type"` in the options file; each ChIP mark (histone or TF), ATAC, RNA-seq, RAMPAGE, sRNA size, and mC context on its own scale). Change to `"default"` for automatic limits per data type (all ChIP marks on one range), `"shared"` for one range over every column (deeptools' look), or `"sample"` for per-sample scaling; `--heatmaps-scales` sets it for one run.\
By default, regions are sorted by mean signal (`heatmaps_sort_options: "mean"`). Change to `"median"` or `"no"` to preserve the bedfile order.\
If the bedfile is stranded, heatmaps use the sense-strand track for properly stranded data types (RNAseq, sRNA), so each region contributes one column per sample rather than separate plus and minus columns. Regions whose strand column is neither `+` nor `-` (GFF3 `?`, or `.`) have no sense strand and are plotted as their own region group — a TE annotation with a handful of these is still treated as stranded. Disable with `stranded_heatmaps: false` in the options file.\
Color scheme defaults: `seismic` for the non-mC samples (RAMPAGE included), `Oranges` for mC, smoothed (`bilinear`) for continuous tracks and drawn as blocks (`nearest`) for mC. Change them per data type, or per mark, with `plot_theme_overrides` (`heatmap_colors`, `heatmap_interpolation`, `heatmap_missing_color`; see the options file). A mark's entry (an IP_target such as `H3K9me2`, `RAMPAGE`, `sRNA_24nt`) wins over its data type's, and a mark with none takes its data type's. RNA-seq and RAMPAGE are data types of their own (`RNAseq`, `RAMPAGE`, named as their marks, like `ATAC`), so changing one leaves the other as it is. The builder's Plotting Options list a colour row for each data type and each mark (IP proteins, mC contexts and small RNA sizes) of the sample sheet, and take any other mark typed under "Add a mark". For one run, `--heatmap-colors H3K9me2=Reds,H3K27me3=Blues,RNAseq=white:darkgreen` sets the same entries (a colour-map name, or colours joined by `:`). An entry naming no data type or mark of the run gets a warning at startup. The old `heatmaps_plot_params` option is gone; an options file that still sets it stops the run.
Window sizes (`before`, `after`, scaled-region `middle`) and bin size (`binsize`) are configurable in `heatmaps` per matrix type in the options file.

Column order: heatmap and profile columns and browser tracks are grouped by mark (all samples of one ChIP mark, then ATAC, RNA, sRNA and mC), samples in alphabetical order. `plot_order` in the options file changes it: `group_by: sample` puts every mark of one sample (its Levels) side by side; `samples: sheet` follows the sample sheet's rows, and `samples: {genotype: [WT, met1, ddm1], tissue: [leaf, root]}` sorts on the levels as listed, first factor first; `marks: sheet` or a list such as `[H3K9me2, ATAC, RNAseq, mC]` orders the marks (a family name, `ChIP`, `RNA`, `sRNA` or `mC`, places all its marks; marks left out follow in the default order, and marks no sample has are ignored). For one run, `--plot-group-by sample --sample-order genotype=WT:met1 --mark-order H3K9me2,mC`. Only the plots are redrawn; nothing is recomputed. The builder's Plotting section has the same settings, with a preview of the order (one genome at a time, since each genome's plots are drawn separately). Sample colours follow the same order and stay the same in every plot of a run (up to 20 levels per genome; past that, each plot is coloured on its own). Quote levels that YAML would read as numbers or booleans (`"01"`, `"yes"`).

### **6. Plotting metaplot profiles on regions**
Given a bed file, it will plot metaplot profiles (drawn in R from the deeptools `computeMatrix` matrix).
Edit `heatmap_target_file` and `heatmap_target_file_label` in the options file (the same target file fields as heatmap). To run the analysis:
```bash
epicc output --plot-type metaplot \
  --input-file data/target_genes.bed \
  --plot-label interesting_genes \
  --ref-genome ColCEN \
  --matrix regions \
  --env all
```
`--matrix` and `--env` options are identical to the heatmap above. Use `--env all` to include all samples including mC.\
Output is three pdf files, drawn in R from the deeptools matrix:
- `Profile__`: one panel per sample, a line per region group (told apart by dash pattern). Panels come in rows: one row per mark, or per sample under `plot_order: {group_by: sample}`, wrapped at 6 panels (`plot_theme_overrides: {profile_panels_per_row: N}`); a short row keeps the panel width.
- `Profile_pergroup__`: one panel per region group, a line per sample and mark. The colour names the sample and the dash pattern the mark, the same pattern for one mark in every sample, so a sample that lacks a mark doesn't shift the others; two legends say which is which. For mC and `all`, one panel per mark (CG, CHG, CHH, each ChIP mark…, each on its own y-axis) in each region-group row, a line per sample, so marks are never overlaid.
- `Profile_permark__`: one panel per mark (with `--env all`, every mark on its own, each mC context included), a line per sample in its colour, region groups told apart by dash pattern.

Several BED files (`--input-file a.bed,b.bed`) are region groups, as for the heatmap above, and `--profile-plot-range KEY=MIN:MAX,…` fixes the y axis of the panels of a type or mark (a panel with several columns spans the ranges given, widened to the range of its other columns, so a range set for one mark doesn't flatten the others; a curve beyond the range runs along the panel's edge).\
With `plot_allreps: true`, a genome with up to 10 samples (Levels) gives each sample its own hue and each replicate a shade of it, as long as every shade stays nearer its own sample's colour than any other sample's; otherwise, or past 10 samples, replicates share their sample's colour and are told apart by dash pattern in the per-group and per-mark profiles (legends "mark, replicate" and "regions, replicate"). The same colours are used in every plot of the run, browser backgrounds included. Dash patterns: ten in turn (`plot_theme_overrides: {dash_cycle: [...]}`); past ten marks they repeat, and the log names the marks that share one.\
By default, profiles are scaled by data type (`heatmaps_scales: "type"`; change to `"default"`, `"shared"` or `"sample"`).
By default, profiles represent the mean across all regions (`profiles_scale: "mean"`; change to `"median"`); the y-axis limits use the same average.
Plot type defaults to lines; set `plot_theme_overrides: {profile_type: fill}` (or `se`, `std`) for another style. The old `profiles_plot_params` option is gone; an options file that still sets it stops the run.
Window sizes and bin size are configured in `heatmaps` per matrix type in the options file (same as heatmap).

### **7. Plotting browser screenshots on regions**
Given a region file, it will plot a browser screenshot using R packages.
Edit `browser_target_file` and `browser_target_file_label` in the options file. To run the analysis:
```bash
epicc output --plot-type browser \
  --input-file data/target_loci.bed \
  --plot-label target_loci \
  --ref-genome ColCEN \
  --env all
```
The target file is a bed-like file with columns: Chr Start End ID Binsize Highlight_starts Highlight_widths.\
Each region will be printed individually and merged into a final PDF.\
Highlight columns are optional; they mark regions of the browser view with colored boxes. As many highlights as needed can be provided as comma-separated lists — the first highlight is blue and all others are red. For example, for a region chr1:1000-5000, col6=3000,4000 and col7=50,200 will produce a blue box at chr1:3000-3050 and a red box at chr1:4000-4200.\
Use `--env all` to include all samples, `most` for all data types except mC, or any single environment `[ChIP, ATAC, RNA, sRNA, mC]`.\
The TE track uses the genome's `te_file` from the options file when `browser_TE_file` is `true` (the default). Pass `--te-file PATH` to use a different TE annotation for this run; it is prepared beside the options-file one, not over it.\
Extra BED files can be drawn as annotation rows under the TE track:
```bash
epicc output --plot-type browser \
  --input-file data/target_loci.bed \
  --ref-genome ColCEN \
  --env all \
  --extra-tracks peaks.bed,dmrs.bed.gz \
  --extra-tracks-labels Peaks,DMRs \
  --extra-tracks-colors "#E78AC3,#B2182B"
```
Labels default to the file names and colours to a fixed palette. The same tracks can be set for every run with `browser_extra_tracks` in the options file.\
`--browser-plot-range KEY=MIN:MAX,…` fixes the y axis of the tracks of a data type or mark (keys as for the heatmap above), in place of the range `browser_scales` works out.\
Track colours: each mark gets its own line colour, taken in turn from a palette (`Set2_Dark2` by default), and the same mark keeps the same colour in every browser of a run. The fills are lighter shades of the line. Genes are grey with a black outline, TEs light green, and the track titles keep the sample colours. To change them, set `browser_colors` in the options file:
```yaml
browser_colors:
  default: tab10                    # another palette for the marks (tab10, Set1, Paired, ...) or a list of colours
  H3K9me2: darkred                  # one colour: the line; the fills are made lighter from it
  RNAseq: {fill: steelblue}         # only the fill; the line keeps its palette colour
  mCHH: {line: "#d95f02", fill_below: grey80}   # quote a hex colour
  ChIP: navy                        # a data type: every ChIP mark without its own entry, all drawn alike
  genes: {line: black, fill: grey80}
  TEs: darkolivegreen3              # one colour for genes or TEs: the fill
```
A key is a mark (an IP_target such as `H3K9me2`, `ATAC`, `RNAseq`, `RAMPAGE`, `sRNA_24nt`, `mCG`, …), a data type (`ChIP`, `sRNA`, `mC`), `genes`, `TEs` or `default`; a mark's entry replaces its data type's. A data track takes `line`, `fill` (above the baseline) and `fill_below` (fold-change dips, the minus strand of RNA and sRNA); genes and TEs take `line` and `fill`. Colours are hex or R colour names (`darkgreen`, `grey60`). A misspelt colour, or a track too light to see on white, stops the run at startup. Only the browsers are redrawn when colours change.\
For one run, `--browser-colors` (alias `--browser-colours`) sets the same entries, fields given by position as `LINE:FILL:FILL_BELOW` (an empty one left as it is):
```bash
epicc output --plot-type browser --input-file data/target_loci.bed --ref-genome ColCEN --env all \
  --browser-colors default=tab10,H3K9me2=darkred,RNAseq=:steelblue,genes=black:grey80
```
The fields the flag gives replace those of the options file; the rest stay. In the builder, the Plotting Options have a Browser colors block: the palette, genes and TEs, then, folded, a row per data type and per mark of the sheet, each with a drawing of the track.\
If the region holds too many genes or isoforms for the gene track, the plot falls back to one model per gene, then to all genes on a single row without names.

### **8. Rerunning a specific analysis**
To force Snakemake to recreate a specific output, use `epicc run -- <target_file> --forcerun <rule>` or pass the target via `epicc run -- --force <target_file>`. For example:
```bash
epicc run -- results/combined/plots/srna_sizes_stats_test_snakemake_sRNA.pdf --force
```
If only the combined analysis needs to be redone (not the data-type-specific steps), delete the checkpoint files in `results/combined/chkpts/` and in the relevant environment directory `results/<env>/chkpts/<env>_analysis__<analysis_name>__<ref_genome>.done`. Alternatively, use `epicc clean --intermediates` to remove all checkpoints and trigger full reanalysis on the next run.

## Output Structure

```
EPICC/
├── config/			# Main options file and recommended location for sample files and target files
├── data/			# Test material and examples (e.g. zm_structural_RNAs.fa.gz)
├── Help/			# Help files (e.g. Structural_RNAs_Rfam.md, Gene_Ontology.md)
├── profiles/
│	├── default/		# Workflow-level per-rule resource/thread defaults
│	├── slurm/		# Config file to run the pipeline on a SLURM cluster
│	└── uge/		# Config file to run the pipeline on a UGE cluster (qsub)
├── tools/
│	└── epicc-builder.html	# Local HTML5 sample sheet and options builder
├── workflow/
│	├── envs/		# Conda environment YAML files per analysis type
│	├── rules/		# Snakemake rule files by data type
│	├── scripts/		# R and Python scripts for analysis and plotting
│	└── Snakefile		# Main Snakefile
├── genomes/			# Genome directories created upon run
│	└── {ref_genome}/	# Reference genome directories with sequence, annotation and indexes
└── results/			# Results directories created upon run
	├── .tmp/		# Per-job TMPDIR scratch space (auto-cleaned after each job)
	├── combined/		# Combined analysis results
	│	├── bedfiles/	# Peak calling results
	│	├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
	│	├── logs/	# Log files
	│	├── matrix/	# Data matrices
	│	├── plots/	# Visualization plots
	│	└── reports/	# Analysis reports 
	└── <env>/		# Data type specific directories (ChIP, ATAC, RNA, sRNA, mC)
		├── chkpts/	# Checkpoint files; delete to trigger rerunning the corresponding analysis
		├── fastq/	# Processed FASTQ files
		├── logs/	# Log files
		├── mapped/	# Mapped reads (BAM)
		├── plots/	# Data type specific plots
		├── reports/	# QC reports
		├── tracks/	# Track files (bigwigs)
		└── */		# Data-specific directories (e.g. peaks/ for ChIP, DEG/ for RNA, DMRs/ and methylcall/ for mC, clusters/ for sRNA)
```

## Known potential issues

1. Relationship between IP and Input for ChIP-seq samples\
Control samples are linked via the `Control` column in the sample sheet (must be a valid Sample_ID). IP and Control samples must use the same Read_layout (both PE or both SE).

2. small RNA-seq libraries\
Different small RNAseq libraries have different chemistry and might need to be trimmed differently. For now, the code only works if all your samples were done using the same library preparation, either NEXTflex v3 or not. If you have a mix of libraries, you should run the pipeline with each kind separately, and then rerun the analysis with all the samples you want to anlayze together.

3. idr/numpy version\
IDR relies on an older version of numpy to work (due to deprecated np.int) and needs to be loaded as a seperate environment. Not best practice, but more portable than patching idr (np.int=int).

4. SLURM wall-time limits\
The shipped `profiles/slurm/config.yaml` sets a default runtime of 60 minutes per job; individual rules override this with their own `runtime` resource. If your cluster has tighter limits, increase the `default-resources: runtime` value in the profile, or add per-rule overrides under `set-resources`. If some jobs require a specific Quality-of-Service (QoS) setting on your cluster, add `slurm_extra: "'--qos=<your_qos>'"` under the relevant rule in `set-resources`.

5. Help for local fastq files naming convention\
If using local fastq files for paired-end data, provide comma-separated R1 and R2 paths in the `Read_files` column (e.g. `/path/sample_R1.fq.gz,/path/sample_R2.fq.gz`). Files can use extensions `.fq` or `.fastq` and may be gzipped (`.gz`).

6. `sbatch: error: Unable to open file assigned`\
After a SLURM node failure, every remaining job can fail at submission time with `sbatch: error: Unable to open file assigned,<node>` and no SLURM log (the jobs were never submitted). This is a bug in `snakemake-executor-plugin-slurm`: SLURM requeues the node-failed job under its original ID, the plugin reads the node list of that pending record back from `sacct`, gets the placeholder `None assigned`, and passes it unquoted to later submissions as `--exclude=None assigned,<node>`. Jobs already running are unaffected and the run drains; relaunching resumes it. The shipped SLURM profile sets `slurm-requeue: true` so the plugin keeps tracking the requeued job instead of also retrying it. A site profile without that flag runs both copies at once in the same output directory; if that happens, `scancel` the leftover jobs from the old run before relaunching. See `dev/docs/upstream_blockers.md`.

## FAQ

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request. The user documentation is in [`docs/`](docs/source/); a change that users would notice updates it in the same pull request.

## License

This project is licensed under the MIT License — a permissive license that
allows use, modification, and distribution (including commercially), provided
the copyright notice and license text are retained.

See the [LICENSE](LICENSE) file for full details.

## Citation

If you use EpigeneticButton in your research, please cite:

```
Cahn, J., Regulski, M., Lynn, J. et al. MaizeCODE reveals bi-directionally expressed enhancers that harbor molecular signatures of maize domestication. Nat Commun 15, 10854 (2024). https://doi.org/10.1038/s41467-024-55195-w
```

## References 

This pipeline is only a combination of great tools developped by others. A non-exhaustive list of packages used are listed below. Please refer to them for more details.
- [AnnotationForge](https://bioconductor.org/packages/release/bioc/html/AnnotationForge.html)
- [bedtools](https://bedtools.readthedocs.io/en/latest/)
- [Bismark](https://www.bioinformatics.babraham.ac.uk/projects/bismark/)
- [Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml)
- [ComplexUpset](https://krassowski.github.io/complex-upset/index.html)
- [Conda](https://anaconda.org/anaconda/conda)
- [fastp](https://github.com/OpenGene/fastp)
- [deepTools](https://deeptools.readthedocs.io/en/develop/index.html)
- [DMRcaller](https://bioconductor.org/packages/release/bioc/html/DMRcaller.html)
- [edgeR](https://www.bioconductor.org/packages/release/bioc/html/edgeR.html)
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [ggplot2](https://ggplot2.tidyverse.org/)
- [IDR](https://github.com/nboley/idr)
- [MACS2](https://pypi.org/project/MACS2/#description)
- [Python](https://www.python.org/)
- [R](https://www.r-project.org/)
- [Samtools](https://www.htslib.org/)
- [ShortStack](https://github.com/MikeAxtell/ShortStack)
- [Snakemake](https://snakemake.readthedocs.io/en/stable/)
- [SRA-Toolkit](https://github.com/ncbi/sra-tools)
- [STAR](https://github.com/alexdobin/STAR)
- [The MEME suite](https://meme-suite.org/meme/doc/meme-chip.html?man_type=web)
- [topGO](https://bioconductor.org/packages/release/bioc/html/topGO.html)
- [UCSC-GenomeBrowser-kent](https://github.com/ucscGenomeBrowser/kent/)

## Contact

For questions or support, please open an issue in the GitHub repository.
