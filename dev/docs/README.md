# Developer Guide

Setup and conventions for developing and testing EPICC. The user documentation's [Development](https://epicc-documentation.readthedocs.io/en/latest/development.html) page (`docs/source/development.rst`) gives contributors the overview; keep the two in step.

## Environment setup

One command sets up a complete dev environment — Snakemake, testing tools, aligners for test data preparation, and the GitHub CLI:

```bash
conda create -n epicc -y -c conda-forge -c bioconda \
    --file config/epicc-env.txt \
    pytest samtools gh \
    bowtie2 star bismark pigz sra-tools awscli
conda activate epicc
```

| Package | Purpose |
|---------|---------|
| `config/epicc-env.txt` | Snakemake + executor plugins (base pipeline requirement) |
| `pytest` | Test framework (`pytest tests/` commands) |
| `samtools` | Unit tests on synthetic SAM data + BAM subsetting for test data prep |
| `gh` | GitHub CLI for PRs, issues, CI interaction |
| `bowtie2` | Alignment for ChIP-seq / sRNA-seq test data subsetting |
| `star` | Alignment for RNA-seq / RAMPAGE test data subsetting |
| `bismark` | Alignment for WGBS/EMseq test data subsetting |
| `pigz` | Parallel gzip for downloaded FASTQs |
| `sra-tools` | `fasterq-dump` for SRA downloads |
| `awscli` | S3 downloads for ONT Open Data (dmC modBAM) |

The aligner and SRA packages are only needed for preparing new test datasets with `scripts/subset_test_data.sh`. For routine development (editing code and running existing tests), just Snakemake + pytest + samtools is sufficient.

### Optional tools

Not needed for routine development but useful for specific tasks. Install as needed:

```bash
conda install -n epicc -y -c conda-forge -c bioconda gffread infernal seqkit bedtools
```

| Package | Purpose |
|---------|---------|
| `gffread` | GFF/GTF conversion for preparing new test genome annotations |
| `infernal` | Structural RNA depletion databases for new reference genomes (see "How to create your own Rfam library" in `docs/source/help.rst`) |
| `seqkit` | FASTA/FASTQ inspection during test data preparation |
| `bedtools` | Ad-hoc genome arithmetic (available at runtime in conda sub-envs) |

### Side env for the R and deeptools tests

Many unit tests run the pipeline's R scripts, deeptools, the UCSC bigwig tools,
STAR or ShortTracks, and skip, naming what they need, when those are not on
PATH (`tests/README.md`, "Tools the unit tests look for"). They go in a side
env, so that `epicc` stays as `config/epicc-env.txt` builds it (the rule envs
of `workflow/envs/` can't stand in: each holds only part of these tools):

```bash
conda create -n epicc-test -y -c conda-forge -c bioconda \
    r-base r-data.table r-jsonlite r-scales r-ggplot2 r-patchwork \
    r-dplyr r-tidyr r-stringr r-gplots r-rcolorbrewer r-complexupset \
    bioconductor-complexheatmap bioconductor-edger bioconductor-gviz \
    bioconductor-txdbmaker bioconductor-rtracklayer \
    "deeptools>=4,<5" bedtools pigz seqkit nodejs \
    ucsc-bedgraphtobigwig ucsc-bigwigtobedgraph ucsc-bedsort \
    star shorttracks
```

| Packages | Tests |
|----------|-------|
| the R packages | heatmaps, profiles, matrices, scales, theme, labels, plot order, UpSet, browser, DEG and RPKM |
| `deeptools` | comparisons of the R plots and matrices with deeptools' own output |
| `bedtools`, `pigz` | CX-report merging, browser extra tracks |
| `ucsc-*`, `star`, `shorttracks` | bigwig padding, the `all` matrix join, per-replicate track rules |
| `seqkit` | NEXTflex deduplication |
| `nodejs` | the builder suites (`tests/unit/js/`) |

Append its `bin/` to PATH after the `epicc` env's, so `python`, `snakemake`,
`pytest` and `samtools` still come from `epicc`:

```bash
conda activate epicc
export PATH="$PATH:$(conda run -n epicc-test sh -c 'echo $CONDA_PREFIX')/bin"
pytest tests/unit/ -v
```

`test_diffpeaks.py` also runs MAnorm when a conda env with it exists under
`.snakemake/conda/` (a ChIP or ATAC run's rule env, or one built for the test):

```bash
conda env create -p .snakemake/conda/manorm-unit-test -f workflow/envs/epibutton_chip.yaml
```

`snakemake --conda-cleanup-envs` removes that env with the others; build it again the same way.

## Running tests

All test commands assume the `epicc` env is active, with the side env above on PATH for the tests that need it.

```bash
# Unit tests (no data downloads; several minutes with the side env on PATH)
pytest tests/unit/ -v

# Integration dry-run (validates Snakemake DAG resolution with S. pombe test data)
pytest tests/integration/test_pombe_dryrun.py -v

# mC dry-run (validates bisulfite/dmC workflow DAG across assay types)
pytest tests/integration/test_mC_dryrun.py -v

# Full validation (dry-run + pipeline execution + output checks)
scripts/validate_pombe.sh --all
```

See `tests/README.md` for detailed test documentation and `CLAUDE.md` for the full test command reference.

## Profiling pipeline runs

`dev/profile_snakemake_log.py` parses Snakemake log files and reports per-rule
timing, phase summaries, slowest individual jobs, and parallelism stats.

```bash
python dev/profile_snakemake_log.py --latest                # markdown to stdout
python dev/profile_snakemake_log.py --latest --html r.html  # self-contained HTML with Gantt chart
python dev/profile_snakemake_log.py .snakemake/log/<file>.snakemake.log
python dev/profile_snakemake_log.py results/                # aggregate a run by its output_dir
```

## Project layout (dev-relevant)

```
dev/
    docs/
        README.md             # This file
        design-decisions.md   # Architectural decisions and rationale
        sample-sheet-spec.md  # Sample sheet format specification
        sample-uid-cache.md   # Proposal: per-sample caching via derived UIDs
        r-plotting-plan.md    # Plan for moving the deeptools plots to R
        benchmarks.md         # Pipeline benchmarking notes
        profile_test_cases.html  # Execution profiles of the test-case runs
        TODO.md               # Active roadmap and backlog
        upstream_blockers.md  # Pins/workarounds tied to upstream constraints
    plans/                    # Archived implementation plans (gitignored)
    reference/                # Frozen old code that tests compare against
    gen_*.py                  # Regenerate the JSON tables scripts and tests read
    plot_compare.py           # Old/new renders of a plot moved to R, side by side
    scales_rule.py            # Runs computing_matrix_scales' shell, old or new (tests)
    profile_snakemake_log.py  # Snakemake run profiler (see above)
tests/
    unit/                     # Unit tests (tests/README.md lists them)
    integration/              # Snakemake dry-run, sample-cache and post-run tests
        data/                 # Test data, sample sheets, and design docs
            pombe_design.md   # S. pombe test case design
            colcen_design.md  # A. thaliana ColCEN test case design
            hg38_chr21_design.md  # Human chr21 test case design
scripts/
    validate_pombe.sh         # S. pombe integration test orchestrator
    subset_test_data.sh       # SLURM-based chromosome subsetting for test data prep
tools/
    epicc-builder.html        # Sample sheet and config builder app
docs/
    requirements.txt          # Sphinx and theme for the user documentation
    source/                   # Its pages (Read the Docs, from .readthedocs.yaml)
```

## Conventions

- **Commits**: Imperative mood, concise subject line. No co-author attribution lines.
- **Tests**: Write tests for new logic. Unit tests go in `tests/unit/test_<module>.py`. Use `@pytest.mark.slow` for anything that takes more than a few seconds.
- **User documentation**: A change users could notice, or could use, updates the pages in `docs/source/` in the same PR, and every other page that mentions what it changed; build them with `sphinx-build -W --keep-going -b html docs/source <dir>` after `pip install -r docs/requirements.txt` in a virtual environment of its own (Python 3.13 or later), not the `epicc` env, whose packages Snakemake runs with (CLAUDE.md, "User Documentation").
- **Design decisions**: When making a significant architectural choice, add an entry to `dev/docs/design-decisions.md`, at the end of the topic section it belongs to (not at the end of the file).
- **Conda environments**: Analysis tool environments live in `workflow/envs/`. See `dev/docs/design-decisions.md` (Conda Environment Strategy) for the rationale behind the current 6-env structure (`epibutton_plots.yaml` added to the five of that section's first entry).
