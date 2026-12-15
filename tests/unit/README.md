# Unit Tests

Unit tests for EPICC's scripts, rule helpers, rule shells, the `epicc` CLI and
the builder. `tests/README.md` lists every file, grouped by area, with the
tools each one looks for.

## Running

From the repository root, with the `epicc` env active:

```bash
# All unit tests
pytest tests/unit/ -v

# One file, class or test
pytest tests/unit/test_validate_dmc_input.py -v
pytest tests/unit/test_validate_dmc_input.py::TestValidateBedMethyl -v

# Coverage (needs pytest-cov)
pytest tests/unit/ --cov=workflow/scripts --cov-report=term-missing
```

Tests that run R scripts, deeptools, the UCSC tools, STAR, ShortTracks or node
skip, naming what they need, when it is not on PATH. `dev/docs/README.md`
("Side env for the R and deeptools tests") gives the env that provides them.

## Fixtures and data

- `tests/conftest.py`: `temp_dir`, `sample_chrom_sizes`, bedMethyl contents
  (`valid_bedmethyl_content`, `valid_bedmethyl_10col_content`,
  `bedmethyl_with_header`) and mock BAM header and reads
  (`mock_bam_header`, `mock_bam_read_with_mm_ml`, `mock_bam_read_without_mm`).
- `tests/data/`: mock bedMethyl and chrom.sizes files (`tests/data/README.md`).
- `tests/unit/data/plot_scales_golden.json`: the old `computing_matrix_scales`
  output for `test_plot_scales.py` (regenerate with `dev/gen_plot_scales_golden.py`).
- `tests/unit/js/`: the builder suites that `test_builder_*.py` and `test_plot_order_builder.py` run in node.

Most tests build their inputs in `tmp_path`. Tests of rule code read the shipped
rule files (`workflow/rules/*.smk`), exec their helper functions or run their
shell text, so they check the code the pipeline runs rather than a copy.

## Writing new tests

- One file per module or feature: `tests/unit/test_<module>.py`, with a
  docstring saying what it covers and why (the cause, for a regression test).
- Test both what is accepted and what is refused, including the message a user
  would see.
- A test that needs an external tool skips with a reason naming it
  (`pytest.mark.skipif(shutil.which("tool") is None, reason="tool not on PATH")`),
  so a missing tool shows as a skip, never as a pass.
- Use `@pytest.mark.slow` for anything that takes more than a few seconds.
- Add the file to the tables of `tests/README.md`.
