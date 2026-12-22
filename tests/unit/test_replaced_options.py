"""Renamed or removed options stop the run, naming what replaces them."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))

import pytest

from config_validation import (REPLACED_GENOME_OPTIONS, REPLACED_OPTIONS,
                               REPLACED_STRATEGY_OPTIONS, min_mapq, replaced_options)


def test_none_set():
    assert replaced_options({"chip_mapping_strategy": "unique",
                             "genomes": {"ColCEN": {"ncbi_taxid": 3702}}}) == []


def test_top_level_and_genome_keys_are_named():
    assert replaced_options({"chip_mapping_option": "unique", "QC_option": "all",
                             "genomes": {"ColCEN": {"ncbiID": 3702}, "B73": None}}) == [
        "chip_mapping_option -> chip_mapping_strategy",
        "QC_option -> " + REPLACED_OPTIONS["QC_option"],
        "genomes.ColCEN.ncbiID -> genomes.ColCEN.ncbi_taxid",
    ]


def test_the_filter_of_a_mapping_strategy_is_named():
    assert replaced_options({"bt2_mapping_strategy": {
        "default": {"min_mapq": 10}, "mine": {"filter": "-q 20"}, "x": None}}) == [
        "bt2_mapping_strategy.mine.filter -> bt2_mapping_strategy.mine.min_mapq "
        "(the number after -q; 0 without one)"]
    assert replaced_options({"bt2_mapping_strategy": None}) == []


def test_min_mapq():
    def read(value):
        return min_mapq({"bt2_mapping_strategy": {"s": {"min_mapq": value}}}, "s")
    assert [read(v) for v in (0, 10, "20", 255)] == [0, 10, 20, 255]
    for bad in (None, True, -1, 7.5, 256, "", "-q 10", [10]):
        with pytest.raises(ValueError, match=r"bt2_mapping_strategy\.s\.min_mapq"):
            read(bad)


def test_shipped_options_set_none():
    import yaml
    path = os.path.join(os.path.dirname(__file__), "..", "..", "config", "epicc-options.yaml")
    with open(path) as fh:
        assert replaced_options(yaml.safe_load(fh)) == []


def test_replacements_are_not_replaced_themselves():
    for new in list(REPLACED_OPTIONS.values()) + list(REPLACED_GENOME_OPTIONS.values()):
        assert new not in REPLACED_OPTIONS and new not in REPLACED_GENOME_OPTIONS


def test_builder_names_every_option_the_pipeline_refuses():
    """The builder's import names (and does not import) what the pipeline
    refuses: REPLACED_OPTIONS, the old plot options and the options with a
    check of their own."""
    import json
    import re
    from config_validation import REMOVED_PLOT_OPTIONS
    html = open(os.path.join(os.path.dirname(__file__), "..", "..", "tools",
                             "epicc-builder.html")).read()

    def js_keys(name):
        block = re.search(r"var " + name + r" = (\{[\s\S]*?\});\n", html).group(1)
        return set(re.findall(r"^\s*(\w+):", block, re.M) or re.findall(r"(\w+):", block))

    refused = (set(REPLACED_OPTIONS) | set(REMOVED_PLOT_OPTIONS)
               | {"srna_mapping_params", "structural_rna_depletion", "jaspar_db"})
    assert js_keys("REPLACED_OPTIONS") == refused
    assert js_keys("REPLACED_GENOME_OPTIONS") == set(REPLACED_GENOME_OPTIONS)
    assert js_keys("REPLACED_STRATEGY_OPTIONS") == set(REPLACED_STRATEGY_OPTIONS)
