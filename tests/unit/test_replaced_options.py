"""Renamed or removed options stop the run, naming what replaces them."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))

from config_validation import REPLACED_GENOME_OPTIONS, REPLACED_OPTIONS, replaced_options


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
