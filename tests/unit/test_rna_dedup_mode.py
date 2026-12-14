"""rna_deduplicate: none / pe / all, the old booleans refused, and epicc's flag."""

import importlib.util
import os
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))

from config_validation import rna_dedup_mode

_EPICC_SRC = Path(__file__).resolve().parents[2] / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_dedup", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_dedup", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_dedup", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


@pytest.mark.parametrize("value, mode", [
    ("none", "none"), ("pe", "pe"), ("all", "all"), ("ALL", "all"), (None, "none"),
])
def test_modes(value, mode):
    assert rna_dedup_mode({"rna_deduplicate": value}) == mode


def test_default_is_none():
    assert rna_dedup_mode({}) == "none"


@pytest.mark.parametrize("value", [True, False, "true", "false", "no", "off"])
def test_old_booleans_are_refused(value):
    with pytest.raises(ValueError, match="pe for paired-end samples only"):
        rna_dedup_mode({"rna_deduplicate": value})


def test_unknown_value_is_an_error():
    with pytest.raises(ValueError, match="none, pe, all"):
        rna_dedup_mode({"rna_deduplicate": "se"})


def _override(*flags):
    args = epicc.build_parser().parse_args(["run", "--samples", "s.tsv", *flags])
    return [o for o in epicc._collect_config_overrides(args) if o.startswith("rna_deduplicate")]


@pytest.mark.parametrize("flags, expected", [
    ((), []),
    (("--rna-deduplicate",), ["rna_deduplicate=pe"]),
    (("--rna-deduplicate", "all"), ["rna_deduplicate=all"]),
    (("--rna-deduplicate", "none"), ["rna_deduplicate=none"]),
    (("--no-rna-deduplicate",), ["rna_deduplicate=none"]),
])
def test_cli_flag(flags, expected):
    assert _override(*flags) == expected


def test_cli_rejects_unknown_mode():
    with pytest.raises(SystemExit):
        epicc.build_parser().parse_args(["run", "--samples", "s.tsv", "--rna-deduplicate", "se"])
