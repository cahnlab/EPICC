"""motif_params: defaults, the optional STREME cap, and the retired n_motifs;
the motifs / motifs_allreps switches."""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(
    os.path.dirname(__file__), "..", "..", "workflow", "scripts"))

from config_validation import MOTIF_DEFAULTS, motif_settings, motif_switches


def test_defaults_when_missing_or_null():
    for cfg in ({}, {"motif_params": None}, {"motif_params": {}}):
        settings, warnings = motif_settings(cfg)
        assert settings == MOTIF_DEFAULTS and warnings == []
    assert MOTIF_DEFAULTS["meme_nmotifs"] == 3
    assert MOTIF_DEFAULTS["streme_nmotifs"] is None


def test_given_values_win():
    settings, _ = motif_settings({"motif_params": {"meme_nmotifs": 5, "streme_nmotifs": 0}})
    assert settings["meme_nmotifs"] == 5 and settings["streme_nmotifs"] == 0
    assert settings["min_width"] == 6


def test_command_line_strings():
    # snakemake --config motif_params={...} passes nested values as strings
    settings, _ = motif_settings({"motif_params": {"meme_nmotifs": "5", "streme_nmotifs": "8"}})
    assert settings["meme_nmotifs"] == 5 and settings["streme_nmotifs"] == 8
    settings, _ = motif_settings({"motif_params": {"streme_nmotifs": "null"}})
    assert settings["streme_nmotifs"] is None


def test_n_motifs_is_ignored_with_a_warning():
    settings, warnings = motif_settings({"motif_params": {"n_motifs": 10}})
    assert settings == MOTIF_DEFAULTS
    assert len(warnings) == 1 and "n_motifs is no longer used" in warnings[0]


def test_unknown_key_warns():
    _, warnings = motif_settings({"motif_params": {"meme_nmotif": 4}})
    assert "unknown key(s) meme_nmotif" in warnings[0]


@pytest.mark.parametrize("params, msg", [
    ({"streme_nmotifs": -1}, "streme_nmotifs must be a whole number"),
    ({"meme_nmotifs": None}, "meme_nmotifs must be a whole number"),
    ({"meme_nmotifs": "three"}, "meme_nmotifs must be a whole number"),
    ({"meme_nmotifs": True}, "meme_nmotifs must be a whole number"),
    ({"min_width": 25}, "min_width is larger than max_width"),
])
def test_bad_values(params, msg):
    with pytest.raises(ValueError, match=msg):
        motif_settings({"motif_params": params})


def test_not_a_mapping():
    with pytest.raises(ValueError, match="must be a mapping"):
        motif_settings({"motif_params": [3]})


@pytest.mark.parametrize("cfg, expected", [
    ({}, (True, False)),
    ({"motifs": None, "motifs_allreps": None}, (True, False)),
    ({"motifs": True, "motifs_allreps": True}, (True, True)),
    # snakemake --config and a quoted YAML value hand over strings
    ({"motifs": "false", "motifs_allreps": "false"}, (False, False)),
    ({"motifs": "True", "motifs_allreps": "yes"}, (True, True)),
    ({"motifs": "off", "motifs_allreps": "0"}, (False, False)),
])
def test_switches_read_as_flags(cfg, expected):
    motifs, allreps, warnings = motif_switches(cfg)
    assert (motifs, allreps) == expected and warnings == []


@pytest.mark.parametrize("motifs", [False, "false"])
def test_allreps_without_motifs_is_off_with_a_warning(motifs):
    on, allreps, warnings = motif_switches({"motifs": motifs, "motifs_allreps": True})
    assert (on, allreps) == (False, False)
    assert len(warnings) == 1 and "motifs_allreps is ignored" in warnings[0]


@pytest.mark.parametrize("key", ["motifs", "motifs_allreps"])
def test_switch_that_is_no_flag(key):
    with pytest.raises(ValueError, match=f"{key} must be true or false"):
        motif_switches({key: "sometimes"})
