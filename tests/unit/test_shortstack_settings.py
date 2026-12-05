"""shortstack_params and the Dicer range it sets.

The Dicer range of the per-sample ShortStack runs (shortstack_params) also
sets the joint ShortStack run and the sRNA cluster size classes; the track
sizes (srna_min/max_size) are apart from it. The old srna_mapping_params is
refused, naming the new key.
"""

import os
import sys

import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts"))

from config_validation import SHORTSTACK_DICER_DEFAULTS, shortstack_settings


def test_shipped_options_give_21_to_24():
    with open(os.path.join(ROOT, "config", "epicc-options.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    params, dicer = shortstack_settings(cfg)
    assert params == cfg["shortstack_params"]
    assert dicer == (21, 24)


def test_bounds_are_read_from_the_params():
    params, dicer = shortstack_settings(
        {"shortstack_params": "--mmap u --dicermin 20 --dicermax 25 --known_miRNAs k.fa"})
    assert params == "--mmap u --dicermin 20 --dicermax 25 --known_miRNAs k.fa"
    assert dicer == (20, 25)


@pytest.mark.parametrize("params", ["--dicermi 20 --dicerma 25", "--dicermi=20 --dicerma=25",
                                    "--dicermin 20 --dicermax=25"])
def test_abbreviations_argparse_accepts_are_read(params):
    # ShortStack's argparse takes an unambiguous prefix, so the joint run
    # and the cluster classes must read the same bounds the sample runs get
    assert shortstack_settings({"shortstack_params": params})[1] == (20, 25)


def test_ambiguous_or_unrelated_prefixes_are_not_bounds():
    # --dicerm names neither (argparse refuses it); --dn_mirna is another option
    assert shortstack_settings({"shortstack_params": "--dicerm 20 --dn_mirna"})[1] == (21, 24)


def test_equals_form_and_last_occurrence_win():
    _, dicer = shortstack_settings(
        {"shortstack_params": "--dicermin=18 --dicermax 30 --dicermax=26"})
    assert dicer == (18, 26)


@pytest.mark.parametrize("cfg", [{}, {"shortstack_params": None},
                                 {"shortstack_params": "--mmap u"}])
def test_missing_bounds_take_shortstack_defaults(cfg):
    assert shortstack_settings(cfg)[1] == SHORTSTACK_DICER_DEFAULTS


def test_one_bound_keeps_the_other_default():
    assert shortstack_settings({"shortstack_params": "--dicermax 26"})[1] == (21, 26)


def test_track_sizes_do_not_move_the_dicer_range():
    cfg = {"shortstack_params": "--mmap u", "srna_min_size": 18, "srna_max_size": 30}
    assert shortstack_settings(cfg)[1] == (21, 24)


@pytest.mark.parametrize("params, msg", [
    ("--dicermin", "has no value"),
    ("--dicermin x", "positive integer"),
    ("--dicermax 0", "positive integer"),
    ("--dicermin 25 --dicermax 22", "above"),
    ("--dicermin 25", "above"),
])
def test_bad_bounds_are_refused(params, msg):
    with pytest.raises(ValueError, match=msg):
        shortstack_settings({"shortstack_params": params})


def test_old_key_is_refused_with_the_new_name():
    cfg = {"srna_mapping_params": "--mmap u --dicermin 20 --dicermax 24",
           "shortstack_params": "--mmap u --dicermin 21 --dicermax 24"}
    with pytest.raises(ValueError) as err:
        shortstack_settings(cfg)
    text = str(err.value)
    assert "renamed shortstack_params" in text
    assert 'shortstack_params: "--mmap u --dicermin 20 --dicermax 24"' in text
