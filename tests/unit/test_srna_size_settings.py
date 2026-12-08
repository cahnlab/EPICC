"""sRNA size settings and NEXTflex gating (config_validation.py).

One bigwig track is made per read size from srna_min_size to srna_max_size,
and a heatmap size needs its track, so the heatmap sizes lie within that
range, each listed once; srna_min_size is at least the sRNA min_read_length,
except with trimmed_fastqs, whose reads are used as given. Sizes may be
quoted, and srna_heatmap_sizes a single size. NEXTflex deduplication runs
only on reads EPICC trims.
"""

import os
import sys

import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts"))

from config_validation import nextflex_dedup, srna_size_settings as _settings
from sample_sheet import trimming_setting


def srna_size_settings(cfg):
    # As the Snakefile calls it: the floor resolved by trimming_setting.
    return _settings(cfg, trimming_setting(cfg, "min_read_length", "sRNA", "sRNA"))


def _cfg(**kw):
    cfg = {"srna_min_size": 21, "srna_max_size": 24, "srna_heatmap_sizes": [21, 22, 24],
           "min_read_length": {"sRNA": 15}, "trimmed_fastqs": False}
    cfg.update(kw)
    return cfg


def test_shipped_options_pass():
    with open(os.path.join(ROOT, "config", "epicc-options.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    assert srna_size_settings(cfg) == ([21, 22, 23, 24], [21, 22, 24])


def test_quoted_sizes_become_ints():
    cfg = _cfg(srna_min_size="20", srna_max_size=" 22 ", srna_heatmap_sizes=["21", "022"],
               min_read_length={"sRNA": "15"})
    assert srna_size_settings(cfg) == ([20, 21, 22], [21, 22])


def test_a_single_heatmap_size_is_a_list():
    assert srna_size_settings(_cfg(srna_heatmap_sizes=22))[1] == [22]
    assert srna_size_settings(_cfg(srna_heatmap_sizes="22"))[1] == [22]


def test_no_heatmap_sizes():
    assert srna_size_settings(_cfg(srna_heatmap_sizes=None))[1] == []
    assert srna_size_settings(_cfg(srna_heatmap_sizes=[]))[1] == []


def test_bounds_are_inclusive():
    assert srna_size_settings(_cfg(srna_heatmap_sizes=[21, 24]))[1] == [21, 24]
    assert srna_size_settings(_cfg(srna_min_size=15, srna_heatmap_sizes=[15]))[0][0] == 15
    assert srna_size_settings(_cfg(srna_min_size=21, srna_max_size=21,
                                   srna_heatmap_sizes=[21])) == ([21], [21])


@pytest.mark.parametrize("sizes, message", [
    ([20, 21, 26], r"srna_heatmap_sizes: 20, 26 nt are outside the track sizes "
                   r"srna_min_size\.\.srna_max_size \(21\.\.24\)"),
    ([19, 21], r"srna_heatmap_sizes: 19 nt is outside"),
    ([21, 22, 21], r"srna_heatmap_sizes: 21 nt is listed twice"),
    ([21, "21", 22, 22], r"srna_heatmap_sizes: 21, 22 nt are listed twice"),
])
def test_heatmap_sizes_refused(sizes, message):
    with pytest.raises(ValueError, match=message):
        srna_size_settings(_cfg(srna_heatmap_sizes=sizes))


def test_min_track_size_at_least_the_min_read_length():
    with pytest.raises(ValueError, match=r"srna_min_size \(14\) is below the sRNA min_read_length \(15\)"):
        srna_size_settings(_cfg(srna_min_size=14, srna_heatmap_sizes=[21]))


def test_trimmed_fastqs_have_no_floor():
    assert srna_size_settings(_cfg(trimmed_fastqs=True, srna_min_size=1,
                                   srna_heatmap_sizes=[12, 21])) == (list(range(1, 25)), [12, 21])


def test_min_read_length_zero_means_no_floor():
    assert srna_size_settings(_cfg(min_read_length={"sRNA": 0}, srna_min_size=1,
                                   srna_heatmap_sizes=[1]))[0][0] == 1
    with pytest.raises(ValueError, match="min_read_length.sRNA must be a non-negative"):
        srna_size_settings(_cfg(min_read_length={"sRNA": -1}))


def test_max_below_min_is_refused():
    with pytest.raises(ValueError, match=r"srna_max_size \(20\) is below srna_min_size \(21\)"):
        srna_size_settings(_cfg(srna_max_size=20, srna_heatmap_sizes=[]))


@pytest.mark.parametrize("key,value", [("srna_min_size", "x"), ("srna_max_size", 0),
                                       ("srna_min_size", True), ("srna_heatmap_sizes", [21.5]),
                                       ("srna_heatmap_sizes", [True]), ("srna_max_size", None)])
def test_sizes_are_positive_whole_numbers(key, value):
    with pytest.raises(ValueError, match="positive whole number"):
        srna_size_settings(_cfg(**{key: value}))


def test_nextflex_runs_only_on_reads_epicc_trims():
    assert nextflex_dedup({"nextflex_v3_deduplication": True, "trimmed_fastqs": False}) == (True, [])
    assert nextflex_dedup({"nextflex_v3_deduplication": False, "trimmed_fastqs": True}) == (False, [])
    on, warnings = nextflex_dedup({"nextflex_v3_deduplication": True, "trimmed_fastqs": True})
    assert on is False
    assert len(warnings) == 1 and "ignored with trimmed_fastqs" in warnings[0]
