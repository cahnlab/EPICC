"""srna_min_size..srna_max_size are the sRNA track sizes; srna_heatmap_sizes
must be among them (srna_size_settings)."""

import os
import sys

import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts"))

from config_validation import srna_size_settings


def test_shipped_options():
    with open(os.path.join(ROOT, "config", "epicc-options.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    assert srna_size_settings(cfg) == ([21, 22, 23, 24], [21, 22, 24])


def test_quoted_sizes_become_ints():
    cfg = {"srna_min_size": "20", "srna_max_size": "22", "srna_heatmap_sizes": ["21"]}
    assert srna_size_settings(cfg) == ([20, 21, 22], [21])
    assert srna_size_settings({**cfg, "srna_heatmap_sizes": ["021"]})[1] == [21]


def test_a_lone_heatmap_size_is_a_list():
    assert srna_size_settings({"srna_heatmap_sizes": 22}) == ([21, 22, 23, 24], [22])


def test_no_heatmap_sizes():
    assert srna_size_settings({"srna_min_size": 21, "srna_max_size": 21,
                               "srna_heatmap_sizes": None}) == ([21], [])


@pytest.mark.parametrize("cfg, msg", [
    ({"srna_heatmap_sizes": [19, 21]}, "19 nt is outside the track sizes"),
    ({"srna_heatmap_sizes": [19, 25, 21]}, "19, 25 nt are outside"),
    ({"srna_min_size": 22, "srna_max_size": 24, "srna_heatmap_sizes": [21]}, "(22..24)"),
    ({"srna_min_size": 25, "srna_max_size": 24}, "is above srna_max_size"),
    ({"srna_min_size": 0}, "positive integer"),
    ({"srna_max_size": "x"}, "positive integer"),
    ({"srna_heatmap_sizes": [True]}, "positive integer"),
    ({"srna_heatmap_sizes": [21.5]}, "positive integer"),
    ({"srna_heatmap_sizes": [21, 22, 21]}, "21 nt is listed twice"),
    ({"srna_heatmap_sizes": [21, "21"]}, "21 nt is listed twice"),
])
def test_refused(cfg, msg):
    base = {"srna_min_size": 21, "srna_max_size": 24, "srna_heatmap_sizes": [21]}
    with pytest.raises(ValueError, match=msg.replace("(", r"\(").replace(")", r"\)").replace(".", r"\.")):
        srna_size_settings({**base, **cfg})
