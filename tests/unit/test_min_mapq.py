"""bt2_mapping_strategy.<name>.min_mapq: read and checked."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))

import pytest

from config_validation import min_mapq


def test_min_mapq():
    def read(value):
        return min_mapq({"bt2_mapping_strategy": {"s": {"min_mapq": value}}}, "s")
    assert [read(v) for v in (0, 10, "20", 255)] == [0, 10, 20, 255]
    for bad in (None, True, -1, 7.5, 256, "", "-q 10", [10]):
        with pytest.raises(ValueError, match=r"bt2_mapping_strategy\.s\.min_mapq"):
            read(bad)
