"""plot_colours.py: replicate shades of one hue per sample (plot_allreps)."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))

from plot_colours import TAB10, delta_e, replicate_shades  # noqa: E402


def _samples(n, r):
    return [(f"s{i}", [f"rep{k + 1}" for k in range(r)]) for i in range(n)]


@pytest.mark.parametrize("n,r", [(1, 2), (2, 2), (3, 3), (6, 3), (10, 2), (10, 3), (5, 5)])
def test_shades_stay_nearer_their_own_sample(n, r):
    got = replicate_shades(_samples(n, r))
    assert got is not None
    for i in range(n):
        own = [got[(f"s{i}", f"rep{k + 1}")] for k in range(r)]
        assert own[0] == TAB10[i]
        assert len(set(own)) == r
        others = [c for (s, _), c in got.items() if s != f"s{i}"]
        for c in own[1:]:
            assert all(delta_e(c, o) > delta_e(c, own[0]) for o in others)


def test_more_samples_than_hues():
    assert replicate_shades(_samples(11, 2)) is None


def test_one_replicate_is_the_hue():
    got = replicate_shades([("a", ["rep1"]), ("b", ["rep1", "rep2"])])
    assert got[("a", "rep1")] == TAB10[0] and got[("b", "rep1")] == TAB10[1]


def test_delta_e():
    assert delta_e("#000000", "#000000") == 0
    assert delta_e("#000000", "#ffffff") == pytest.approx(100, abs=0.5)
