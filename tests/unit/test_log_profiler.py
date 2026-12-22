"""The log profiler (dev/profile_snakemake_log.py, `epicc perf`): every rule
that does work has a phase."""

import importlib.util
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

_spec = importlib.util.spec_from_file_location("profile_snakemake_log", REPO / "dev" / "profile_snakemake_log.py")
profiler = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(profiler)


def test_every_rule_has_a_phase():
    """All but the rules that only gather targets, or touch a file once a data
    type or the run is done."""
    rules = set()
    for path in (REPO / "workflow" / "Snakefile", *(REPO / "workflow" / "rules").glob("*.smk")):
        rules |= set(re.findall(r"^\s*(?:rule|checkpoint) (\w+):", path.read_text(), re.M))
    assert len(rules) > 100
    other = {r for r in rules if profiler._rule_to_phase(r) == "Other"}
    assert other == {"all", "all_atac", "all_chip", "all_combined", "all_mc", "all_rna", "all_srna",
                     "combined_analysis", "map_only"}


def test_phases_have_a_colour():
    assert set(profiler.PHASE_MAP.values()) | {"Other"} == set(profiler.PHASE_PALETTE)
