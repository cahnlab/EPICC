"""Per-rule resources and threads from --profile reach the run (#131).

Snakemake takes an option set in both --profile and --workflow-profile from
the workflow profile, whole. epicc always passes profiles/default as the
workflow profile, and it sets resources and threads for every rule, so a
user profile's `set-resources:` / `set-threads:` were dropped. epicc now
merges them into a copy of the workflow profile, rule by rule and key by key.
"""

import importlib.util
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
_EPICC_SRC = REPO / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_profiles", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_profiles", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_profiles", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()

BASE = {
    "set-resources": {"map_srna": {"mem_mb": 32000, "runtime": "8h"},
                      "analyze_all_srna_samples_on_target_file": {"mem_mb": 16000, "runtime": "24h"}},
    "set-threads": {"map_srna": 8, "bismark_map_pe": 12},
    "retries": 0,
}


def _profile(d, cfg, name="config.yaml"):
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(yaml.safe_dump(cfg))
    return d


class TestProfileConfigPath:
    def test_directory(self, tmp_path):
        d = _profile(tmp_path / "extreme", {"cores": 4})
        assert epicc._profile_config_path(str(d)) == d / "config.yaml"

    def test_v8_config_first(self, tmp_path):
        d = _profile(tmp_path / "p", {"cores": 4})
        _profile(d, {"cores": 8}, "config.v8+.yaml")
        assert epicc._profile_config_path(str(d)).name == "config.v8+.yaml"

    def test_name_under_xdg(self, tmp_path, monkeypatch):
        monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
        monkeypatch.chdir(tmp_path)
        d = _profile(tmp_path / "xdg" / "snakemake" / "mycluster", {"cores": 4})
        assert epicc._profile_config_path("mycluster") == d / "config.yaml"

    def test_missing(self, tmp_path, monkeypatch):
        monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
        monkeypatch.chdir(tmp_path)
        assert epicc._profile_config_path("nope") is None


class TestMerge:
    def test_user_keys_win_others_stay(self):
        user = {"set-resources": {"analyze_all_srna_samples_on_target_file":
                                  {"runtime": "4d", "slurm_partition": "nolimit"}},
                "set-threads": {"bismark_map_pe": 24}}
        m = epicc._merge_per_rule(BASE, user)
        assert m["set-resources"]["analyze_all_srna_samples_on_target_file"] == \
            {"mem_mb": 16000, "runtime": "4d", "slurm_partition": "nolimit"}
        assert m["set-resources"]["map_srna"] == BASE["set-resources"]["map_srna"]
        assert m["set-threads"] == {"map_srna": 8, "bismark_map_pe": 24}

    def test_new_rule_is_added(self):
        m = epicc._merge_per_rule(BASE, {"set-resources": {"some_rule": {"mem_mb": 1}}})
        assert m["set-resources"]["some_rule"] == {"mem_mb": 1}

    def test_list_form(self):
        user = {"set-resources": ["map_srna:mem_mb=77000", "map_srna:runtime=2d"],
                "set-threads": ["map_srna=16"]}
        m = epicc._merge_per_rule(BASE, user)
        assert m["set-resources"]["map_srna"] == {"mem_mb": "77000", "runtime": "2d"}
        assert m["set-threads"]["map_srna"] == "16"

    def test_base_untouched(self):
        before = yaml.safe_dump(BASE)
        epicc._merge_per_rule(BASE, {"set-resources": {"map_srna": {"mem_mb": 1}}})
        assert yaml.safe_dump(BASE) == before


class TestWorkflowProfile:
    def test_merged_copy_when_profile_sets_rules(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "extreme", {
            "executor": "slurm",
            "set-resources": {"map_srna": {"mem_mb": 77000}}})
        out = epicc._workflow_profile_with_user_rules(str(wp), str(user))
        assert out != str(wp)
        assert Path(out).parent == (tmp_path / ".snakemake" / "epicc").resolve()
        merged = yaml.safe_load((Path(out) / "config.yaml").read_text())
        assert merged["set-resources"]["map_srna"] == {"mem_mb": 77000, "runtime": "8h"}
        assert merged["retries"] == 0               # the workflow profile's other keys stay
        assert "executor" not in merged             # the user profile's go on via --profile

    def test_renamed_rule_stops_the_run(self, tmp_path, monkeypatch):
        # STAR_map_pe's work is align_rna's since the sample cache; an entry
        # for it would apply to nothing, so it stops the run, naming align_rna.
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {
            "set-resources": {"STAR_map_pe": {"mem_mb": 64000},
                              "map_srna": {"mem_mb": 77000}},
            "set-threads": {"filter_bam_pe": 16}})
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), str(user))
        msg = str(exc.value)
        assert "rules that no longer exist" in msg
        assert "  STAR_map_pe: now align_rna" in msg
        assert "  filter_bam_pe: now align_chip" in msg
        assert "map_srna" not in msg
        assert not (tmp_path / ".snakemake" / "epicc").exists()

    def test_renamed_rules_are_gone(self):
        rules = {line.split()[1].rstrip(":")
                 for f in (REPO / "workflow" / "rules").glob("*.smk")
                 for line in f.read_text().splitlines()
                 if line.startswith(("rule ", "checkpoint "))}
        assert not set(epicc.RENAMED_RULES) & rules
        new = {n for v in epicc.RENAMED_RULES.values()
               for n in ((v,) if isinstance(v, str) else v)}
        assert new <= rules

    def test_removed_track_rule_stops_the_run(self, tmp_path, monkeypatch):
        # make_mc_bigwig_files split into track_mc (replicates, in the sample
        # cache) and track_merged_mc; an entry for it would tune neither
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {
            "set-resources": {"make_mc_bigwig_files": {"runtime": "12h"},
                              "map_srna": {"mem_mb": 77000}},
            "set-threads": ["make_coverage_atac=8"]})
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), str(user))
        msg = str(exc.value)
        assert "rules that no longer exist" in msg
        assert "make_mc_bigwig_files: now track_mc (replicate tracks); track_merged_mc (merged tracks)" in msg
        assert "make_coverage_atac: now track_coverage (replicate coverage); track_merged_atac" in msg
        assert "map_srna" not in msg
        assert not (tmp_path / ".snakemake" / "epicc").exists()

    def test_removed_track_rules_are_gone(self):
        rules = {line.split()[1].rstrip(":")
                 for f in (REPO / "workflow" / "rules").glob("*.smk")
                 for line in f.read_text().splitlines()
                 if line.startswith(("rule ", "checkpoint "))}
        assert not set(epicc.REMOVED_TRACK_RULES) & rules
        assert {n for v in epicc.REMOVED_TRACK_RULES.values() for n, _ in v} <= rules

    def test_rule_with_several_successors_names_them_all(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {
            "set-resources": {"run_fastqc": {"mem_mb": 4000},
                              "dispatch_srna_fastq": {"mem_mb": 1000}}})
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), str(user))
        msg = str(exc.value)
        assert "run_fastqc: now fastqc_raw, fastqc_trimmed and fastqc_srna_reads" in msg
        assert "dispatch_srna_fastq: nothing replaces it; remove the entry" in msg
        assert "Rename each entry that has a successor" in msg

    def test_rule_with_no_successor_asks_for_no_rename(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {
            "set-resources": {"dispatch_srna_fastq": {"mem_mb": 1000}}})
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), str(user))
        msg = str(exc.value)
        assert "dispatch_srna_fastq: nothing replaces it; remove the entry" in msg
        assert "Rename" not in msg

    @pytest.mark.parametrize("user_cfg", [{"executor": "slurm"}, {"set-resources": {}}, None])
    def test_unchanged_without_user_rules(self, tmp_path, monkeypatch, user_cfg):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        profile = str(_profile(tmp_path / "p", user_cfg)) if user_cfg is not None else None
        assert epicc._workflow_profile_with_user_rules(str(wp), profile) == str(wp)

    def test_unknown_profile_is_left_to_snakemake(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
        wp = _profile(tmp_path / "default", BASE)
        assert epicc._workflow_profile_with_user_rules(str(wp), "nope") == str(wp)

    def test_stale_copies_are_pruned(self, tmp_path):
        import os
        merged = tmp_path / ".snakemake" / "epicc"
        old = merged / "epicc_wprofile_old"
        old.mkdir(parents=True)
        (old / "config.yaml").write_text("{}")
        os.utime(old, (0, 0))
        epicc._prune_stale_merged_configs(merged)
        assert not old.exists()


def test_run_validate_and_output_use_it():
    src = _EPICC_SRC.read_text()
    assert src.count('cmd += ["--workflow-profile", _workflow_profile_with_user_rules(workflow_profile, profile)]') == 2


class TestUnknownRules:
    """A per-rule entry naming no rule of the workflow (a typo) is ignored by
    Snakemake without a word; epicc names it, for either profile."""

    def test_user_profile_typo_is_named(self, tmp_path, monkeypatch, capsys):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {
            "set-resources": {"map_srna": {"mem_mb": 77000},
                              "align_chipp": {"mem_mb": 9000}},
            "set-threads": ["trim_reeds_pe=8", "align_rna=8"]})
        out = epicc._workflow_profile_with_user_rules(str(wp), str(user))
        assert out != str(wp)  # the run goes on, the entries still merged
        err = capsys.readouterr().err
        line = next(l for l in err.splitlines() if "does not have" in l)
        assert str(user / "config.yaml") in line
        assert line.endswith(": align_chipp, trim_reeds_pe")

    def test_workflow_profile_typo_is_named(self, tmp_path, monkeypatch, capsys):
        # no --profile at all: the workflow profile is checked too
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", {**BASE, "set-threads": {"map_srnaa": 8}})
        assert epicc._workflow_profile_with_user_rules(str(wp), None) == str(wp)
        err = capsys.readouterr().err
        assert "does not have" in err and err.rstrip().endswith(": map_srnaa")

    def test_known_and_renamed_rules_are_not_listed(self, tmp_path, monkeypatch, capsys):
        # BASE names bismark_map_pe, a rule the sample cache renamed: it is
        # refused in a user profile, never reported as unknown
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        epicc._workflow_profile_with_user_rules(str(wp), None)
        assert "does not have" not in capsys.readouterr().err

    def test_indented_rules_are_found(self):
        # rules defined inside an if block (mC.smk's DMR rules) are rules too
        names = epicc._workflow_rule_names(REPO)
        assert {"call_DMRs_for_pair_context", "cache_mc_replicate_for_context",
                "align_chip", "resolve_jaspar_group"} <= names

    def test_shipped_profiles_name_only_rules(self):
        names = epicc._workflow_rule_names(REPO)
        for cfg_path in sorted((REPO / "profiles").glob("*/config.yaml")):
            cfg = yaml.safe_load(cfg_path.read_text()) or {}
            named = (set(epicc._per_rule_entries(cfg.get("set-resources"), "set-resources"))
                     | set(epicc._per_rule_entries(cfg.get("set-threads"), "set-threads")))
            assert named <= names, f"{cfg_path}: {sorted(named - names)}"


def test_shipped_workflow_profile_reservations():
    """Every rule of profiles/default gets memory and a runtime from its tier
    (plotting_heatmap_on_targetfile sizes its memory itself), and the
    download and light tiers keep the reservations measured for them, so a
    local run capped at a laptop's memory runs several at once. The mC tracks
    (heavy) and the DEG calls (single) stay off light: measured at scale,
    they grow with the whole track and with the DEG count squared."""
    cfg = yaml.safe_load((REPO / "profiles" / "default" / "config.yaml").read_text())
    res = cfg["set-resources"]
    for rule, r in res.items():
        assert "runtime" in r, rule
        if rule != "plotting_heatmap_on_targetfile":
            assert isinstance(r.get("mem_mb"), int), rule
    assert "mem_mb" not in res["plotting_heatmap_on_targetfile"]
    for rule in ("fetch_reads_pe", "fetch_reads_se", "fetch_aligned_input"):
        assert res[rule] == {"mem_mb": 4000, "runtime": "12h"}, rule
    for rule in ("fastqc_raw", "fastqc_trimmed", "fastqc_srna_reads", "trim_reads_pe",
                 "trim_reads_se", "gather_gene_expression_rpkm"):
        assert res[rule] == {"mem_mb": 4000, "runtime": "8h"}, rule
    # grow with the data, measured at scale (PR #190 review): the mC tracks
    # with the whole track, the DEG heatmap with the DEG count squared
    for rule in ("track_mc", "track_merged_mc"):
        assert res[rule] == {"mem_mb": 16000, "runtime": "8h"}, rule
    for rule in ("call_all_DEGs", "call_all_differential_srna_clusters"):
        assert res[rule] == {"mem_mb": 32000, "runtime": "8h"}, rule


def test_unknown_rules_warned_once_per_profile(tmp_path, monkeypatch, capsys):
    # validate builds a snakemake call for the dry-run and another for
    # --build-envs: the same profile is reported once
    monkeypatch.chdir(tmp_path)
    wp = _profile(tmp_path / "default", {**BASE, "set-threads": {"map_srnaa": 8}})
    epicc._workflow_profile_with_user_rules(str(wp), None)
    epicc._workflow_profile_with_user_rules(str(wp), None)
    assert capsys.readouterr().err.count("does not have") == 1
