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
    "set-threads": {"map_srna": 8, "align_bismark": 12},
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
                "set-threads": {"align_bismark": 24}}
        m = epicc._merge_per_rule(BASE, user)
        assert m["set-resources"]["analyze_all_srna_samples_on_target_file"] == \
            {"mem_mb": 16000, "runtime": "4d", "slurm_partition": "nolimit"}
        assert m["set-resources"]["map_srna"] == BASE["set-resources"]["map_srna"]
        assert m["set-threads"] == {"map_srna": 8, "align_bismark": 24}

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


def test_every_cluster_rule_has_an_entry():
    """A rule sent to the cluster without one gets the site's defaults."""
    import re
    profile = yaml.safe_load((REPO / "profiles" / "default" / "config.yaml").read_text())
    missing = []
    for path in [REPO / "workflow" / "Snakefile", *(REPO / "workflow" / "rules").glob("*.smk")]:
        parts = re.split(r"^\s*(?:rule|checkpoint) (\w+):", path.read_text(), flags=re.M)
        for name, body in zip(parts[1::2], parts[2::2]):
            local = re.search(r"^\s*localrule:\s*True", body, re.M)
            missing += [f"{key}: {name}" for key in ("set-resources", "set-threads")
                        if not local and name not in profile[key]]
    assert missing == []


def test_run_validate_and_output_use_it():
    src = _EPICC_SRC.read_text()
    assert src.count('cmd += ["--workflow-profile", _workflow_profile_with_user_rules(workflow_profile, profile)]') == 2


class TestUnknownRules:
    """A per-rule entry naming no rule of the workflow stops the run, naming
    the profile file and the rules, for either profile."""

    def test_user_profile(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {
            "set-resources": {"map_srna": {"mem_mb": 77000},
                              "align_chipp": {"mem_mb": 9000}},
            "set-threads": ["trim_reeds_pe=8", "align_rna=8"]})
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), str(user))
        msg = str(exc.value)
        assert str(user / "config.yaml") in msg
        assert "align_chipp" in msg and "trim_reeds_pe" in msg and "map_srna" not in msg

    def test_workflow_profile(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", {**BASE, "set-threads": {"map_srnaa": 8}})
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), None)
        assert "map_srnaa" in str(exc.value)

    def test_known_rules_are_not_listed(self, tmp_path, monkeypatch, capsys):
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
    # STREME reads every region: large ATAC peak sets took about 7 h and could
    # hit the heavy tier's 8 h.
    assert res["find_motifs_in_file"] == {"mem_mb": 16000, "runtime": "24h"}
    # The mC tracks grow with the whole track, the DEG heatmap with the DEG
    # count squared.
    for rule in ("track_mc", "track_merged_mc"):
        assert res[rule] == {"mem_mb": 16000, "runtime": "8h"}, rule
    for rule in ("call_all_DEGs", "call_all_differential_srna_clusters"):
        assert res[rule] == {"mem_mb": 32000, "runtime": "8h"}, rule
