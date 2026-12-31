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
        # numbers as numbers (Snakemake stops on a text mem_mb), the rest as text
        assert m["set-resources"]["map_srna"] == {"mem_mb": 77000, "runtime": "2d"}
        assert m["set-threads"]["map_srna"] == 16

    @pytest.mark.parametrize("text,value", [("9000", 9000), ("1.5", 1.5), ("2d", "2d"), ("inf", "inf"),
                                            ("nan", "nan"), ("'--qos=x'", "'--qos=x'")])
    def test_list_values(self, text, value):
        assert epicc._list_value(text) == value

    @pytest.mark.parametrize("form", ["mem", "mem_mb", "mem_mib"])
    def test_user_memory_form_replaces_base_one(self, form):
        # profiles/default sets mem_mb; a user's mem beside it made Snakemake
        # stop with ResourceDuplicationError
        m = epicc._merge_per_rule(BASE, {"set-resources": [f"map_srna:{form}=20GB" if form == "mem"
                                                           else f"map_srna:{form}=20000"]})
        entry = m["set-resources"]["map_srna"]
        assert [k for k in entry if k.startswith("mem")] == [form]
        assert entry["runtime"] == "8h"

    def test_cli_memory_form_replaces_profile_one(self):
        # a --profile's mem_mb, then a command line's mem: the command line wins
        profile = {"set-resources": {"map_srna": {"mem_mb": 50000, "slurm_partition": "big"}}}
        user = epicc._merge_per_rule(profile, {"set-resources": ["map_srna:mem=20GB"]})
        assert user["set-resources"]["map_srna"] == {"slurm_partition": "big", "mem": "20GB"}
        m = epicc._merge_per_rule(BASE, user)
        assert m["set-resources"]["map_srna"] == {"runtime": "8h", "slurm_partition": "big", "mem": "20GB"}

    def test_snakemake_accepts_the_merge(self):
        resources = pytest.importorskip("snakemake.resources")
        assert set(epicc._SIZED_RESOURCES) == set(resources.SizedResources)
        m = epicc._merge_per_rule(BASE, {"set-resources": ["map_srna:mem=20GB", "map_srna:disk_mib=900"]})
        resources.Resources.from_mapping(m["set-resources"]["map_srna"])  # no ResourceDuplicationError

    def test_disk_forms_and_other_keys(self):
        base = {"set-resources": {"map_srna": {"mem_mb": 1, "disk_mb": 2, "runtime": "1h"}}}
        m = epicc._merge_per_rule(base, {"set-resources": {"map_srna": {"disk": "5GB"}}})
        assert m["set-resources"]["map_srna"] == {"mem_mb": 1, "runtime": "1h", "disk": "5GB"}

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
    assert src.count('per_rule, extra_args = _split_passthrough_per_rule(list(extra_args))') == 2
    # taken out only where a copy of the workflow profile takes them
    assert src.count('    if Path(workflow_profile).is_dir():\n'
                     '        # kept on Snakemake\'s command line otherwise, with no copy to merge into\n'
                     '        per_rule, extra_args = _split_passthrough_per_rule(list(extra_args))') == 2
    assert src.count('cmd += ["--workflow-profile", _workflow_profile_with_user_rules(workflow_profile, profile, per_rule)]') == 2
    # the --dag / --rulegraph render of validate too
    assert 'cmd += ["--workflow-profile", _workflow_profile_with_user_rules(workflow_profile, None, per_rule)]' in src


class TestPassthroughPerRule:
    """--set-resources / --set-threads after -- are merged into the workflow
    profile, over the --profile's entries. Left on Snakemake's command line,
    they replaced the workflow profile's whole block: every other rule lost
    its memory, and align_chip's sort planning failed on an unresolved mem_mb."""

    @pytest.mark.parametrize("tokens,entries,rest", [
        (["--set-resources", "a:mem_mb=1", "b:runtime=2", "-n"],
         {"set-resources": ["a:mem_mb=1", "b:runtime=2"]}, ["-n"]),
        (["--set-resources=a:mem_mb=1", "target.pdf"], {"set-resources": ["a:mem_mb=1"]}, ["target.pdf"]),
        (["-p", "--set-t", "a=3", "--set-resources", "a:runtime=60", "--forcerun", "x"],
         {"set-resources": ["a:runtime=60"], "set-threads": ["a=3"]}, ["-p", "--forcerun", "x"]),
        (["--set-resource-scopes", "mem_mb=global", "--set-scatter", "s=2"], {},
         ["--set-resource-scopes", "mem_mb=global", "--set-scatter", "s=2"]),
    ])
    def test_split(self, tokens, entries, rest):
        assert epicc._split_passthrough_per_rule(tokens) == (entries, rest)

    def test_merged_over_the_profile(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        user = _profile(tmp_path / "site", {"set-resources": {"map_srna": {"mem_mb": 77000, "runtime": "2d"}}})
        cli = {"set-resources": ["map_srna:runtime=12h"], "set-threads": ["align_bismark=4"]}
        out = epicc._workflow_profile_with_user_rules(str(wp), str(user), cli)
        merged = yaml.safe_load((Path(out) / "config.yaml").read_text())
        assert merged["set-resources"]["map_srna"] == {"mem_mb": 77000, "runtime": "12h"}
        # every other rule keeps the workflow profile's entries
        assert merged["set-resources"]["analyze_all_srna_samples_on_target_file"] == \
            BASE["set-resources"]["analyze_all_srna_samples_on_target_file"]
        assert merged["set-threads"] == {"map_srna": 8, "align_bismark": 4}

    def test_without_a_profile(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        out = epicc._workflow_profile_with_user_rules(str(wp), None, {"set-threads": ["map_srna=2"]})
        assert yaml.safe_load((Path(out) / "config.yaml").read_text())["set-threads"]["map_srna"] == 2

    def test_unknown_rule_on_the_command_line(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        wp = _profile(tmp_path / "default", BASE)
        with pytest.raises(SystemExit) as exc:
            epicc._workflow_profile_with_user_rules(str(wp), None, {"set-resources": ["align_chipp:mem_mb=1"]})
        assert "align_chipp" in str(exc.value) and "after --" in str(exc.value)
        assert "Check the command line" in str(exc.value)

    def test_not_left_for_snakemake(self, tmp_path, monkeypatch):
        """The command run/validate build carries no --set-resources of its own."""
        monkeypatch.chdir(REPO)
        args = epicc.build_parser().parse_args(
            ["validate", "--samples", str(REPO / "tests/integration/data/test_samples_ChIP.tsv"),
             "--options", str(REPO / "tests/integration/data/test_options_ChIP.yaml"), "--cores", "1"])
        cmd = epicc.build_snakemake_cmd(args, ["--set-resources", "trim_reads_pe:runtime=60"], dry_run=True)
        assert "--set-resources" not in cmd
        wp = Path(cmd[cmd.index("--workflow-profile") + 1])
        merged = yaml.safe_load((wp / "config.yaml").read_text())
        assert merged["set-resources"]["trim_reads_pe"]["runtime"] == 60
        assert "mem_mb" in merged["set-resources"]["trim_reads_pe"]

    def test_kept_without_a_workflow_profile_folder(self, tmp_path, monkeypatch):
        """With no workflow profile folder to copy, they stay for Snakemake."""
        monkeypatch.chdir(REPO)
        args = epicc.build_parser().parse_args(
            ["validate", "--samples", str(REPO / "tests/integration/data/test_samples_ChIP.tsv"),
             "--options", str(REPO / "tests/integration/data/test_options_ChIP.yaml"), "--cores", "1",
             "--workflow-profile", str(tmp_path / "no_such_profile")])
        cmd = epicc.build_snakemake_cmd(args, ["--set-threads", "align_chip=3"], dry_run=True)
        assert cmd[cmd.index("--set-threads") + 1] == "align_chip=3"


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
    (those of `sized` work out their memory themselves), and the
    download and light tiers keep the reservations measured for them, so a
    local run capped at a laptop's memory runs several at once. The mC tracks
    (heavy) and the DEG calls (single) stay off light: measured at scale,
    they grow with the whole track and with the DEG count squared."""
    cfg = yaml.safe_load((REPO / "profiles" / "default" / "config.yaml").read_text())
    res = cfg["set-resources"]
    sized = {"plotting_heatmap_on_targetfile", "make_STAR_indices", "align_rna", "align_bismark",
             "cache_mc_replicate_for_context", "calibrate_dmr_min_diff", "call_DMRs_for_pair_context",
             "make_bt2_indices", "make_chromap_index", "align_chip", "make_bismark_indices", "prepare_modbam",
             "make_bowtie1_indices", "make_bowtie1_indices_large", "map_srna"}
    for rule, r in res.items():
        assert "runtime" in r, rule
        if rule not in sized:
            assert isinstance(r.get("mem_mb"), int), rule
    for rule in sized:
        assert "mem_mb" not in res[rule], rule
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


class TestOneValueEntry:
    @pytest.mark.parametrize("value", [20000, "mem=20GB", ["mem_mb=1"]])
    def test_stops_with_a_message(self, tmp_path, value):
        cfg = {"set-resources": {"align_chip": value, "map_srna": {"mem_mb": 1}}}
        with pytest.raises(SystemExit) as e:
            epicc._refuse_unknown_rules(cfg, tmp_path / "config.yaml", {"align_chip", "map_srna"})
        msg = str(e.value)
        assert "align_chip" in msg and "config.yaml" in msg and "map_srna" not in msg.split("such as")[0]

    def test_empty_entry_is_fine(self, tmp_path):
        epicc._refuse_unknown_rules({"set-resources": {"align_chip": None}}, tmp_path / "c.yaml", {"align_chip"})
