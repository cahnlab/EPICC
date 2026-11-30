"""plot_heatmaps / plot_profiles (#130): which heatmaps and metaplots a full
run draws, by matrix kind; [] draws none, and the matrices behind them are
only computed for what is drawn."""

import argparse
import importlib.util
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from config_validation import MATRIX_KINDS, plot_matrix_kinds  # noqa: E402


class TestSetting:
    @pytest.mark.parametrize("key", ["plot_heatmaps", "plot_profiles"])
    def test_missing_or_null_draws_all(self, key):
        assert plot_matrix_kinds({}, key) == list(MATRIX_KINDS)
        assert plot_matrix_kinds({key: None}, key) == list(MATRIX_KINDS)

    def test_empty_draws_none(self):
        assert plot_matrix_kinds({"plot_heatmaps": []}, "plot_heatmaps") == []

    def test_subset_in_pipeline_order(self):
        assert plot_matrix_kinds({"plot_profiles": ["tes", "regions"]}, "plot_profiles") == \
            ["regions", "tes"]

    @pytest.mark.parametrize("value,msg", [
        ("regions", "must be a list"),
        (True, "must be a list"),
        (["genes"], "unknown matrix kind"),
        (["TSS"], "unknown matrix kind"),
    ])
    def test_rejects(self, value, msg):
        with pytest.raises(ValueError, match=msg):
            plot_matrix_kinds({"plot_heatmaps": value}, "plot_heatmaps")

    def test_shipped_options_draw_everything(self):
        cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        assert plot_matrix_kinds(cfg, "plot_heatmaps") == list(MATRIX_KINDS)
        assert plot_matrix_kinds(cfg, "plot_profiles") == list(MATRIX_KINDS)

    def test_final_targets_use_them(self):
        smk = (REPO / "workflow" / "rules" / "combined_analysis.smk").read_text()
        fn = smk[smk.index("def define_final_combined_output"):]
        fn = fn[:fn.index("\ndef ", 1)]
        assert "for mp in PLOT_HEATMAPS:" in fn and "for mp in PLOT_PROFILES:" in fn
        assert 'for mp in ("regions", "tss", "tes")' not in fn
        snakefile = (REPO / "workflow" / "Snakefile").read_text()
        assert 'PLOT_HEATMAPS = plot_matrix_kinds(config, "plot_heatmaps")' in snakefile
        assert 'PLOT_PROFILES = plot_matrix_kinds(config, "plot_profiles")' in snakefile

    def test_cli_and_builder_kinds_match(self):
        epicc_src = (REPO / "epicc").read_text()
        assert 'VALID_OUTPUT_MATRICES = ("regions", "tss", "tes")' in epicc_src
        assert tuple(MATRIX_KINDS) == ("regions", "tss", "tes")


_EPICC_SRC = REPO / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_toggles", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_toggles", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_toggles", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def _parse(*argv):
    p = argparse.ArgumentParser()
    epicc.add_analysis_options(p)
    return p.parse_args(list(argv))


class TestCli:
    @pytest.mark.parametrize("arg,want", [
        ("all", ["regions", "tss", "tes"]), ("none", []), ("NONE", []),
        ("tes,regions", ["regions", "tes"]), ("tss", ["tss"]),
    ])
    def test_parse(self, arg, want):
        assert _parse("--heatmaps", arg).plot_heatmaps == want

    @pytest.mark.parametrize("arg", ["genes", "tss,", "", "tss,genes"])
    def test_rejects(self, arg):
        with pytest.raises(SystemExit):
            _parse("--profiles", arg)

    def test_unset_by_default(self):
        args = _parse()
        assert args.plot_heatmaps is None and args.plot_profiles is None

    def test_written_to_the_merged_options(self, tmp_path, monkeypatch):
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({"plot_heatmaps": ["regions", "tss", "tes"],
                                        "plot_profiles": ["tss"], "te_analysis": True}))
        monkeypatch.chdir(tmp_path)
        args = _parse("--heatmaps", "none")
        args.options = str(opts)
        args.te_file = None
        merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
        assert merged["plot_heatmaps"] == []
        assert merged["plot_profiles"] == ["tss"]
        assert merged["te_analysis"] is True
