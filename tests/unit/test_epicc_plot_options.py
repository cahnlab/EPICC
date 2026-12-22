"""epicc --heatmap-colors / --heatmaps-scales: parsing, and how they reach
the config (heatmaps_scales through --config; heatmap_colors entry by entry
through the merged options file, so the options file's other entries stay)."""

import argparse
import importlib.util
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest
import yaml

_EPICC_SRC = Path(__file__).resolve().parents[2] / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_plot", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_plot", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_plot", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def _parse(*argv):
    p = argparse.ArgumentParser()
    epicc.add_plot_options(p)
    return p.parse_args(list(argv))


class TestParse:
    def test_maps_and_colour_lists(self):
        got = epicc._parse_heatmap_colors("H3K9me2=Reds, RNAseq=white:darkgreen,RAMPAGE=PuOr_r")
        assert got == {"H3K9me2": "Reds", "RNAseq": ["white", "darkgreen"], "RAMPAGE": "PuOr_r"}

    def test_hex_colours(self):
        assert epicc._parse_heatmap_colors("mCG=#ffffff:#ff0000") == \
            {"mCG": ["#ffffff", "#ff0000"]}

    @pytest.mark.parametrize("bad", ["H3K9me2", "=Reds", "H3K9me2=", "RNAseq=white::red", ","])
    def test_malformed(self, bad):
        with pytest.raises(argparse.ArgumentTypeError):
            epicc._parse_heatmap_colors(bad)

    def test_scales_choices(self):
        assert _parse("--heatmaps-scales", "shared").heatmaps_scales == "shared"
        with pytest.raises(SystemExit):
            _parse("--heatmaps-scales", "global")

    def test_unset_by_default(self):
        args = _parse()
        assert args.heatmap_colors is None and args.heatmaps_scales is None


class TestReachesTheConfig:
    def test_scales_go_through_config(self):
        args = _parse("--heatmaps-scales", "shared")
        assert "heatmaps_scales=shared" in epicc._collect_config_overrides(args)

    def test_colours_merge_entry_by_entry(self, tmp_path, monkeypatch):
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({
            "heatmaps_scales": "type",
            "plot_theme_overrides": {"base_size": 12,
                                     "heatmap_colors": {"mC": "Greens", "RNAseq": "viridis"}}}))
        monkeypatch.chdir(tmp_path)
        args = _parse("--heatmap-colors", "H3K9me2=Reds,RNAseq=white:darkgreen")
        args.options = str(opts)
        args.te_file = None
        merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
        assert merged["plot_theme_overrides"] == {
            "base_size": 12,
            "heatmap_colors": {"mC": "Greens", "RNAseq": ["white", "darkgreen"], "H3K9me2": "Reds"}}

    def test_colours_without_an_overrides_block(self, tmp_path, monkeypatch):
        opts = tmp_path / "opts.yaml"
        opts.write_text("plot_theme: default\nplot_theme_overrides:\n")
        monkeypatch.chdir(tmp_path)
        args = _parse("--heatmap-colors", "ChIP=Blues")
        args.options = str(opts)
        args.te_file = None
        merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
        assert merged["plot_theme_overrides"] == {"heatmap_colors": {"ChIP": "Blues"}}

    @pytest.mark.parametrize("parser", ["p_run", "p_val", "p_out"])
    def test_run_validate_and_output_take_them(self, parser):
        assert f"add_plot_options({parser})" in _EPICC_SRC.read_text()


class TestPlotOrder:
    """--plot-group-by / --sample-order / --mark-order set plot_order key by
    key through the merged options file."""

    def test_parse(self):
        assert epicc._parse_sample_order("sheet") == "sheet"
        assert epicc._parse_sample_order("genotype=WT:met1, tissue=leaf") == \
            {"genotype": ["WT", "met1"], "tissue": ["leaf"]}
        assert epicc._parse_mark_order("default") == "default"
        assert epicc._parse_mark_order("H3K9me2, ATAC,mC") == ["H3K9me2", "ATAC", "mC"]

    @pytest.mark.parametrize("bad", ["genotype", "genotype=", "genotype=WT::met1",
                                     "genotype=WT,genotype=met1", ","])
    def test_bad_sample_order(self, bad):
        with pytest.raises(argparse.ArgumentTypeError):
            epicc._parse_sample_order(bad)

    def test_bad_mark_order(self):
        with pytest.raises(argparse.ArgumentTypeError):
            epicc._parse_mark_order("ATAC,,mC")

    def test_group_by_choices(self):
        assert _parse("--plot-group-by", "sample").plot_group_by == "sample"
        with pytest.raises(SystemExit):
            _parse("--plot-group-by", "assay")

    def test_unset_by_default(self):
        args = _parse()
        assert args.plot_group_by is None and args.sample_order is None and args.mark_order is None

    def test_keys_merge_into_the_options_block(self, tmp_path, monkeypatch):
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({"plot_order": {
            "group_by": "mark", "samples": {"genotype": ["WT"]}, "marks": ["ATAC"]}}))
        monkeypatch.chdir(tmp_path)
        args = _parse("--plot-group-by", "sample", "--sample-order", "tissue=leaf:root")
        args.options = str(opts)
        args.te_file = None
        merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
        # A flag replaces its key whole; the key no flag names is kept.
        assert merged["plot_order"] == {"group_by": "sample", "samples": {"tissue": ["leaf", "root"]},
                                        "marks": ["ATAC"]}
