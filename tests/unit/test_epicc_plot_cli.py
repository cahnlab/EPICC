"""epicc's plot options: --heatmap-, --profile- and --browser-plot-range (output only), --[no-]heatmap-profile, and
several --input-file BED files as region groups of one heatmap/metaplot."""

import argparse
import importlib.machinery
import importlib.util
import types
from pathlib import Path

import pytest
import yaml

_REPO = Path(__file__).resolve().parents[2]
_loader = importlib.machinery.SourceFileLoader("epicc_plot_cli", str(_REPO / "epicc"))
_spec = importlib.util.spec_from_loader("epicc_plot_cli", _loader)
epicc = importlib.util.module_from_spec(_spec)
_loader.exec_module(epicc)

DATA = _REPO / "tests" / "integration" / "data"


class TestParsePlotRanges:
    def test_values(self):
        assert epicc._parse_plot_ranges("ATAC=0:1, RNA=-5:50,H3K9me2=0.5:2.5") == {
            "ATAC": [0.0, 1.0], "RNA": [-5.0, 50.0], "H3K9me2": [0.5, 2.5]}

    @pytest.mark.parametrize("bad", ["ATAC", "ATAC=1", "ATAC=a:b", "=0:1", "ATAC=2:1",
                                     "ATAC=1:1", ",", "ATAC=0:inf", "ATAC=-inf:1",
                                     "ATAC=nan:1", "ATAC=0:1,ATAC=0:2"])
    def test_bad(self, bad):
        with pytest.raises(argparse.ArgumentTypeError):
            epicc._parse_plot_ranges(bad)

    @pytest.mark.parametrize("flag", ["--heatmap-plot-range", "--profile-plot-range",
                                      "--browser-plot-range"])
    def test_only_on_output(self, flag):
        p = epicc.build_parser()
        with pytest.raises(SystemExit):
            p.parse_args(["run", flag, "ATAC=0:1"])
        args = p.parse_args(["output", "--plot-type", "heatmap", "--input-file", "/a.bed",
                             flag, "ATAC=0:1"])
        assert getattr(args, flag.lstrip("-").replace("-", "_")) == {"ATAC": [0.0, 1.0]}

    def test_repeated_flags_add_up(self):
        args = epicc.build_parser().parse_args(
            ["output", "--plot-type", "metaplot", "--input-file", "/a.bed",
             "--profile-plot-range", "ATAC=0:1", "--profile-plot-range", "RNA=0:5"])
        assert args.profile_plot_range == {"ATAC": [0.0, 1.0], "RNA": [0.0, 5.0]}
        with pytest.raises(SystemExit):
            epicc.build_parser().parse_args(
                ["output", "--plot-type", "metaplot", "--input-file", "/a.bed",
                 "--profile-plot-range", "ATAC=0:1", "--profile-plot-range", "ATAC=0:2"])

    def test_generic_flag_is_gone(self):
        with pytest.raises(SystemExit):
            epicc.build_parser().parse_args(["output", "--plot-type", "heatmap", "--input-file",
                                             "/a.bed", "--plot-range", "ATAC=0:1"])


@pytest.mark.parametrize("cmd", ["run", "validate", "output"])
def test_heatmap_profile_flag(cmd):
    extra = ["--plot-type", "heatmap", "--input-file", "/a.bed"] if cmd == "output" else []
    p = epicc.build_parser()
    assert p.parse_args([cmd, *extra]).heatmap_profile is None
    args = p.parse_args([cmd, *extra, "--no-heatmap-profile"])
    assert args.heatmap_profile is False
    nested = dict(epicc._collect_nested_overrides(args))
    assert nested[("plot_theme_overrides", "heatmap_profile")] is False


class TestRefusePlotRanges:
    def test_run_refuses_an_options_file_key(self, tmp_path):
        opts = tmp_path / "o.yaml"
        opts.write_text("plot_ranges:\n  ATAC: [0, 1]\n")
        with pytest.raises(SystemExit, match="--heatmap-plot-range"):
            epicc._refuse_plot_ranges(types.SimpleNamespace(options=str(opts)))

    def test_without_the_key(self, tmp_path):
        opts = tmp_path / "o.yaml"
        opts.write_text("analysis_name: x\n")
        epicc._refuse_plot_ranges(types.SimpleNamespace(options=str(opts)))


class TestOutput:
    def _run(self, tmp_path, monkeypatch, plot_type, files, *extra):
        argv = ["output", "--plot-type", plot_type, "--input-file", ",".join(map(str, files)),
                "--ref-genome", "Spombe", "--env", "ChIP",
                "--samples", str(DATA / "test_samples_pombe.tsv"),
                "--options", str(DATA / "test_options_pombe.yaml"), "--cores", "1", *extra]
        args = epicc.build_parser().parse_args(argv)
        seen = {}

        def fake_run(cmd, *a, **k):
            seen["cmd"] = cmd
            i = cmd.index("--configfile")
            seen["config"] = yaml.safe_load(Path(cmd[i + 1]).read_text())
            return types.SimpleNamespace(returncode=0)

        monkeypatch.setattr(epicc.subprocess, "run", fake_run)
        monkeypatch.chdir(tmp_path)
        assert epicc.cmd_output(args, []) == 0
        return seen

    def _beds(self, tmp_path, *names, track=True):
        out = []
        for n in names:
            f = tmp_path / n
            f.write_text(("track name=x\n" if track else "")
                         + "#comment\nI\t100\t200\tr\t0\t+\n")
            out.append(f)
        return out

    def test_several_files_are_region_groups(self, tmp_path, monkeypatch):
        a, b = self._beds(tmp_path, "up.bed", "down.bed.gz.bed")
        seen = self._run(tmp_path, monkeypatch, "heatmap", [a, b])
        assert seen["config"]["heatmap_target_file"] == [str(a), str(b)]
        config_vals = seen["cmd"][seen["cmd"].index("--config") + 1:seen["cmd"].index("--")]
        assert not any(v.startswith("heatmap_target_file=") for v in config_vals)
        assert "heatmap_target_file_label=up_down" in config_vals
        assert "Heatmap__regions__ChIP__" in seen["cmd"][-1]
        assert seen["cmd"][-1].endswith("__Spombe__up_down.pdf")

    def test_one_file_stays_a_config_value(self, tmp_path, monkeypatch):
        (a,) = self._beds(tmp_path, "up.bed")
        seen = self._run(tmp_path, monkeypatch, "metaplot", [a])
        assert f"heatmap_target_file={a}" in seen["cmd"]

    def test_same_name_twice_refused(self, tmp_path, monkeypatch):
        (tmp_path / "x").mkdir()
        a = self._beds(tmp_path, "g.bed")[0]
        b = self._beds(tmp_path / "x", "g.bed")[0]
        with pytest.raises(SystemExit, match="share a name.*--region-labels"):
            self._run(tmp_path, monkeypatch, "heatmap", [a, b])
        seen = self._run(tmp_path, monkeypatch, "heatmap", [a, b], "--region-labels", "G1,G2")
        assert seen["config"]["heatmap_target_labels"] == ["G1", "G2"]

    def test_names_as_the_pipeline_gives_them(self, tmp_path, monkeypatch):
        a, b = self._beds(tmp_path, "rep.1.bed", "rep.2.bed")
        seen = self._run(tmp_path, monkeypatch, "metaplot", [a, b])
        assert seen["cmd"][-1].endswith("__Spombe__rep.1_rep.2.pdf")
        # no labels given: an options-file heatmap_target_labels is cleared
        assert seen["config"]["heatmap_target_labels"] == []

    def test_region_labels(self, tmp_path, monkeypatch):
        (a,) = self._beds(tmp_path, "up.bed")
        seen = self._run(tmp_path, monkeypatch, "heatmap", [a], "--region-labels", "Up genes")
        assert seen["config"]["heatmap_target_labels"] == ["Up genes"]
        with pytest.raises(SystemExit, match="2 region label"):
            self._run(tmp_path, monkeypatch, "heatmap", [a], "--region-labels", "A,B")
        with pytest.raises(SystemExit, match="--region-labels applies to"):
            self._run(tmp_path, monkeypatch, "browser", [a], "--region-labels", "A")

    def test_plot_label_of_one_file_is_its_region_label(self, tmp_path, monkeypatch):
        # it passed epicc and failed in snakemake's input function (Evan, #167)
        (a,) = self._beds(tmp_path, "up.bed")
        with pytest.raises(SystemExit, match="--plot-label names the region group.*comma"):
            self._run(tmp_path, monkeypatch, "heatmap", [a], "--plot-label", "up,down")
        # with --region-labels the plot label only names the file
        seen = self._run(tmp_path, monkeypatch, "heatmap", [a], "--plot-label", "up_x",
                         "--region-labels", "Up genes")
        assert seen["config"]["heatmap_target_labels"] == ["Up genes"]

    def test_repeated_region_labels_ask_for_other_labels(self, tmp_path, monkeypatch):
        a, b = self._beds(tmp_path, "a.bed", "b.bed")
        with pytest.raises(SystemExit, match="Give each group its own label"):
            self._run(tmp_path, monkeypatch, "heatmap", [a, b], "--region-labels", "X,X")

    def test_nostrand_clash_refused(self, tmp_path, monkeypatch):
        a, b = self._beds(tmp_path, "genes.bed", "genes_nostrand.bed")
        with pytest.raises(SystemExit, match="strandless regions"):
            self._run(tmp_path, monkeypatch, "heatmap", [a, b])

    def test_several_files_only_for_heatmap_and_metaplot(self, tmp_path, monkeypatch):
        a, b = self._beds(tmp_path, "a.bed", "b.bed")
        with pytest.raises(SystemExit, match="takes one --input-file"):
            self._run(tmp_path, monkeypatch, "browser", [a, b])

    def test_heatmap_takes_heatmap_and_profile_ranges(self, tmp_path, monkeypatch):
        (a,) = self._beds(tmp_path, "up.bed")
        seen = self._run(tmp_path, monkeypatch, "heatmap", [a], "--heatmap-plot-range",
                         "ChIP=0:2", "--profile-plot-range", "ChIP=-1:1")
        assert seen["config"]["plot_ranges"] == {"heatmap": {"ChIP": [0.0, 2.0]},
                                                 "profile": {"ChIP": [-1.0, 1.0]}}

    @pytest.mark.parametrize("plot_type,flag", [
        ("metaplot", "--heatmap-plot-range"), ("browser", "--profile-plot-range"),
        ("heatmap", "--browser-plot-range"), ("metaplot", "--browser-plot-range")])
    def test_a_range_flag_only_for_its_plots(self, tmp_path, monkeypatch, plot_type, flag):
        (a,) = self._beds(tmp_path, "up.bed")
        with pytest.raises(SystemExit, match=f"{flag} applies to"):
            self._run(tmp_path, monkeypatch, plot_type, [a], flag, "ChIP=0:2")

    def test_browser_range(self, tmp_path, monkeypatch):
        (a,) = self._beds(tmp_path, "loci.bed", track=False)
        seen = self._run(tmp_path, monkeypatch, "browser", [a], "--browser-plot-range", "ATAC=0:3")
        assert seen["config"]["plot_ranges"] == {"browser": {"ATAC": [0.0, 3.0]}}

    def test_track_lines_pass_the_heatmap_check_only(self, tmp_path, monkeypatch):
        (a,) = self._beds(tmp_path, "t.bed")
        epicc.validate_output_input(str(a), "bed", track_lines=True)
        # the browser rules read the file as it is
        with pytest.raises(SystemExit, match="doesn't look like BED"):
            self._run(tmp_path, monkeypatch, "browser", [a])
