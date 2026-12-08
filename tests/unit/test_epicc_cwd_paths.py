"""Relative CLI paths resolve against the directory epicc was typed in (#157).

In clone mode every subcommand does os.chdir(repo) before reading its
arguments, so a relative --options, --samples, --output-dir or --genome-dir
used to be read against the repository. The parser now makes them absolute
against the caller's directory; the default --options (the repo's own file)
and paths inside the options file stay repo-relative.
"""

import importlib.util
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
_EPICC_SRC = _REPO_ROOT / "epicc"


def _load_epicc():
    from importlib.machinery import SourceFileLoader
    loader = SourceFileLoader("epicc_cli", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def _parse(monkeypatch, cwd, argv):
    monkeypatch.chdir(cwd)
    return epicc.build_parser().parse_args(argv)


PATH_FLAGS = {
    "run": ["--options", "--samples", "--output-dir", "--genome-dir"],
    "validate": ["--options", "--samples", "--output-dir", "--genome-dir"],
    "output": ["--options", "--samples", "--output-dir", "--genome-dir"],
    "register": ["--options", "--samples", "--output-dir"],
    "cache": ["--options", "--output-dir"],
    "clean": ["--options", "--output-dir"],
}


def _dest(flag):
    return flag.lstrip("-").replace("-", "_")


def _required(cmd):
    # `output` needs a plot type and an input file to parse, `cache` an action.
    return {"output": ["--plot-type", "browser", "--input-file", "/r.bed"],
            "cache": ["status"]}.get(cmd, [])


class TestRelativeFlagsAreMadeAbsolute:
    @pytest.mark.parametrize("cmd,flag", [
        (cmd, flag) for cmd, flags in PATH_FLAGS.items() for flag in flags])
    def test_against_the_callers_directory(self, monkeypatch, tmp_path, cmd, flag):
        args = _parse(monkeypatch, tmp_path,
                      [cmd, *_required(cmd), flag, "sub/thing"])
        assert getattr(args, _dest(flag)) == str(tmp_path / "sub" / "thing")

    @pytest.mark.parametrize("cmd", sorted(PATH_FLAGS))
    def test_default_options_stays_the_repo_file(self, monkeypatch, tmp_path, cmd):
        args = _parse(monkeypatch, tmp_path, [cmd, *_required(cmd)])
        assert args.options == epicc.DEFAULT_OPTIONS

    def test_absolute_path_unchanged(self, monkeypatch, tmp_path):
        target = tmp_path / "abs" / "samples.tsv"
        args = _parse(monkeypatch, tmp_path / "..",
                      ["run", "--samples", str(target)])
        assert args.samples == str(target)

    def test_home_is_expanded(self, monkeypatch, tmp_path):
        monkeypatch.setenv("HOME", str(tmp_path / "home"))
        args = _parse(monkeypatch, tmp_path, ["run", "--samples", "~/s.tsv"])
        assert args.samples == str(tmp_path / "home" / "s.tsv")

    def test_symlinks_stay_as_spelled(self, monkeypatch, tmp_path):
        (tmp_path / "real").mkdir()
        (tmp_path / "link").symlink_to(tmp_path / "real")
        args = _parse(monkeypatch, tmp_path, ["run", "--output-dir", "link/out"])
        assert args.output_dir == str(tmp_path / "link" / "out")

    def test_url_samples_untouched(self, monkeypatch, tmp_path):
        url = "https://example.org/samples.tsv"
        args = _parse(monkeypatch, tmp_path, ["run", "--samples", url])
        assert args.samples == url

    def test_output_background(self, monkeypatch, tmp_path):
        argv = ["output", "--plot-type", "go", "--input-file", "/genes.txt"]
        args = _parse(monkeypatch, tmp_path, argv + ["--background", "lists/genes.txt"])
        assert args.background == str(tmp_path / "lists" / "genes.txt")

    def test_output_input_file(self, monkeypatch, tmp_path):
        # A list: heatmap and metaplot take several files, one region group each.
        argv = ["output", "--plot-type", "go", "--input-file", "lists/genes.txt"]
        args = _parse(monkeypatch, tmp_path, argv)
        assert args.input_file == [str(tmp_path / "lists" / "genes.txt")]

    def test_output_several_input_files(self, monkeypatch, tmp_path):
        argv = ["output", "--plot-type", "heatmap", "--input-file", "a.bed, sub/b.bed,/abs/c.bed"]
        args = _parse(monkeypatch, tmp_path, argv)
        assert args.input_file == [str(tmp_path / "a.bed"), str(tmp_path / "sub" / "b.bed"),
                                   "/abs/c.bed"]

    def test_perf_html(self, monkeypatch, tmp_path):
        args = _parse(monkeypatch, tmp_path, ["perf", "--html", "r.html"])
        assert args.html == str(tmp_path / "r.html")


class TestCloneModeReadsTheCallersFiles:
    """End to end: a clone-mode command chdirs to the repo and still reads
    the options file and output directory next to the caller."""

    def _cache(self, monkeypatch, tmp_path, argv):
        repo = tmp_path / "repo"
        proj = tmp_path / "proj"
        repo.mkdir()
        proj.mkdir(exist_ok=True)
        seen = {}
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: False)
        monkeypatch.setattr(epicc, "find_repo_root", lambda: repo)
        monkeypatch.setattr(
            epicc, "_load_workflow_module",
            lambda name: SimpleNamespace(
                status=lambda out: seen.setdefault("out", out) and []))
        args = _parse(monkeypatch, proj, ["cache", "status", *argv])
        epicc.cmd_cache(args, [])
        assert Path.cwd() == repo
        return proj, seen["out"]

    def test_options_file_next_to_the_caller(self, monkeypatch, tmp_path):
        (tmp_path / "proj").mkdir()
        (tmp_path / "proj" / "opts.yaml").write_text(
            f"output_dir: {tmp_path / 'proj' / 'myresults'}\n")
        _, out = self._cache(monkeypatch, tmp_path, ["--options", "opts.yaml"])
        assert Path(out) == tmp_path / "proj" / "myresults"

    def test_output_dir_next_to_the_caller(self, monkeypatch, tmp_path):
        proj, out = self._cache(monkeypatch, tmp_path, ["--output-dir", "res"])
        assert Path(out) == proj / "res"
