"""`epicc validate` takes run's --target, --until, --forcerun and
--no-rerun-incomplete, and its dry-run carries them to snakemake.

They used to be on `run` only, so a run's command line could not be checked
as it was, nor a dry-run of one target asked for.
"""

import importlib.util
import sys
import types
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
_EPICC_SRC = _REPO_ROOT / "epicc"
_DATA = _REPO_ROOT / "tests" / "integration" / "data"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_validate_run_opts", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_validate_run_opts", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_validate_run_opts", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()

RUN_OPTIONS = ["--target", "map_only", "--until", "align_chip",
               "--forcerun", "trim_reads_pe", "trim_reads_se",
               "--no-rerun-incomplete"]


def _base(command):
    return [command, "--samples", str(_DATA / "test_samples_pombe.tsv"),
            "--options", str(_DATA / "test_options_pombe.yaml"), "--cores", "1"]


@pytest.mark.parametrize("command", ["run", "validate"])
def test_parser_accepts_the_options(command):
    args = epicc.build_parser().parse_args(_base(command) + RUN_OPTIONS)
    assert args.target == "map_only"
    assert args.until == "align_chip"
    assert args.forcerun == ["trim_reads_pe", "trim_reads_se"]
    assert args.no_rerun_incomplete is True


def test_validate_defaults_keep_rerun_incomplete():
    args = epicc.build_parser().parse_args(_base("validate"))
    assert args.target is None and args.until is None and args.forcerun is None
    assert args.no_rerun_incomplete is False


def _validate_cmds(monkeypatch, tmp_path, extra_argv, build_envs=False):
    """Run cmd_validate with snakemake stubbed; return every command it ran."""
    argv = _base("validate") + extra_argv + (["--build-envs"] if build_envs else [])
    args = epicc.build_parser().parse_args(argv)
    cmds = []

    def fake_run(cmd, *a, **k):
        cmds.append(list(cmd))
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(epicc.subprocess, "run", fake_run)
    monkeypatch.chdir(tmp_path)
    assert epicc.cmd_validate(args, []) == 0
    return [c for c in cmds if c and Path(c[0]).name.startswith("snakemake")]


def test_dry_run_carries_the_options(monkeypatch, tmp_path):
    cmds = _validate_cmds(monkeypatch, tmp_path, RUN_OPTIONS, build_envs=True)
    assert len(cmds) == 2  # the dry-run, then --conda-create-envs-only
    dry, envs = cmds
    assert "--dry-run" in dry and "--conda-create-envs-only" in envs
    for cmd in cmds:
        assert "map_only" in cmd
        # --config is greedy: the target must come before it
        assert cmd.index("map_only") < cmd.index("--config")
        assert cmd[cmd.index("--until") + 1] == "align_chip"
        i = cmd.index("--forcerun")
        assert cmd[i + 1:i + 3] == ["trim_reads_pe", "trim_reads_se"]
        assert "--rerun-incomplete" not in cmd


def test_dry_run_without_the_options(monkeypatch, tmp_path):
    (dry,) = _validate_cmds(monkeypatch, tmp_path, [])
    assert "--rerun-incomplete" in dry
    assert "--until" not in dry and "--forcerun" not in dry


@pytest.mark.parametrize("command", ["run", "validate"])
def test_passthrough_targets_stay_targets(command, tmp_path, monkeypatch):
    """Snakemake reads --until and --forcerun as lists: emitted before the
    passthrough, they took a target given after -- as one more rule, and the
    run planned `all` (found measuring PR190's reservations)."""
    cli = pytest.importorskip("snakemake.cli")
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(
        _base(command) + ["--until", "align_chip", "--forcerun", "trim_reads_pe", "trim_reads_se"])
    targets = ["results/a.txt", "results/b.txt"]
    cmd = epicc.build_snakemake_cmd(args, targets + ["--keep-going"], dry_run=(command == "validate"))
    start = next(i for i, tok in enumerate(cmd) if tok.endswith("snakemake")) + 1
    parsed = cli.get_argument_parser().parse_args(cmd[start:])
    assert set(parsed.targets) == set(targets)
    assert set(parsed.forcerun) == {"trim_reads_pe", "trim_reads_se"}
    assert set(parsed.until) == {"align_chip"}
    assert parsed.keep_going
