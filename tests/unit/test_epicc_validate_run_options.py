"""`epicc validate` takes run's --target, --until, --forcerun and
--no-rerun-incomplete, and its dry-run carries them to snakemake.
"""

import importlib.util
import subprocess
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
    monkeypatch.setattr(epicc, "_run_snakemake", lambda cmd, **kw: fake_run(cmd, **kw).returncode)
    monkeypatch.chdir(tmp_path)
    assert epicc.cmd_validate(args, []) == 0
    return [c for c in cmds if c and Path(c[0]).name.startswith("snakemake")]


@pytest.mark.parametrize("extra", [[], ["--ref-genome", "ColCEN"]])
def test_what_the_options_file_leaves_out_is_the_shipped_value(monkeypatch, tmp_path, capsys, extra):
    """The summary and the checks are of the run's options: the user's file over
    the shipped one."""
    options, sheet = tmp_path / "o.yaml", tmp_path / "s.tsv"
    options.write_text("analysis_name: mine\nfull_analysis:\n")
    sheet.write_text("Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\n"
                     "ATAC\tColCEN\tgenotype:WT\trep1\tSRR1\tPE\n")
    monkeypatch.setattr(epicc, "url_resolves", lambda url: (True, ""))
    monkeypatch.setattr(epicc.subprocess, "run",
                        lambda *a, **k: types.SimpleNamespace(returncode=0, stdout="", stderr=""))
    args = epicc.build_parser().parse_args(
        ["validate", "--samples", str(sheet), "--options", str(options), "--cores", "1", *extra])
    assert epicc.cmd_validate(args, []) == 0
    said = capsys.readouterr().err
    assert "Analysis name: mine\n" in said and "Full analysis: True\n" in said
    assert "Genomes:       ColCEN\n" in said


def test_a_shipped_genome_the_run_is_not_on_is_not_checked(monkeypatch, tmp_path, capsys):
    looked_up = []
    monkeypatch.setattr(epicc, "url_resolves", lambda url: (looked_up.append(url), (True, ""))[1])
    _validate_cmds(monkeypatch, tmp_path, [])
    assert "Genomes:       Spombe\n" in capsys.readouterr().err
    assert not [url for url in looked_up if "Col-CEN" in url]


def test_register_takes_an_option_left_empty(tmp_path):
    options, sheet, reads = tmp_path / "o.yaml", tmp_path / "s.tsv", tmp_path / "r.fq.gz"
    options.write_text("uid_prefix_length:\nhash_local_inputs:\n")
    reads.write_bytes(b"reads")
    sheet.write_text("Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\n"
                     f"ATAC\tColCEN\tgenotype:WT\trep1\t{reads}\tSE\n")
    proc = subprocess.run([sys.executable, str(_EPICC_SRC), "register", "--offline", "--samples", str(sheet),
                           "--options", str(options), "--output-dir", str(tmp_path / "out")],
                          capture_output=True, text=True, cwd=tmp_path, timeout=60)
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / "out" / ".epicc" / "manifest.json").exists()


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


def _snakemake_args(cmd):
    cli = pytest.importorskip("snakemake.cli")
    start = next(i for i, tok in enumerate(cmd) if tok.endswith("snakemake")) + 1
    return cli.get_argument_parser().parse_args(cmd[start:])


@pytest.mark.parametrize("command", ["run", "validate"])
def test_quiet_leaves_the_target_alone(command, tmp_path, monkeypatch):
    # --quiet takes an optional list of levels: a target or a passthrough
    # file right after it was read as a level, and Snakemake refused it
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base(command) + ["-q", "--target", "map_only"])
    parsed = _snakemake_args(epicc.build_snakemake_cmd(args, ["results/a.txt"]))
    assert set(parsed.targets) == {"map_only", "results/a.txt"}
    assert parsed.quiet


@pytest.mark.parametrize("kind,flag", [("dag", "--dag"), ("rulegraph", "--rulegraph")])
def test_graphs_follow_the_target(kind, flag, tmp_path, monkeypatch):
    """--dag and --rulegraph draw the jobs of the run validate checks: its
    target, --until and --forcerun."""
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base("validate") + RUN_OPTIONS + [f"--{kind}", "g.dot"])
    cmds = []

    def fake_run(cmd, *a, **k):
        cmds.append(list(cmd))
        return types.SimpleNamespace(returncode=0, stdout="digraph {}", stderr="")

    monkeypatch.setattr(epicc.subprocess, "run", fake_run)
    monkeypatch.setattr(epicc, "_run_snakemake", lambda cmd, **kw: fake_run(cmd, **kw).returncode)
    assert epicc.render_graph(args, kind, flag, str(tmp_path / "g.dot")) == 0
    parsed = _snakemake_args(cmds[0])
    assert set(parsed.targets) == {"map_only"}
    assert set(parsed.until) == {"align_chip"}
    assert set(parsed.forcerun) == {"trim_reads_pe", "trim_reads_se"}
    assert getattr(parsed, kind) and parsed.quiet
    assert (tmp_path / "g.dot").read_text() == "digraph {}"


def test_a_graph_is_drawn_by_graphviz(tmp_path, monkeypatch):
    """Any file but .dot goes through `dot`; without it, a message says so."""
    monkeypatch.setattr(epicc, "_prepare_options_file", lambda args: "o.yaml")
    ran = []

    def fake_run(cmd, **kwargs):
        ran.append((cmd, kwargs.get("input")))
        return types.SimpleNamespace(returncode=0, stdout="digraph {}", stderr="")

    monkeypatch.setattr(epicc.subprocess, "run", fake_run)
    monkeypatch.setattr(epicc, "_run_snakemake", lambda cmd, **kw: fake_run(cmd, **kw).returncode)
    args = epicc.build_parser().parse_args(["validate", "--samples", "s.tsv"])
    monkeypatch.setattr(epicc.shutil, "which", lambda name: f"/usr/bin/{name}")
    assert epicc.render_graph(args, "dag", "--dag", str(tmp_path / "g.svg")) == 0
    assert ran[-1] == (["dot", "-Tsvg", "-o", str(tmp_path / "g.svg")], "digraph {}")
    monkeypatch.setattr(epicc.shutil, "which", lambda name: None)
    with pytest.raises(SystemExit, match="graphviz 'dot' not found"):
        epicc.render_graph(args, "dag", "--dag", str(tmp_path / "g.png"))


def _graph_cmd(argv, extra, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base("validate") + argv + ["--dag", "g.dot"])
    cmds = []
    monkeypatch.setattr(epicc.subprocess, "run", lambda cmd, *a, **k: cmds.append(list(cmd))
                        or types.SimpleNamespace(returncode=0, stdout="", stderr=""))
    epicc.render_graph(args, "dag", "--dag", str(tmp_path / "g.dot"), extra)
    return cmds[0]


def test_graphs_default_to_rule_all(tmp_path, monkeypatch):
    # no target: Snakemake's default, the Snakefile's first rule (all)
    parsed = _snakemake_args(_graph_cmd([], [], tmp_path, monkeypatch))
    assert not parsed.targets and not parsed.until and not parsed.forcerun


def test_graphs_take_the_passthrough(tmp_path, monkeypatch):
    """Targets, flags and a --config after -- reach the graph as they reach
    the dry-run; a --forcerun there joins validate's own."""
    cmd = _graph_cmd(["--target", "map_only", "--forcerun", "trim_reads_pe"],
                     ["results/a.txt", "-R", "align_chip", "--config", "analysis_name=x"],
                     tmp_path, monkeypatch)
    parsed = _snakemake_args(cmd)
    assert set(parsed.targets) == {"map_only", "results/a.txt"}
    assert set(parsed.forcerun) == {"trim_reads_pe", "align_chip"}
    assert cmd.count("--config") == 1 and "analysis_name=x" in cmd[cmd.index("--config"):]


@pytest.mark.parametrize("extra", [
    ["--forcerun", "align_chip", "--until", "count_rna"],
    ["-R", "align_chip", "-U", "count_rna", "--keep-going"],
    ["--forcerun=align_chip", "--until=count_rna"],
    ["--forcer", "align_chip", "--unt", "count_rna"],       # argparse abbreviations
    ["-Ralign_chip", "-U=count_rna", "--until="],           # attached values, an empty one
])
def test_passthrough_lists_are_merged(extra, tmp_path, monkeypatch):
    """Snakemake keeps the last --forcerun / --until, and epicc's own come
    after the passthrough: the user's are merged into them, not dropped."""
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(
        _base("run") + ["--forcerun", "trim_reads_pe", "--until", "align_rna"])
    cmd = epicc.build_snakemake_cmd(args, ["results/a.txt"] + extra)
    assert cmd.count("--forcerun") == 1 and cmd.count("--until") == 1
    assert "" not in cmd
    parsed = _snakemake_args(cmd)
    assert set(parsed.forcerun) == {"trim_reads_pe", "align_chip"}
    assert set(parsed.until) == {"align_rna", "count_rna"}
    assert set(parsed.targets) == {"results/a.txt"}


def test_passthrough_lists_alone_are_left_as_they_are(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base("run"))
    cmd = epicc.build_snakemake_cmd(args, ["-R", "align_chip", "--", "results/a.txt"])
    i = cmd.index("-R")
    assert cmd[i:i + 4] == ["-R", "align_chip", "--", "results/a.txt"]


@pytest.mark.parametrize("extra,targets", [
    (["--keep-going", "results/a.txt"], {"map_only", "results/a.txt"}),
    (["--cores", "4", "results/a.txt", "-p", "results/b.txt"],
     {"map_only", "results/a.txt", "results/b.txt"}),
    (["--allowed-rules", "align_chip", "count_rna", "--", "results/a.txt"],
     {"map_only", "results/a.txt"}),
])
def test_named_target_joins_the_passthrough_targets(extra, targets, tmp_path, monkeypatch):
    """Snakemake takes positional targets in one block: a passthrough file
    after an option was refused next to --target ("unrecognized arguments")."""
    pytest.importorskip("snakemake.cli")
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base("validate") + ["--target", "map_only"])
    parsed = _snakemake_args(epicc.build_snakemake_cmd(args, extra, dry_run=True))
    assert set(parsed.targets) == targets
    if "--allowed-rules" in extra:
        assert set(parsed.allowed_rules) == {"align_chip", "count_rna"}


@pytest.mark.parametrize("extra", [
    ["--until=", "results/a.txt"],      # an explicit empty value is the only one
    ["-U=", "results/a.txt"],
])
def test_explicit_empty_value_keeps_the_next_target(extra, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base("run") + ["--until", "align_rna"])
    parsed = _snakemake_args(epicc.build_snakemake_cmd(args, extra))
    assert set(parsed.until) == {"align_rna"}
    assert set(parsed.targets) == {"results/a.txt"}


@pytest.mark.parametrize("extra", [["-pR", "align_chip"], ["-pRalign_chip"], ["-kpR=align_chip"]])
def test_grouped_short_flag_is_merged(extra, tmp_path, monkeypatch):
    pytest.importorskip("snakemake.cli")
    monkeypatch.chdir(tmp_path)
    args = epicc.build_parser().parse_args(_base("run") + ["--forcerun", "trim_reads_pe"])
    cmd = epicc.build_snakemake_cmd(args, extra)
    parsed = _snakemake_args(cmd)
    assert set(parsed.forcerun) == {"trim_reads_pe", "align_chip"}
    assert parsed.printshellcmds    # the flags grouped before -R stay
