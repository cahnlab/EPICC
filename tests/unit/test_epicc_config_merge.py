"""Unit tests for --config merging in build_snakemake_cmd (issue #31).

When the user passes `-- --config key=val` via epicc's passthrough, Snakemake
would receive two separate --config flags and use only the last one, silently
dropping epicc's own keys (e.g. sample_file). The fix merges all --config
values into a single block.
"""

import importlib.util
import sys
import types
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
_EPICC_SRC = _REPO_ROOT / "epicc"


def _load_epicc():
    from importlib.machinery import SourceFileLoader
    loader = SourceFileLoader("epicc_cli_cfg", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_cfg", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_cfg", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def _make_args(samples=None, output_dir=None, genome_dir=None,
               keep_intermediates=None, use_node_tmpdir=False,
               options="config/epicc-options.yaml",
               profile=None, cores=None, verbose=False, quiet=False,
               workflow_profile=None):
    """Minimal args namespace for build_snakemake_cmd."""
    ns = types.SimpleNamespace(
        samples=samples,
        output_dir=output_dir,
        genome_dir=genome_dir,
        keep_intermediates=keep_intermediates,
        use_node_tmpdir=use_node_tmpdir,
        options=options,
        profile=profile,
        cores=cores,
        verbose=verbose,
        quiet=quiet,
        workflow_profile=workflow_profile,
        no_rerun_incomplete=True,   # keep test output deterministic
    )
    return ns


def _config_values(cmd):
    """Return the list of key=value tokens that follow --config in cmd."""
    try:
        idx = cmd.index("--config")
    except ValueError:
        return []
    values = []
    for tok in cmd[idx + 1:]:
        if tok.startswith("-"):
            break
        values.append(tok)
    return values


def _config_count(cmd):
    return cmd.count("--config")


class TestConfigMerge:
    def test_no_passthrough_emits_one_config_block(self, tmp_path):
        samples = tmp_path / "s.tsv"
        samples.touch()
        args = _make_args(samples=str(samples), options=str(tmp_path / "opts.yaml"))
        (tmp_path / "opts.yaml").touch()
        cmd = epicc.build_snakemake_cmd(args, extra_args=[], dry_run=True)
        assert _config_count(cmd) == 1
        assert f"sample_file={samples}" in _config_values(cmd)

    def test_passthrough_config_merged_into_single_block(self, tmp_path):
        samples = tmp_path / "s.tsv"
        samples.touch()
        (tmp_path / "opts.yaml").touch()
        args = _make_args(samples=str(samples), options=str(tmp_path / "opts.yaml"))
        extra = ["--config", "analysis_name=myrun"]
        cmd = epicc.build_snakemake_cmd(args, extra_args=extra, dry_run=True)
        assert _config_count(cmd) == 1, "must be a single --config block"
        vals = _config_values(cmd)
        assert f"sample_file={samples}" in vals, "sample_file must survive merge"
        assert "analysis_name=myrun" in vals, "user key must be present"

    def test_passthrough_config_equals_form_merged(self, tmp_path):
        samples = tmp_path / "s.tsv"
        samples.touch()
        (tmp_path / "opts.yaml").touch()
        args = _make_args(samples=str(samples), options=str(tmp_path / "opts.yaml"))
        extra = ["--config=analysis_name=myrun"]
        cmd = epicc.build_snakemake_cmd(args, extra_args=extra, dry_run=True)
        assert _config_count(cmd) == 1
        vals = _config_values(cmd)
        assert f"sample_file={samples}" in vals
        assert "analysis_name=myrun" in vals

    def test_non_config_passthrough_preserved(self, tmp_path):
        (tmp_path / "opts.yaml").touch()
        args = _make_args(options=str(tmp_path / "opts.yaml"))
        extra = ["--config", "analysis_name=x", "--dry-run", "--quiet"]
        cmd = epicc.build_snakemake_cmd(args, extra_args=extra, dry_run=False)
        assert "--dry-run" in cmd
        assert "--quiet" in cmd
        assert _config_count(cmd) == 1

    def test_multiple_passthrough_config_keys_all_merged(self, tmp_path):
        samples = tmp_path / "s.tsv"
        samples.touch()
        (tmp_path / "opts.yaml").touch()
        args = _make_args(samples=str(samples), options=str(tmp_path / "opts.yaml"))
        extra = ["--config", "analysis_name=x", "output_dir=out2"]
        cmd = epicc.build_snakemake_cmd(args, extra_args=extra, dry_run=True)
        assert _config_count(cmd) == 1
        vals = _config_values(cmd)
        assert f"sample_file={samples}" in vals
        assert "analysis_name=x" in vals
        assert "output_dir=out2" in vals

    def test_passthrough_target_precedes_config(self, tmp_path):
        # A positional target passed via `-- <target>` must be emitted BEFORE
        # the --config block. Otherwise --config's greedy nargs="*" swallows it
        # and Snakemake aborts ("Config entries have to be name=value pairs").
        samples = tmp_path / "s.tsv"
        samples.touch()
        (tmp_path / "opts.yaml").touch()
        args = _make_args(samples=str(samples), options=str(tmp_path / "opts.yaml"))
        target = "results/mC/reports/final_report_pe__X.html"
        cmd = epicc.build_snakemake_cmd(args, extra_args=[target], dry_run=True)
        assert target in cmd, "passthrough target must be forwarded"
        assert cmd.index(target) < cmd.index("--config"), \
            "target must precede --config so it is not parsed as a config entry"
        # and it must not be one of the --config key=value tokens
        assert target not in _config_values(cmd)

    def test_passthrough_target_with_flag_and_config(self, tmp_path):
        # Mixed passthrough: a flag, a --config key, and a positional target.
        samples = tmp_path / "s.tsv"
        samples.touch()
        (tmp_path / "opts.yaml").touch()
        args = _make_args(samples=str(samples), options=str(tmp_path / "opts.yaml"))
        target = "results/mC/reports/final_report_se__Y.html"
        extra = ["--conda-create-envs-only", "--config", "analysis_name=z", target]
        cmd = epicc.build_snakemake_cmd(args, extra_args=extra, dry_run=True)
        assert "--conda-create-envs-only" in cmd
        assert _config_count(cmd) == 1
        vals = _config_values(cmd)
        assert f"sample_file={samples}" in vals
        assert "analysis_name=z" in vals
        assert target not in vals, "target must not be captured as a config value"
        assert cmd.index(target) < cmd.index("--config")


# ---------------------------------------------------------------------------
# `epicc output`: a passthrough --config joins the one block too, so the
# target's own wiring (input file, label, only_genome) survives it.
# ---------------------------------------------------------------------------

class TestOutputConfigMerge:
    def _run_output(self, tmp_path, monkeypatch, extra):
        bed = tmp_path / "browser.bed"
        bed.write_text("I\t10000\t20000\tlocus1\t50\n")
        data = _REPO_ROOT / "tests" / "integration" / "data"
        argv = ["output", "--plot-type", "browser", "--input-file", str(bed),
                "--plot-label", "Fig2e", "--ref-genome", "Spombe", "--env", "all",
                "--samples", str(data / "test_samples_pombe.tsv"),
                "--options", str(data / "test_options_pombe.yaml"), "--cores", "1"]
        args = epicc.build_parser().parse_args(argv)
        captured = {}

        def fake_run(cmd, *a, **k):
            captured["cmd"] = cmd
            return types.SimpleNamespace(returncode=0)

        monkeypatch.setattr(epicc.subprocess, "run", fake_run)
        monkeypatch.setattr(epicc, "_run_snakemake", lambda cmd, **kw: fake_run(cmd, **kw).returncode)
        monkeypatch.chdir(tmp_path)
        assert epicc.cmd_output(args, extra) == 0
        return captured["cmd"]

    @pytest.mark.parametrize("extra", [
        ["--config", "browser_scales=type"],
        ["--config=browser_scales=type"],
        ["-p", "--config", "browser_scales=type", "--keep-going"],
    ])
    def test_passthrough_config_joins_the_block(self, tmp_path, monkeypatch, extra):
        cmd = self._run_output(tmp_path, monkeypatch, extra)
        assert _config_count(cmd) == 1
        vals = _config_values(cmd)
        assert any(v.startswith("browser_target_file=") for v in vals)
        assert "browser_scales=type" in vals
        # other passthrough flags kept; the target is last, after --
        for flag in (f for f in extra if f.startswith("-") and not f.startswith("--config")):
            assert flag in cmd
        assert cmd[-2] == "--" and cmd[-1].endswith("Browser_Fig2e__all__test_pombe__Spombe.pdf")

    def test_no_passthrough(self, tmp_path, monkeypatch):
        cmd = self._run_output(tmp_path, monkeypatch, [])
        assert _config_count(cmd) == 1
        assert any(v.startswith("browser_target_file=") for v in _config_values(cmd))


def test_split_passthrough_config():
    entries, rest = epicc._split_passthrough_config(
        ["-p", "--config", "a=1", "b=2", "--keep-going", "--config=c=3", "target.txt"])
    assert entries == ["a=1", "b=2", "c=3"]
    assert rest == ["-p", "--keep-going", "target.txt"]


def test_split_passthrough_config_reads_the_short_form():
    entries, rest = epicc._split_passthrough_config(
        ["-C", "a=1", "b=2", "-p", "-Cc=3", "-C=d=4", "target.txt", "-C"])
    assert entries == ["a=1", "b=2", "c=3", "d=4"]
    assert rest == ["-p", "target.txt"]
