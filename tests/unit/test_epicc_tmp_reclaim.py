"""Unit tests for `epicc clean --tmp` scratch-dir reclamation.

The shell.prefix in workflow/Snakefile creates a per-job scratch dir under
`<output_dir>/.tmp/` with mktemp, named
`${SLURM_JOB_ID:-local@$(uname -n)}.$$.XXXXXX`, and traps EXIT to remove it.
SIGKILL escapes the trap, so SLURM timeouts, OOM kills and node failures each
leak one, and nothing else ever reclaims them. Deleting scratch out from under
a *running* job would corrupt it, so the sweep has to be conservative: these
tests pin both safety gates. The `epicc` script has no .py extension, so we
load it via importlib (same pattern as test_epicc_placeholders.py).
"""

import errno
import importlib.util
import os
import subprocess
import sys
import time
from pathlib import Path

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

_HOUR = 3600


def _make_dir(root, name, age_hours=0.0):
    d = root / name
    d.mkdir()
    (d / "spill.tmp").write_text("x")
    if age_hours:
        old = time.time() - (age_hours * _HOUR)
        os.utime(d, (old, old))
    return d


# ---------------------------------------------------------------------------
# parse_tmp_dir_name
# ---------------------------------------------------------------------------

HOST = "node7.cluster.org"
DEAD = "4999999"   # above Linux pid_max: never a running process


def _sweep(root, active_jobs, host=HOST, alive=(), min_age_hours=6):
    return epicc.sweep_tmp_dirs(root, min_age_hours=min_age_hours,
                                active_jobs=active_jobs, host=host,
                                alive=lambda pid: pid in alive)


class TestParseTmpDirName:
    def test_slurm_job_dir(self):
        assert epicc.parse_tmp_dir_name("3060216.12345.a1B2c3") == \
            ("3060216", None, "12345")

    def test_local_run_dir(self):
        # No SLURM job to consult: the host and pid are kept. A host name
        # may hold dots.
        assert epicc.parse_tmp_dir_name(f"local@{HOST}.12345.a1B2c3") == \
            (None, HOST, "12345")

    @pytest.mark.parametrize("name", [
        "notajob",                    # no separator
        "3060216.12345",              # no mktemp suffix
        "local.12345",                # no host
        "local@.12345.a1B2c3",        # empty host
        "3060216.abc.a1B2c3",         # non-numeric pid
        "3060216.12345.a1B2",         # suffix not mktemp's six characters
        "3060216.12345.a1-2c3",       # suffix not alphanumeric
        "weird.name.here",
        "foo.bar.12345.a1B2c3",       # owner neither a job id nor local@host
        "",
    ])
    def test_unrecognized_names(self, name):
        assert epicc.parse_tmp_dir_name(name) == (None, None, None)

    def test_prefix_names_parse(self, tmp_path):
        """The names the shell prefix actually makes are the ones read back."""
        sys.path.insert(0, str(_REPO_ROOT / "workflow"))
        from scripts.tmpdir_prefix import shell_prefix
        prefix = shell_prefix(str(tmp_path / "results")).replace("{{", "{").replace("}}", "}")
        out = subprocess.run(
            ["bash", "-c", prefix + 'basename "$TMPDIR"; trap - EXIT'],
            capture_output=True, text=True, check=True,
            env={k: v for k, v in os.environ.items() if k != "SLURM_JOB_ID"})
        job, host, pid = epicc.parse_tmp_dir_name(out.stdout.strip())
        assert job is None and host == os.uname().nodename and pid.isdigit()
        out = subprocess.run(
            ["bash", "-c", prefix + 'basename "$TMPDIR"; trap - EXIT'],
            capture_output=True, text=True, check=True,
            env={**os.environ, "SLURM_JOB_ID": "3060216"})
        assert epicc.parse_tmp_dir_name(out.stdout.strip())[:2] == ("3060216", None)


# ---------------------------------------------------------------------------
# sweep_tmp_dirs -- safety gates
# ---------------------------------------------------------------------------

class TestSweepSafety:
    def test_active_slurm_job_is_never_reclaimed(self, tmp_path):
        _make_dir(tmp_path, "111.5.aaaaaa", age_hours=99)   # old, but job is live
        reclaimable, skipped = _sweep(tmp_path, {"111"})
        assert reclaimable == []
        assert "still active" in skipped[0][1]

    def test_unknown_job_status_skips_slurm_dirs(self, tmp_path):
        # active_jobs=None means "cannot rule out a live job" -- must not be
        # read as "nothing is running".
        _make_dir(tmp_path, "222.5.aaaaaa", age_hours=99)
        reclaimable, skipped = _sweep(tmp_path, None)
        assert reclaimable == []
        assert "status unknown" in skipped[0][1]

    def test_recent_dir_is_skipped(self, tmp_path):
        _make_dir(tmp_path, "333.5.aaaaaa", age_hours=1)
        reclaimable, skipped = _sweep(tmp_path, set())
        assert reclaimable == []
        assert "modified" in skipped[0][1]

    def test_array_task_id_matches_its_job(self, tmp_path):
        # squeue reports array tasks as "444_7"; the scratch dir is named from
        # SLURM_JOB_ID, so the leading component has to match.
        _make_dir(tmp_path, "444.5.aaaaaa", age_hours=99)
        reclaimable, _ = _sweep(tmp_path, {"444"})
        assert reclaimable == []

    def test_live_local_job_is_never_reclaimed(self, tmp_path):
        # A long local job whose folder gets no new entries for hours still
        # owns it while its shell runs.
        _make_dir(tmp_path, f"local@{HOST}.4242.aaaaaa", age_hours=99)
        reclaimable, skipped = _sweep(tmp_path, set(), alive={"4242"})
        assert reclaimable == []
        assert "still running" in skipped[0][1]

    def test_local_dir_of_another_host_is_left_alone(self, tmp_path):
        # Only that host can see whether its shell still runs.
        _make_dir(tmp_path, f"local@login2.4242.aaaaaa", age_hours=99)
        reclaimable, skipped = _sweep(tmp_path, set())
        assert reclaimable == []
        assert "made on login2" in skipped[0][1]

    def test_unrecognized_name_is_left_alone(self, tmp_path):
        for name in ("something-else", "local.4242", "555.5"):
            _make_dir(tmp_path, name, age_hours=99)
        reclaimable, skipped = _sweep(tmp_path, set())
        assert reclaimable == []
        assert all("unrecognized" in why for _, why in skipped)

    def test_files_are_ignored(self, tmp_path):
        (tmp_path / "stray.txt").write_text("x")
        assert _sweep(tmp_path, set()) == ([], [])

    def test_this_process_counts_as_alive(self):
        assert epicc._process_alive(str(os.getpid()))
        assert epicc._process_alive("1")   # init: another user's, still alive

    def test_no_such_process_counts_as_gone(self):
        assert not epicc._process_alive(DEAD)
        assert not epicc._process_alive("9" * 30)   # beyond a C int

    def test_unexpected_error_keeps_the_dir(self, monkeypatch):
        # The gate guards a live job's scratch: an error that says nothing
        # about the process must not read as "gone".
        def kill(pid, sig):
            raise OSError(errno.EINVAL, "Invalid argument")
        monkeypatch.setattr(epicc.os, "kill", kill)
        assert epicc._process_alive("4242")


# ---------------------------------------------------------------------------
# sweep_tmp_dirs -- the cases that should be reclaimed
# ---------------------------------------------------------------------------

class TestSweepReclaims:
    def test_dead_slurm_job_is_reclaimed(self, tmp_path):
        d = _make_dir(tmp_path, "555.5.aaaaaa", age_hours=99)
        reclaimable, skipped = _sweep(tmp_path, {"999"})
        assert reclaimable == [d]
        assert skipped == []

    def test_old_local_dir_of_a_finished_shell_is_reclaimed(self, tmp_path):
        d = _make_dir(tmp_path, f"local@{HOST}.{DEAD}.aaaaaa", age_hours=99)
        reclaimable, _ = _sweep(tmp_path, set())
        assert reclaimable == [d]

    def test_local_dir_ignores_unknown_job_status(self, tmp_path):
        # A local run has no SLURM job, so squeue being unavailable is
        # irrelevant.
        d = _make_dir(tmp_path, f"local@{HOST}.{DEAD}.aaaaaa", age_hours=99)
        reclaimable, _ = _sweep(tmp_path, None)
        assert reclaimable == [d]

    def test_mixed_set_is_partitioned(self, tmp_path):
        live = _make_dir(tmp_path, "700.1.aaaaaa", age_hours=99)
        dead = _make_dir(tmp_path, "701.1.aaaaaa", age_hours=99)
        recent = _make_dir(tmp_path, "702.1.aaaaaa", age_hours=0.5)
        local_old = _make_dir(tmp_path, f"local@{HOST}.9.aaaaaa", age_hours=99)
        local_live = _make_dir(tmp_path, f"local@{HOST}.10.aaaaaa", age_hours=99)

        reclaimable, skipped = _sweep(tmp_path, {"700"}, alive={"10"})
        assert set(reclaimable) == {dead, local_old}
        assert {d for d, _ in skipped} == {live, recent, local_live}

    def test_empty_root(self, tmp_path):
        assert _sweep(tmp_path, set()) == ([], [])


# ---------------------------------------------------------------------------
# active_slurm_job_ids
# ---------------------------------------------------------------------------

class _FakeProc:
    def __init__(self, stdout="", returncode=0):
        self.stdout = stdout
        self.stderr = ""
        self.returncode = returncode


class TestActiveSlurmJobIds:
    def test_none_when_squeue_absent(self, monkeypatch):
        monkeypatch.setattr(epicc.shutil, "which", lambda _c: None)
        assert epicc.active_slurm_job_ids() is None

    def test_parses_ids(self, monkeypatch):
        monkeypatch.setattr(epicc.shutil, "which", lambda _c: "/usr/bin/squeue")
        monkeypatch.setattr(
            epicc.subprocess, "run",
            lambda *a, **k: _FakeProc(stdout="111\n222\n333\n"),
        )
        assert epicc.active_slurm_job_ids() == {"111", "222", "333"}

    def test_array_tasks_reduce_to_job_id(self, monkeypatch):
        monkeypatch.setattr(epicc.shutil, "which", lambda _c: "/usr/bin/squeue")
        monkeypatch.setattr(
            epicc.subprocess, "run",
            lambda *a, **k: _FakeProc(stdout="444_1\n444_2\n555\n"),
        )
        assert epicc.active_slurm_job_ids() == {"444", "555"}

    def test_empty_queue_is_empty_set_not_none(self, monkeypatch):
        # An empty queue is a real answer; None means "unknowable".
        monkeypatch.setattr(epicc.shutil, "which", lambda _c: "/usr/bin/squeue")
        monkeypatch.setattr(
            epicc.subprocess, "run", lambda *a, **k: _FakeProc(stdout="")
        )
        assert epicc.active_slurm_job_ids() == set()

    def test_none_on_squeue_failure(self, monkeypatch):
        monkeypatch.setattr(epicc.shutil, "which", lambda _c: "/usr/bin/squeue")
        monkeypatch.setattr(
            epicc.subprocess, "run",
            lambda *a, **k: _FakeProc(stdout="", returncode=1),
        )
        assert epicc.active_slurm_job_ids() is None

    def test_none_on_timeout(self, monkeypatch):
        monkeypatch.setattr(epicc.shutil, "which", lambda _c: "/usr/bin/squeue")

        def _timeout(*a, **k):
            raise subprocess.TimeoutExpired(cmd="squeue", timeout=60)

        monkeypatch.setattr(epicc.subprocess, "run", _timeout)
        assert epicc.active_slurm_job_ids() is None


# ---------------------------------------------------------------------------
# cmd_clean: which output directory it sweeps
# ---------------------------------------------------------------------------

class TestCleanOutputDir:
    """`epicc clean` finds the output directory as the pipeline does:
    --output-dir, else the options file's output_dir (which the builder can
    write), else results/."""

    def _clean(self, monkeypatch, tmp_path, argv):
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: True)
        monkeypatch.setattr(epicc, "active_slurm_job_ids", lambda: set())
        parser = epicc.build_parser()
        args = parser.parse_args(["clean", "--tmp", "--tmp-min-age", "0"] + argv)
        return epicc.cmd_clean(args, [])

    def _leak(self, root):
        (root / ".tmp").mkdir(parents=True)
        return _make_dir(root / ".tmp", f"local@{os.uname().nodename}.{DEAD}.aaaaaa",
                         age_hours=1)

    def test_options_file_output_dir(self, monkeypatch, tmp_path):
        leaked = self._leak(tmp_path / "elsewhere")
        decoy = self._leak(tmp_path / "results")
        (tmp_path / "opts.yaml").write_text("output_dir: elsewhere\n")
        self._clean(monkeypatch, tmp_path, ["--options", "opts.yaml"])
        assert not leaked.exists() and decoy.exists()

    def test_absolute_output_dir(self, monkeypatch, tmp_path):
        leaked = self._leak(tmp_path / "abs")
        (tmp_path / "opts.yaml").write_text(f"output_dir: {tmp_path / 'abs'}\n")
        self._clean(monkeypatch, tmp_path, ["--options", "opts.yaml"])
        assert not leaked.exists()

    def test_flag_wins_over_options_file(self, monkeypatch, tmp_path):
        leaked = self._leak(tmp_path / "flag")
        kept = self._leak(tmp_path / "elsewhere")
        (tmp_path / "opts.yaml").write_text("output_dir: elsewhere\n")
        self._clean(monkeypatch, tmp_path, ["--options", "opts.yaml", "--output-dir", "flag"])
        assert not leaked.exists() and kept.exists()

    def test_default_results_without_options_file(self, monkeypatch, tmp_path):
        leaked = self._leak(tmp_path / "results")
        self._clean(monkeypatch, tmp_path, [])
        assert not leaked.exists()

    def test_bad_options_stops_before_deleting(self, monkeypatch, tmp_path):
        log_dir = tmp_path / ".snakemake" / "log"
        log_dir.mkdir(parents=True)
        for i in range(2):
            (log_dir / f"{i}.snakemake.log").write_text("x")
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: True)
        args = epicc.build_parser().parse_args(
            ["clean", "--logs", "--tmp", "--options", "missing.yaml"])
        with pytest.raises(SystemExit):
            epicc.cmd_clean(args, [])
        assert len(list(log_dir.iterdir())) == 2

    def test_logs_alone_reads_no_options_file(self, monkeypatch, tmp_path):
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: True)
        args = epicc.build_parser().parse_args(
            ["clean", "--logs", "--options", "missing.yaml"])
        assert epicc.cmd_clean(args, []) in (0, None)


class TestCleanCondaEnvs:
    """`epicc clean --conda-envs` removes the environments that no file of
    workflow/envs/ gives any more, and no other."""

    def _env(self, conda, name, text):
        (conda / name / "bin").mkdir(parents=True)
        (conda / f"{name}.yaml").write_bytes(text)
        (conda / f"{name}.env_setup_done").touch()

    def test_unused_only(self, monkeypatch, tmp_path):
        conda = tmp_path / ".snakemake" / "conda"
        repo = Path(epicc.__file__).resolve().parent
        for f in (repo / "workflow" / "envs").glob("*.yaml"):
            self._env(conda, f"{f.stem}_", f.read_bytes())
            assert f.read_text().startswith("name: epibutton"), "unused_conda_envs goes by it"
        in_use = sorted(p.name for p in conda.iterdir())
        self._env(conda, "0ld_", b"name: epibutton_old\n")
        (conda / "made-by-hand" / "bin").mkdir(parents=True)
        self._env(conda, "0ther_", b"name: another_workflow\n")
        in_use += ["made-by-hand", *(p.name for p in conda.glob("0ther_*"))]
        # a removal that was stopped after the folder went
        (conda / "ha1f_.yaml").write_text("name: epibutton_older\n")
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: True)
        monkeypatch.setattr(epicc.subprocess, "run", None)  # no snakemake
        args = epicc.build_parser().parse_args(["clean", "--conda-envs"])
        assert epicc.cmd_clean(args, []) == 0
        assert sorted(p.name for p in conda.iterdir()) == sorted(in_use)

    def test_not_during_a_run(self, monkeypatch, tmp_path, capsys):
        """It may have started before the environments' files changed."""
        conda = tmp_path / ".snakemake" / "conda"
        self._env(conda, "0ld_", b"name: epibutton_old\n")
        (tmp_path / ".snakemake" / "locks").mkdir()
        (tmp_path / ".snakemake" / "locks" / "0.input.lock").touch()
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: True)
        args = epicc.build_parser().parse_args(["clean", "--conda-envs"])
        assert epicc.cmd_clean(args, []) == 0
        assert (conda / "0ld_").exists() and "epicc unlock" in capsys.readouterr().err

    def test_nothing_to_remove(self, monkeypatch, tmp_path, capsys):
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: True)
        args = epicc.build_parser().parse_args(["clean", "--conda-envs"])
        assert epicc.cmd_clean(args, []) == 0
        assert "No unused conda environments" in capsys.readouterr().err
