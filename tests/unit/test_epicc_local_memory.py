"""Unit tests for the memory limit `epicc` gives a local run.

Without --resources mem_mb, a local Snakemake run neither caps a job's mem_mb
nor keeps the jobs it runs at once within the machine, and align_chip sizes
its sort buffers from mem_mb.
"""

import importlib.util
import sys
import types
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

_EPICC_SRC = Path(__file__).resolve().parents[2] / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_local_memory", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_local_memory", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_local_memory", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


class TestLocalMemory:
    def test_slurm_mem_per_node(self):
        assert epicc.local_memory_mb({"SLURM_MEM_PER_NODE": "64000"}) == 64000

    def test_slurm_mem_per_cpu(self):
        env = {"SLURM_MEM_PER_CPU": "4000", "SLURM_CPUS_ON_NODE": "8"}
        assert epicc.local_memory_mb(env) == 32000

    def test_per_node_wins(self):
        env = {"SLURM_MEM_PER_NODE": "10000", "SLURM_MEM_PER_CPU": "4000",
               "SLURM_CPUS_ON_NODE": "8"}
        assert epicc.local_memory_mb(env) == 10000

    @pytest.mark.parametrize("env", [
        {}, {"SLURM_MEM_PER_NODE": "0"}, {"SLURM_MEM_PER_NODE": "lots"},
        {"SLURM_MEM_PER_CPU": "4000"},
    ])
    def test_machine_memory_otherwise(self, env):
        mem = epicc.local_memory_mb(env)
        assert mem == epicc.local_memory_mb({})
        assert mem and mem > 0


@pytest.fixture
def args(tmp_path):
    samples = tmp_path / "samples.tsv"
    samples.touch()
    options = tmp_path / "opts.yaml"
    options.touch()
    return types.SimpleNamespace(
        samples=str(samples), output_dir=None, genome_dir=None,
        keep_intermediates=None, use_node_tmpdir=False, options=str(options),
        profile=None, cores=4, verbose=False, quiet=False,
        workflow_profile=None, no_rerun_incomplete=True,
    )


def _resources(cmd):
    return [cmd[i + 1] for i, t in enumerate(cmd) if t == "--resources"]


def test_local_run_gets_machine_memory(args, monkeypatch):
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    cmd = epicc.build_snakemake_cmd(args, extra_args=[])
    assert _resources(cmd) == ["mem_mb=12345"]
    # --config is greedy, so --resources must come before it.
    assert cmd.index("--resources") < cmd.index("--config")


@pytest.mark.parametrize("extra", [
    ["--resources", "mem_mb=1000"], ["--resources=mem_mb=1000"],
    ["--res", "mem_mb=1000"], ["--resou", "gpu=1", "mem_mb=1000"],
])
def test_user_mem_mb_wins(args, monkeypatch, extra):
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    cmd = epicc.build_snakemake_cmd(args, extra_args=extra)
    assert "mem_mb=12345" not in " ".join(cmd)


@pytest.mark.parametrize("extra, block", [
    (["--resources", "gpu=1"], ["--resources", "gpu=1", "mem_mb=12345"]),
    (["--resources=gpu=1"], ["--resources", "gpu=1", "mem_mb=12345"]),
    (["--res", "gpu=1", "disk_mb=5"],
     ["--res", "gpu=1", "disk_mb=5", "mem_mb=12345"]),
    (["--resou", "gpu=1"], ["--resou", "gpu=1", "mem_mb=12345"]),
])
def test_mem_mb_joins_user_resources(args, monkeypatch, extra, block):
    """Snakemake keeps only the last --resources block, so a second one of
    epicc's would drop the user's, and none would leave the machine unbounded."""
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    cmd = epicc.build_snakemake_cmd(args, extra_args=extra)
    starts = [i for i, t in enumerate(cmd) if epicc._is_resources(t)]
    assert len(starts) == 1
    assert cmd[starts[0]:starts[0] + len(block)] == block


def test_restart_times_is_not_resources(args, monkeypatch):
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    cmd = epicc.build_snakemake_cmd(args, extra_args=["--restart-times", "2"])
    assert _resources(cmd) == ["mem_mb=12345"]
    assert "--restart-times" in cmd


@pytest.mark.parametrize("extra", [
    ["--executor", "slurm"], ["--executor=slurm"], ["-e", "slurm"],
    ["-eslurm"], ["--exe", "slurm"],
    ["--executor", "local", "--executor", "slurm"],
])
def test_cluster_executor_gets_none(args, monkeypatch, extra):
    """Without a profile, --executor slurm sends jobs to the cluster, which
    the machine's memory must not cap."""
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    cmd = epicc.build_snakemake_cmd(args, extra_args=extra)
    assert "mem_mb=12345" not in " ".join(cmd)


@pytest.mark.parametrize("extra", [["--executor", "local"], ["-e", "dryrun"]])
def test_local_executor_gets_it(args, monkeypatch, extra):
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    cmd = epicc.build_snakemake_cmd(args, extra_args=extra)
    assert _resources(cmd) == ["mem_mb=12345"]


def test_profile_run_gets_none(args, monkeypatch, tmp_path):
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: 12345)
    args.profile = str(tmp_path)
    args.cores = None
    monkeypatch.setattr(epicc, "_workflow_profile_with_user_rules",
                        lambda wp, p, cli=None: wp)
    cmd = epicc.build_snakemake_cmd(args, extra_args=[])
    assert _resources(cmd) == []


def test_unknown_memory_gives_none(args, monkeypatch):
    monkeypatch.setattr(epicc, "local_memory_mb", lambda: None)
    cmd = epicc.build_snakemake_cmd(args, extra_args=[])
    assert _resources(cmd) == []


def test_output_gets_it_too():
    text = _EPICC_SRC.read_text()
    body = text[text.index("def cmd_output("):]
    body = body[:body.index("\ndef ")]
    assert "cmd += _with_local_memory(profile, extra_args)" in body
