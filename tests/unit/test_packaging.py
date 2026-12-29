"""`epicc --version`, and the conda recipe (conda-recipe/meta.yaml).

The version and the dependencies are each written in several files, which must
agree. The recipe's build script is run into an empty prefix, laid out as
conda installs it, and `epicc` is started from there: a file a command needs
that the recipe leaves out is found here, not by the users of the package.
"""

import importlib.util
import os
import re
import shutil
import subprocess
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
RECIPE = (ROOT / "conda-recipe" / "meta.yaml").read_text()
PYPROJECT = (ROOT / "pyproject.toml").read_text()

loader = SourceFileLoader("epicc_cli_packaging", str(ROOT / "epicc"))
epicc = importlib.util.module_from_spec(importlib.util.spec_from_loader(loader.name, loader))
loader.exec_module(epicc)


def _run_deps():
    block = RECIPE.split("\n  run:\n")[1].split("\ntest:")[0]
    return {re.sub(r"\s", "", m) for m in re.findall(r"^    - (.+)$", block, re.M)}


def test_one_version():
    assert re.search(r'^version = "(.+)"$', PYPROJECT, re.M).group(1) == epicc.VERSION
    assert re.search(r'set version = "(.+)"', RECIPE).group(1) == epicc.VERSION


def test_one_set_of_dependencies():
    """The recipe, pyproject.toml and the clone's environment file agree. The
    last leaves out what Snakemake brings (python, pyyaml)."""
    recipe = _run_deps()
    block = PYPROJECT.split("dependencies = [")[1].split("\n]")[0]
    project = set(re.findall(r'^    "(.+)",$', block, re.M))
    python = re.search(r'^requires-python = "(.+)"$', PYPROJECT, re.M).group(1)
    assert recipe == project | {"python" + python}
    env = {line.strip() for line in (ROOT / "config" / "epicc-env.txt").read_text().splitlines()
           if line.strip() and not line.startswith("#")}
    norm = lambda deps: {d.replace(">=9.0", ">=9") for d in deps}
    assert norm(env) == {d for d in norm(recipe) if not d.startswith(("python>", "pyyaml"))}


@pytest.fixture(scope="module")
def prefix(tmp_path_factory):
    """A prefix filled by the recipe's build script, with a python of its own:
    `epicc` finds its files from sys.prefix."""
    prefix = tmp_path_factory.mktemp("prefix")
    subprocess.run([sys.executable, "-m", "venv", "--system-site-packages", "--without-pip", str(prefix)],
                   check=True)
    script = RECIPE.split("  script: |\n")[1].split("\nrequirements:")[0]
    subprocess.run(["bash", "-euc", script], cwd=ROOT, check=True, env={**os.environ, "PREFIX": str(prefix)})
    return prefix


def _epicc(prefix, cwd, *args):
    env = {**os.environ, "XDG_CONFIG_HOME": str(cwd / "xdg")}
    return subprocess.run([str(prefix / "bin" / "python"), str(prefix / "bin" / "epicc"), *args],
                          cwd=cwd, env=env, capture_output=True, text=True)


def test_version_of_an_installed_copy(prefix, tmp_path):
    proc = _epicc(prefix, tmp_path, "--version")
    assert (proc.returncode, proc.stdout) == (0, f"epicc {epicc.VERSION}\n"), proc.stderr


def test_installed_files(prefix):
    share = prefix / "share" / "epicc"
    for name in ("workflow/Snakefile", "config/epicc-options.yaml", "config/example_samples.tsv",
                 "profiles/default/config.yaml", "tools/epicc-builder.html", "data"):
        assert (share / name).exists(), name
    assert [p.name for p in (share / "dev").iterdir()] == ["profile_snakemake_log.py"]


@pytest.mark.parametrize("kind", ["slurm", "uge"])
def test_installed_init_profile(prefix, tmp_path, kind):
    proc = _epicc(prefix, tmp_path, "init-profile", kind, "mine")
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / "xdg" / "snakemake" / "mine" / "config.yaml").is_file()


def test_installed_perf(prefix, tmp_path):
    """`epicc perf` starts its script, which reads a log of a run without jobs."""
    log = tmp_path / ".snakemake" / "log" / "2026-01-01T000000.000000.snakemake.log"
    log.parent.mkdir(parents=True)
    log.write_text("Building DAG of jobs...\n")
    proc = _epicc(prefix, tmp_path, "perf", str(log))
    assert log.name in proc.stdout + proc.stderr
    assert "can't open file" not in proc.stderr


@pytest.mark.skipif(not shutil.which("snakemake"), reason="needs snakemake")
def test_installed_run_writes_nothing_in_the_package(prefix, tmp_path):
    """Results, genomes and logs go in the folder the run is started from, with
    the default (relative) output folders: the package's folder may be read-only,
    and is shared by every project."""
    (tmp_path / "tests").symlink_to(ROOT / "tests")
    share = prefix / "share" / "epicc"
    proc = subprocess.run(
        ["snakemake", "-n", "--nolock", "--cores", "1", "--snakefile", str(share / "workflow" / "Snakefile"),
         "--workflow-profile", str(share / "profiles" / "default"),
         "--configfile", "tests/integration/data/test_options_pombe.yaml",
         "--config", "output_dir=results", "genome_dir=genomes", "sample_registration=off"],
        cwd=tmp_path, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    written = [path for line in re.findall(r"^    (?:output|log): (.+)$", proc.stdout + proc.stderr, re.M)
               for path in line.split(", ")]
    assert any("/logs/" in path for path in written)
    outside = {path for path in written if not path.startswith(("results/", "genomes/"))}
    assert not outside, sorted(outside)[:10]


def test_no_rule_writes_in_the_package():
    """The same for the rules the S. pombe run has no job of."""
    rules = [ROOT / "workflow" / "Snakefile", *(ROOT / "workflow" / "rules").glob("*.smk")]
    found = [f"{path.name}: {m}" for path in rules
             for m in re.findall(r"REPO_FOLDER\W+(?:RESULTS|GENOMES|SAMPLES)_DIR.*", path.read_text())]
    assert not found, found


@pytest.mark.skipif(not shutil.which("git"), reason="needs git")
def test_version_of_a_clone_names_the_commit():
    if not (ROOT / ".git").exists():
        pytest.skip("not a git clone")
    assert re.fullmatch(re.escape(f"epicc {epicc.VERSION} (commit ") + r"[0-9a-f]{7,}(-dirty)?\)",
                        epicc.version_text())


def test_version_without_git(monkeypatch):
    def no_git(*args, **kwargs):
        raise FileNotFoundError("git")
    monkeypatch.setattr(epicc.subprocess, "run", no_git)
    assert epicc.version_text() == f"epicc {epicc.VERSION}"
