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


def test_tools_that_decide_the_results_have_one_version():
    """One release gives the same results wherever its envs are built."""
    tools = ("bowtie bowtie2 chromap star bismark mm2plus shortstack samtools bedtools fastp seqkit infernal gffread "
             "subread macs2 seacr epic2 idr meme manorm metilene deeptools ont-modkit bioconductor-dmrcaller "
             "bioconductor-edger bioconductor-limma bioconductor-topGO").split()
    found = set()
    for env in sorted((ROOT / "workflow" / "envs").glob("*.yaml")):
        for name, version in re.findall(r"^  - ([\w.-]+)([^\s#]*)", env.read_text(), re.M):
            if name in tools:
                assert re.fullmatch(r"=\d[\w.]*", version), f"{env.name}: {name}{version}"
                found.add(name)
    assert found == set(tools)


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


def test_installed_copy_is_found_beside_the_script(prefix, tmp_path):
    """Whichever python3 runs it (another environment's first on PATH, or epicc
    started by its path): not looked for from sys.prefix."""
    proc = subprocess.run([sys.executable, str(prefix / "bin" / "epicc"), "init-profile", "slurm", "mine"],
                          cwd=tmp_path, env={**os.environ, "XDG_CONFIG_HOME": str(tmp_path / "xdg")},
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def _installed_module(prefix):
    loader = SourceFileLoader("epicc_cli_installed", str(prefix / "bin" / "epicc"))
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader(loader.name, loader))
    loader.exec_module(module)
    return module


def test_installed_copy_stays_in_the_folder_it_is_started_from(prefix, monkeypatch):
    """An EPICC source folder too, which has a workflow/Snakefile of its own."""
    monkeypatch.chdir(ROOT)
    installed = _installed_module(prefix)
    assert installed.find_repo_root() == prefix / "share" / "epicc"
    assert installed._is_installed_mode()
    assert epicc.find_repo_root() == ROOT and not epicc._is_installed_mode()


def _plan(share, cwd, *more):
    """The dry-run of the S. pombe test from an installed copy, with the
    default (relative) output folders."""
    if not (cwd / "tests").exists():
        (cwd / "tests").symlink_to(ROOT / "tests")
    proc = subprocess.run(
        ["snakemake", "-n", "--nolock", "--cores", "1", "--snakefile", str(share / "workflow" / "Snakefile"),
         "--workflow-profile", str(share / "profiles" / "default"),
         "--configfile", "tests/integration/data/test_options_pombe.yaml",
         "--config", "output_dir=results", "genome_dir=genomes", "sample_registration=off", *more],
        cwd=cwd, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    return proc.stdout + proc.stderr


def _files(plan, kinds):
    return [path for line in re.findall(rf"^    (?:{kinds}): (.+)$", plan, re.M) for path in line.split(", ")]


@pytest.mark.skipif(not shutil.which("snakemake"), reason="needs snakemake")
def test_installed_run_leaves_the_package_alone(prefix, tmp_path):
    """Results, genomes and logs go in the folder the run is started from: the
    package's folder may be read-only, and is shared by every project. And no
    job has an input there: Snakemake would rerun it once a new version is
    installed in another environment."""
    share = prefix / "share" / "epicc"
    plan = _plan(share, tmp_path)
    written = _files(plan, "output|log")
    assert any("/logs/" in path for path in written)
    outside = {path for path in written if not path.startswith(("results/", "genomes/"))}
    assert not outside, sorted(outside)[:10]
    read = {path for path in _files(plan, "input") if str(prefix) in path}
    assert not read, sorted(read)[:10]


RULE_FILES = [ROOT / "workflow" / "Snakefile", *sorted((ROOT / "workflow" / "rules").glob("*.smk"))]


def test_no_rule_writes_in_the_package():
    """The same for the rules the S. pombe run has no job of."""
    found = [f"{path.name}: {m}" for path in RULE_FILES
             for m in re.findall(r"REPO_FOLDER\W+(?:RESULTS|GENOMES|SAMPLES)_DIR.*", path.read_text())]
    assert not found, found


def test_no_package_path_in_params_or_inputs():
    """Snakemake reruns a job whose params or inputs changed, and the package's
    folder is another one in each environment: scripts are named in the shell
    text, or by their file name alone."""
    text = {path.name: path.read_text() for path in RULE_FILES}
    # every name that holds such a path, and the functions that give one
    names = {"REPO_FOLDER", "SCRIPTS_FOLDER"}
    for t in text.values():
        names |= set(re.findall(r"^(\w+) = os\.path\.join\(REPO_FOLDER", t, re.M))
        names |= {m.group(1) for m in re.finditer(r"^def (\w+)\(.*?(?=^\S)", t, re.M | re.S)
                  if re.search(r"os\.path\.join\((?:REPO|SCRIPTS)_FOLDER", m.group(0))}
    names = {n for n in names if not n.startswith("CONDA_ENV")}
    assert {"JASPAR_SCRIPT", "BG2BW"} <= names
    found, blocks = [], 0
    for name, t in text.items():
        for m in re.finditer(r"^( *)(params|input):\n((?:\1 +.*\n|\s*\n)+)", t, re.M):
            blocks += 1
            code = re.sub(r"#.*", "", m.group(3))
            found += [f"{name} {m.group(2)}: {line.strip()}" for line in code.splitlines()
                      if re.search(rf"\b(?:{'|'.join(names)}|resolve_repo_data)\b", line)]
    assert blocks > 200
    assert not found, found


@pytest.mark.skipif(not shutil.which("git"), reason="needs git")
def test_version_of_an_install_inside_a_repository(prefix, tmp_path):
    """An environment under a project kept in git: that project's commit is not EPICC's."""
    repo = tmp_path / "project"
    shutil.copytree(prefix, repo / "env", symlinks=True)
    git = ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run([*git, "init", "-q"], check=True)
    subprocess.run([*git, "commit", "-q", "--allow-empty", "-m", "x"], check=True)
    assert _epicc(repo / "env", tmp_path, "--version").stdout == f"epicc {epicc.VERSION}\n"


@pytest.mark.skipif(not shutil.which("git"), reason="needs git")
def test_version_in_a_git_hook(tmp_path, monkeypatch):
    """A hook's GIT_DIR names its own repository, not the clone epicc is in."""
    if not (ROOT / ".git").exists():
        pytest.skip("not a git clone")
    expected = epicc.version_text()
    git = ["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run([*git, "init", "-q"], check=True)
    subprocess.run([*git, "commit", "-q", "--allow-empty", "-m", "x"], check=True)
    monkeypatch.setenv("GIT_DIR", str(tmp_path / ".git"))
    monkeypatch.setenv("GIT_WORK_TREE", str(tmp_path))
    assert epicc.version_text() == expected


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
