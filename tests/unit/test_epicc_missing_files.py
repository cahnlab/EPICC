"""A sample sheet or options file that isn't there, or a folder given for one,
stops every subcommand with one line that names it, never a traceback. The same
for a sheet named in the options file."""

import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from sample_sheet import read_sample_sheet  # noqa: E402

RUN = ("run", "--cores", "1")
BROWSER = ("output", "--plot-type", "browser", "--input-file", "{bed}", "--ref-genome", "G", "--env", "ChIP")


def _error(tmp_path, *argv):
    (tmp_path / "folder").mkdir()
    (tmp_path / "r.bed").write_text("chr1\t1\t100\tr\n")
    (tmp_path / "missing.yaml").write_text(f"sample_file: {tmp_path}/none.tsv\n")
    (tmp_path / "is_folder.yaml").write_text(f"sample_file: {tmp_path}/folder\n")
    argv = [a.format(bed=tmp_path / "r.bed", d=tmp_path) for a in argv]
    # the version check of the subcommands that run Snakemake, passed without it
    code = ("import runpy, sys; from importlib.machinery import SourceFileLoader as L; import importlib.util as u\n"
            f"l = L('epicc_cli', {str(REPO / 'epicc')!r}); m = u.module_from_spec(u.spec_from_loader('epicc_cli', l))\n"
            "l.exec_module(m); m.check_snakemake_version = lambda: None\n"
            f"sys.argv = ['epicc', *{argv!r}]; sys.exit(m.main())")
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=tmp_path)
    assert proc.returncode != 0
    assert "Traceback" not in proc.stderr, proc.stderr[-2000:]
    return proc.stderr


@pytest.mark.parametrize("command", [
    ("register",), ("validate",), RUN, BROWSER, ("cache", "status"), ("clean", "--tmp")], ids=lambda c: c[0])
def test_a_folder_for_the_options_file(tmp_path, command):
    assert _error(tmp_path, *command, "--options", "{d}/folder") == (
        f"Error: Options file {tmp_path}/folder is a folder, not a file.\n")


@pytest.mark.parametrize("given,said", [
    ("folder", "Error: Sample file {d}/folder is a folder, not a file."), ("none.tsv", "Sample file not found: {d}/none.tsv")])
@pytest.mark.parametrize("command", [("register",), ("validate",), RUN, BROWSER], ids=lambda c: c[0])
def test_a_sheet_that_is_no_file(tmp_path, command, given, said):
    assert said.format(d=tmp_path) in _error(tmp_path, *command, "--samples", "{d}/" + given)


@pytest.mark.parametrize("given,said", [
    ("is_folder", "Error: Sample file {d}/folder is a folder, not a file."),
    ("missing", "Sample file not found: {d}/none.tsv")])
@pytest.mark.parametrize("command", ["register", "validate"])
def test_a_sheet_of_the_options_file(tmp_path, command, given, said):
    assert said.format(d=tmp_path) in _error(tmp_path, command, "--options", "{d}/" + given + ".yaml")


def test_the_reader_says_it_to_the_workflow(tmp_path):
    """The Snakefile prints a ValueError of the reader as one line."""
    with pytest.raises(ValueError, match="is a folder, not a file"):
        read_sample_sheet(str(tmp_path))
    with pytest.raises(ValueError, match="Sample file not found"):
        read_sample_sheet(str(tmp_path / "none.tsv"))
