"""A changed uid_prefix_length renames the UID tree without rerunning
anything (uid_rename.py, §11.2 of dev/docs/sample-uid-cache.md).

A small workflow shaped like the pipeline's: a cache job under
sample_cache/<UID>/ whose params name the UID, a link job that links it into
the results tree by a relative path (a param, as dispatch_final_bam has), and a
job reading the link. It is run for real; after the rename, a dry-run with the
new UID has nothing to do. Without the rewrite of Snakemake's records the
link job and everything after it would run again, which the control checks.
Then the pipeline itself: a pombe dry-run at a new uid_prefix_length only
reports the rename, which the next real run does.
"""

import json
import os
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from tests.integration.conftest import REPO_ROOT
from tests.integration.test_sample_registration import OPTIONS, local_sheet

sys.path.insert(0, str(REPO_ROOT / "workflow" / "scripts"))
import uid_rename  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")

SNAKEFILE = textwrap.dedent('''
    import os
    UID = config["uid"]
    rule all:
        input: "out/ChIP/count__a.txt"
    rule cache:
        output: "out/sample_cache/{uid}/t1/final.bam"
        params: label=lambda wc: wc.uid
        shell: "echo data > {output}"
    rule link:
        input: f"out/sample_cache/{UID}/t1/final.bam"
        output: "out/ChIP/final__a.bam"
        params: target=os.path.relpath(f"out/sample_cache/{UID}/t1/final.bam", "out/ChIP")
        shell: "ln -sfn {params.target} {output}"
    rule count:
        input: "out/ChIP/final__a.bam"
        output: "out/ChIP/count__a.txt"
        shell: "wc -c < {input} > {output}"
''')


def _snakemake(wd, uid, *args):
    return subprocess.run(
        ["snakemake", "--cores", "1", "--config", f"uid={uid}", *args],
        cwd=wd, capture_output=True, text=True, timeout=300)


def _made(wd):
    res = _snakemake(wd, "sabcde", "--dry-run")
    assert res.returncode == 0, res.stderr[-2000:]
    return res.stdout + res.stderr


@pytest.fixture
def ran(tmp_path):
    (tmp_path / "Snakefile").write_text(SNAKEFILE)
    res = _snakemake(tmp_path, "sabc")
    assert res.returncode == 0, res.stderr[-2000:]
    assert "Nothing to be done" in _snakemake(tmp_path, "sabc", "--dry-run").stdout
    return tmp_path


def test_nothing_reruns_after_the_rename(ran):
    notes = uid_rename.rename_uids(str(ran / "out"), {"sabc": "sabcde"}, str(ran))
    assert notes and "renamed 1 folder(s)" in notes[0]
    assert (ran / "out" / "ChIP" / "final__a.bam").read_text() == "data\n"
    assert "Nothing to be done" in _made(ran)


def test_control_without_the_records_the_links_rerun(ran):
    plan = {"sabc": "sabcde"}
    uid_rename.rename_folders(str(ran / "out"), plan)
    uid_rename.relink(str(ran / "out"), plan)
    out = _made(ran)
    assert "Nothing to be done" not in out
    assert "link" in out and "count" in out


def test_pipeline_dryrun_reports_the_rename(tmp_path):
    """A dry-run (as epicc validate runs, beside live runs) renames nothing:
    it plans with the current UIDs and says what the next run renames."""
    sheet, _ = local_sheet(tmp_path)
    out = tmp_path / "results"

    def dryrun(prefix):
        return subprocess.run(
            ["snakemake", "--dry-run", "--quiet", "progress", "--nolock",
             "--configfile", OPTIONS, "--config", f"output_dir={out}",
             f"genome_dir={tmp_path / 'genomes'}", f"sample_file={sheet}",
             "sample_registration=on", f"uid_prefix_length={prefix}", "--cores", "1"],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=600)

    res = dryrun(8)
    assert res.returncode == 0, res.stderr[-3000:]
    manifest = out / ".epicc" / "manifest.json"
    old = sorted({e["uid"] for e in json.loads(manifest.read_text())["samples"].values()})
    for uid in old:
        (out / "sample_cache" / uid / "t1").mkdir(parents=True)
    res = dryrun(10)
    assert res.returncode == 0, res.stderr[-3000:]
    assert f"renames {len(old)} folder(s)" in res.stderr
    assert json.loads(manifest.read_text())["uid_prefix_length"] == 8
    assert sorted(os.listdir(out / "sample_cache")) == old


def test_bad_hash_setting_has_no_network_hint(tmp_path):
    sheet, _ = local_sheet(tmp_path)
    res = subprocess.run(
        ["snakemake", "--dry-run", "--nolock", "--configfile", OPTIONS, "--config",
         f"output_dir={tmp_path / 'results'}", f"genome_dir={tmp_path / 'genomes'}",
         f"sample_file={sheet}", "hash_local_inputs=sometimes", "--cores", "1"],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=600)
    assert res.returncode != 0
    assert "hash_local_inputs must be true or false" in res.stderr
    assert "sample_registration: off uses no network" not in res.stderr


def test_real_run_renames_through_the_snakefile(tmp_path):
    """A run that executes (here one with nothing to do) renames the tree
    when uid_prefix_length changes, and records its working directory."""
    sheet, _ = local_sheet(tmp_path)
    out, wd = tmp_path / "results", tmp_path / "wd"
    wd.mkdir()
    # check_fasta's output, made beforehand: a run with nothing to do
    fasta = tmp_path / "genomes" / "Spombe" / "Spombe.fa"
    fasta.parent.mkdir(parents=True)
    fasta.write_text(">I\nACGT\n")

    def run(prefix, *flags):
        return subprocess.run(
            ["snakemake", *flags, "--nolock", "--quiet", "progress",
             "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
             "--directory", str(wd), "--configfile", OPTIONS,
             "--config", f"output_dir={out}", f"genome_dir={tmp_path / 'genomes'}",
             f"sample_file={sheet}", f"repo_folder={REPO_ROOT}",
             "sample_registration=on", f"uid_prefix_length={prefix}",
             "--cores", "1", "--", str(fasta)],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=600)

    res = run(8)
    assert res.returncode == 0, res.stderr[-3000:]
    manifest = out / ".epicc" / "manifest.json"
    m = json.loads(manifest.read_text())
    assert m["workdirs"] == [str(wd)]
    old = {e["digest"]: e["uid"] for e in m["samples"].values()}
    for uid in old.values():
        (out / "sample_cache" / uid / "t1").mkdir(parents=True)
    res = run(10, "--list-rules")              # lists only: renames nothing
    assert res.returncode == 0, res.stderr[-3000:]
    assert sorted(os.listdir(out / "sample_cache")) == sorted(old.values())
    res = run(10)
    assert res.returncode == 0, res.stderr[-3000:]
    assert "uid_prefix_length changed: renamed" in res.stderr
    m = json.loads(manifest.read_text())
    assert m["uid_prefix_length"] == 10
    assert sorted(os.listdir(out / "sample_cache")) == sorted("s" + d[:10] for d in old)


def test_moved_dmc_input_keeps_its_link(tmp_path):
    """A kept dmC input link left dangling by a moved file is pointed at the
    file's new place (same content, same UID), its own times kept."""
    import csv
    src = REPO_ROOT / "tests/integration/data/mock_inputs/bedmethyl_sample1.bed.gz"
    moved = tmp_path / "moved.bed.gz"
    shutil.copyfile(src, moved)
    with open(REPO_ROOT / "tests/integration/data/test_samples_mC.tsv") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["Read_files"].endswith("bedmethyl_sample1.bed.gz")]
    rows[0]["Read_files"] = str(moved)
    sheet = tmp_path / "sheet.tsv"
    with open(sheet, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    out = tmp_path / "results"
    options = str(REPO_ROOT / "tests/integration/data/test_options_mC.yaml")

    def dryrun():
        return subprocess.run(
            ["snakemake", "--dry-run", "--quiet", "progress", "--nolock",
             "--configfile", options, "--config", f"output_dir={out}",
             f"genome_dir={tmp_path / 'genomes'}", f"sample_file={sheet}",
             "sample_registration=on", "--cores", "1"],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=600)

    res = dryrun()
    assert res.returncode == 0, res.stderr[-3000:]
    uid = next(iter(json.loads((out / ".epicc" / "manifest.json").read_text())
                    ["samples"].values()))["uid"]
    link = out / "sample_cache" / uid / "input.bedmethyl.gz"
    link.parent.mkdir(parents=True)
    os.symlink(str(tmp_path / "gone.bed.gz"), link)
    os.utime(link, ns=(1_000_000_000, 1_000_000_000), follow_symlinks=False)
    res = dryrun()
    assert res.returncode == 0, res.stderr[-3000:]
    assert os.readlink(link) == os.path.realpath(moved)
    assert os.lstat(link).st_mtime_ns == 1_000_000_000
