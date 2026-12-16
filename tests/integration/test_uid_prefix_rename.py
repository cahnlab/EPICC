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
