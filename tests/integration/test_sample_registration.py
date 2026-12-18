"""Sample registration runs in the Snakefile's main process (UID cache step 2).

The pombe sheet with its SRA runs swapped for local FASTQ files, so no test
needs the network: registration on records them, an unreachable URL stops the
run before planning, offline refuses an unregistered one, and off skips it.
"""

import csv
import shutil

import pytest

from tests.integration.conftest import REPO_ROOT, run_snakemake_dryrun

OPTIONS = str(REPO_ROOT / "tests" / "integration" / "data" / "test_options_pombe.yaml")
SHEET = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_pombe.tsv"

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")


def local_sheet(tmp_path, drop_one=False, unreachable=False):
    """The pombe sheet reading local files; drop_one leaves one file missing,
    unreachable points the first sample at a URL nothing answers."""
    with open(SHEET) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for i, row in enumerate(rows):
        mates = ["R1", "R2"] if row["Read_layout"] == "PE" else ["R1"]
        paths = [tmp_path / f"s{i}_{m}.fastq.gz" for m in mates]
        for p in paths:
            if not (drop_one and i == 0):
                p.write_bytes(b"@r\nA\n+\nI\n" * (i + 1) + p.name.encode())
        row["Read_files"] = ",".join(str(p) for p in paths)
        if unreachable and i == 0:
            row["Read_files"] = ",".join(f"http://127.0.0.1:9/{p.name}" for p in paths)
    out = tmp_path / "sheet.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return str(out), len(rows)


def dryrun(sheet, mode):
    return run_snakemake_dryrun(
        REPO_ROOT, OPTIONS,
        extra_args=["--config", f"sample_file={sheet}", f"sample_registration={mode}"],
        timeout=300)


def test_registers_local_inputs(tmp_path):
    sheet, _ = local_sheet(tmp_path)
    res = dryrun(sheet, "on")
    assert res.returncode == 0, res.stderr[-3000:]
    assert "Registered" in res.stderr and ".epicc/manifest.json" in res.stderr


def test_unreachable_input_stops_the_run(tmp_path):
    # (A missing local file is caught before registration, by check_table.)
    sheet, _ = local_sheet(tmp_path, unreachable=True)
    res = dryrun(sheet, "on")
    assert res.returncode != 0
    assert "Sample inputs could not be registered" in res.stderr
    assert "could not reach http://127.0.0.1:9/s0_R1.fastq.gz" in res.stderr
    assert "sample_registration: off" in res.stderr


def test_off_needs_no_network(tmp_path):
    # an unreachable URL is keyed on its string, not probed
    sheet, _ = local_sheet(tmp_path, unreachable=True)
    res = dryrun(sheet, "off")
    assert res.returncode == 0, res.stderr[-3000:]
    assert "could not reach" not in res.stderr


def test_offline_refuses_unregistered_remote_inputs(tmp_path):
    sheet, _ = local_sheet(tmp_path, unreachable=True)
    res = dryrun(sheet, "offline")
    assert res.returncode != 0
    assert "never registered:\n  http://127.0.0.1:9/s0_R1.fastq.gz" in res.stderr
