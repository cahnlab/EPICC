"""Bisulfite mC in the sample cache: Bismark alignment and methylation
extraction run under <output_dir>/sample_cache/ as two jobs, a renamed sample
reuses both, and keep_cx_reports: false releases the cached CX report.

Plans the mC test sheet (local mock FASTQs) with registration off. dmC keeps
its own rules outside the cache.
"""

import re
import shutil
import subprocess

import pytest

from tests.integration.conftest import REPO_ROOT

OPTIONS = str(REPO_ROOT / "tests" / "integration" / "data" / "test_options_mC.yaml")
SHEET = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_mC.tsv"
G = "test_genome"
OLD, NEW = "WT_leaf_WGBS_rep1", "WT_leaf_WGBS_rep9"
_B32 = "[0-9a-z]{8}"

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")


def snakemake(tmp_path, sheet, *args, config=(), configfiles=()):
    cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
           "--nolock", "--cores", "1", "--configfile", OPTIONS, *configfiles,
           "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
           "sample_registration=off", f"sample_file={sheet}", *config, *args]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)


def plan(tmp_path, sheet, *targets, **kw):
    res = snakemake(tmp_path, sheet, "--dry-run", "--printshellcmds", "--", *targets, **kw)
    assert res.returncode == 0, res.stderr[-3000:] + res.stdout[-3000:]
    return res.stdout


def jobs(out):
    return set(re.findall(r"^rule (\w+):", out, flags=re.M))


def outputs(out):
    return [p.strip() for line in re.findall(r"^\s+output: (.*)$", out, flags=re.M)
            for p in line.split(",")]


def checkpoint(tmp_path, sid):
    return f"{tmp_path}/results/mC/chkpts/map_mC__{sid}__{G}.done"


@pytest.fixture
def sheets(tmp_path):
    a = tmp_path / "a.tsv"
    shutil.copy(SHEET, a)
    rows = []
    for line in SHEET.read_text().splitlines(keepends=True):
        f = line.split("\t")
        if f[0] == "WGBS" and f[3] == "rep1" and f[2] == "genotype:WT,tissue:leaf":
            f[3] = "rep9"
        rows.append("\t".join(f))
    b = tmp_path / "b.tsv"
    b.write_text("".join(rows))
    return a, b


def test_alignment_and_extraction_are_in_the_cache(tmp_path, sheets):
    out = plan(tmp_path, sheets[0], checkpoint(tmp_path, OLD))
    assert {"fetch_reads_pe", "trim_reads_pe", "align_bismark", "extract_bismark",
            "dispatch_mc_alignment"} <= jobs(out)
    assert not jobs(out) & {"get_fastq_pe", "process_fastq_pe"}
    paths = outputs(out)
    bam = [p for p in paths if p.endswith("/final.bam")]
    cx = [p for p in paths if p.endswith("/CX_report.txt.gz")]
    assert len(bam) == 1 and len(cx) == 1
    assert re.search(rf"/results/sample_cache/s{_B32}/t{_B32}/{G}/b{_B32}/final\.bam$", bam[0])
    assert re.search(rf"/b{_B32}/x{_B32}/CX_report\.txt\.gz$", cx[0])
    assert cx[0].startswith(bam[0].rsplit("/", 1)[0] + "/")


def fake_cache(tmp_path, out):
    """Fake every kept output of a plan except the results-side files, plus
    the cache logs; temp reads stay absent, as after a real run."""
    for p in outputs(out):
        if p.endswith(".fastq.gz") or ("/results/" in p and "/results/sample_cache/" not in p):
            continue
        path = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.name in ("Bisulfite_Genome",):
            path.mkdir(exist_ok=True)
        else:
            path.write_text("x")


def test_renamed_sample_reuses_alignment_and_extraction(tmp_path, sheets):
    a, b = sheets
    fake_cache(tmp_path, plan(tmp_path, a, checkpoint(tmp_path, OLD)))
    renamed = plan(tmp_path, b, checkpoint(tmp_path, NEW))
    assert jobs(renamed) == {"dispatch_mc_alignment"}, renamed

    res = snakemake(tmp_path, b, "--", checkpoint(tmp_path, NEW))
    assert res.returncode == 0, res.stderr[-3000:]
    for name in (f"mapped/final__{NEW}__{G}.bam",
                 f"methylcall/{NEW}__{G}.deduplicated.CX_report.txt.gz"):
        link = tmp_path / "results" / "mC" / name
        assert link.is_symlink(), name
        assert not link.readlink().is_absolute()
        assert link.read_text() == "x"


def test_buffer_size_is_not_in_the_digest(tmp_path, sheets):
    """--buffer_size sets the extractor's memory, not its output: changing it
    keeps the extraction directory; changing a real option does not."""
    base = [p for p in outputs(plan(tmp_path, sheets[0], checkpoint(tmp_path, OLD)))
            if p.endswith("/CX_report.txt.gz")]
    extra = tmp_path / "extra.yaml"
    extra.write_text('mC_mapping:\n  WGBS:\n    map_pe: "--maxins 1000"\n    map_se: ""\n'
                     '    process_pe: "--ignore_r2 2 --buffer_size 4G"\n'
                     '    process_se: "--buffer_size 4G"\n')
    out = plan(tmp_path, sheets[0], checkpoint(tmp_path, OLD), configfiles=(str(extra),))
    assert [p for p in outputs(out) if p.endswith("/CX_report.txt.gz")] == base
    assert "--buffer_size 4G" in out
    extra.write_text('mC_mapping:\n  WGBS:\n    map_pe: "--maxins 1000"\n    map_se: ""\n'
                     '    process_pe: "--ignore_r2 3 --buffer_size 16G"\n'
                     '    process_se: "--buffer_size 16G"\n')
    out = plan(tmp_path, sheets[0], checkpoint(tmp_path, OLD), configfiles=(str(extra),))
    changed = [p for p in outputs(out) if p.endswith("/CX_report.txt.gz")]
    assert changed and changed != base
    # the alignment is untouched by an extraction option
    assert [p for p in outputs(out) if p.endswith("/final.bam")] == \
        [p for p in outputs(plan(tmp_path, sheets[0], checkpoint(tmp_path, OLD)))
         if p.endswith("/final.bam")]


def test_keep_cx_reports_false_releases_the_cached_cx(tmp_path, sheets):
    """After a successful run, the cached CX report behind a link that was
    made and is gone again is deleted; the BAM it came from stays."""
    a, _ = sheets
    out = plan(tmp_path, a, checkpoint(tmp_path, OLD))
    fake_cache(tmp_path, out)
    cx = tmp_path / next(p for p in outputs(out) if p.endswith("/CX_report.txt.gz")).split(
        str(tmp_path) + "/", 1)[1]
    config = ("keep_intermediates=custom", "keep_cx_reports=False")
    res = snakemake(tmp_path, a, "--", checkpoint(tmp_path, OLD), config=config)
    assert res.returncode == 0, res.stderr[-3000:]
    link = tmp_path / "results" / "mC" / "methylcall" / f"{OLD}__{G}.deduplicated.CX_report.txt.gz"
    assert link.is_symlink() and (cx.parent / "linked").exists()
    link.unlink()

    report = f"{tmp_path}/results/mC/reports/trim_pe__{OLD}.json"
    res = snakemake(tmp_path, a, "--", report, config=config)
    assert res.returncode == 0, res.stderr[-3000:]
    assert f"Removed {cx} (keep_cx_reports: false)" in res.stderr
    assert not cx.exists()
    assert (cx.parent / "splitting.txt").exists()
    assert (cx.parent.parent / "final.bam").exists()


def test_dmc_stays_outside_the_cache(tmp_path, sheets):
    out = plan(tmp_path, sheets[0], f"{tmp_path}/results/mC/dmc/pileup__WT_leaf_dmC_rep1__{G}.bedmethyl.gz")
    assert "get_dmc_input" in jobs(out)
    assert not jobs(out) & {"fetch_reads_se", "align_bismark", "extract_bismark"}
    assert not any("/sample_cache/" in p for p in outputs(out))
