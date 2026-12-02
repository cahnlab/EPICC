"""The UID tree (dev/docs/sample-uid-cache.md, step 3): ChIP work runs under
<output_dir>/sample_cache/, and a renamed sample reuses it.

Plans the pombe sheet with registration off (no network), fakes the outputs
of one sample's tree jobs, then renames the sample and checks that only the
link jobs are planned: no download, trimming or alignment.
"""

import re
import shutil
import subprocess

import pytest

from tests.integration.conftest import REPO_ROOT

OPTIONS = str(REPO_ROOT / "tests" / "integration" / "data" / "test_options_pombe.yaml")
SHEET = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_pombe.tsv"
OLD, NEW = "WT_ChIP_Input_rep1", "WT_ChIP_Input_rep9"

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")


def snakemake(tmp_path, sheet, *args, config=()):
    cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
           "--nolock", "--cores", "1", "--configfile", OPTIONS,
           "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
           "sample_registration=off", f"sample_file={sheet}", *config, *args]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)


def plan(tmp_path, sheet, target):
    res = snakemake(tmp_path, sheet, "--dry-run", "--", target)
    assert res.returncode == 0, res.stderr[-3000:] + res.stdout[-3000:]
    return res.stdout


def jobs(out):
    return set(re.findall(r"^rule (\w+):", out, flags=re.M))


def outputs(out):
    return [p.strip() for line in re.findall(r"^\s+output: (.*)$", out, flags=re.M)
            for p in line.split(",")]


@pytest.fixture
def sheets(tmp_path):
    a = tmp_path / "a.tsv"
    shutil.copy(SHEET, a)
    rows = []
    for line in SHEET.read_text().splitlines(keepends=True):
        f = line.split("\t")
        if f[6] == "Input" and f[3] == "rep1" and f[2] == "genotype:WT":
            f[3] = "rep9"
        rows.append("\t".join(f).replace(OLD, NEW))
    b = tmp_path / "b.tsv"
    b.write_text("".join(rows))
    return a, b


def checkpoint(tmp_path, sid):
    return f"{tmp_path}/results/ChIP/chkpts/map_ChIP__{sid}__Spombe.done"


def test_alignment_is_in_the_uid_tree(tmp_path, sheets):
    out = plan(tmp_path, sheets[0], checkpoint(tmp_path, OLD))
    assert {"fetch_reads_se", "trim_reads_se", "align_chip", "dispatch_final_bam"} <= jobs(out)
    bam = [p for p in outputs(out) if p.endswith("/final.bam")]
    assert len(bam) == 1
    assert re.search(r"/results/sample_cache/s[0-9a-z]{8}/t[0-9a-z]{8}/Spombe/a[0-9a-z]{8}/final\.bam$",
                     bam[0]), bam[0]


def fake_tree(tmp_path, out):
    """Fake every kept output of a plan except the results-side links,
    oldest first (genome, then tree), plus the tree logs. Temp reads stay
    absent, as after a real run."""
    for p in outputs(out):
        if p.endswith(".fastq.gz") or "/results/ChIP/" in p:
            continue
        path = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.name.endswith("index"):
            path.mkdir(exist_ok=True)
        else:
            path.write_text("x")
    for suffix, log in (("/raw__R0.fastq.gz", "fetch_se.log"),
                        ("/trim_se.json", "trim_se.log"), ("/final.bam", "align.log")):
        p = next(p for p in outputs(out) if p.endswith(suffix))
        logs = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
        logs = logs.parent / "logs"
        logs.mkdir(parents=True, exist_ok=True)
        (logs / log).write_text("")


def test_renamed_sample_reuses_its_alignment(tmp_path, sheets):
    a, b = sheets
    fake_tree(tmp_path, plan(tmp_path, a, checkpoint(tmp_path, OLD)))

    renamed = plan(tmp_path, b, checkpoint(tmp_path, NEW))
    assert jobs(renamed) == {"dispatch_final_bam"}, renamed

    res = snakemake(tmp_path, b, "--", checkpoint(tmp_path, NEW))
    assert res.returncode == 0, res.stderr[-3000:]
    link = tmp_path / "results" / "ChIP" / "mapped" / f"final__{NEW}__Spombe.bam"
    assert link.is_symlink()
    target = link.readlink()
    assert not target.is_absolute() and str(target).startswith("../../sample_cache/s")
    assert link.read_text() == "x"


def test_a_changed_trim_setting_reruns_from_download(tmp_path, sheets):
    a, _ = sheets
    base = outputs(plan(tmp_path, a, checkpoint(tmp_path, OLD)))
    q = tmp_path / "q.yaml"
    q.write_text("quality_threshold:\n  ChIP: 25\n  RNA: 20\n  mC: 20\n  sRNA: 20\n  ATAC: 20\n")
    res = subprocess.run(
        ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"), "--nolock",
         "--cores", "1", "--configfile", OPTIONS, str(q),
         "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
         "sample_registration=off", f"sample_file={a}", "--dry-run", "--",
         checkpoint(tmp_path, OLD)],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-3000:]
    changed = outputs(res.stdout)
    tdig = lambda paths: {re.search(r"/(t[0-9a-z]{8})/", p).group(1)
                          for p in paths if re.search(r"/(t[0-9a-z]{8})/", p)}
    assert tdig(base) and tdig(changed) and tdig(base) != tdig(changed)
    # the download has no digest, so it is the same file
    raw = lambda paths: [p for p in paths if p.endswith("/raw__R0.fastq.gz")]
    assert raw(base) == raw(changed)


NOKEEP = ("keep_intermediates=custom", "keep_final_bams=False")


def faked(tmp_path, sheet):
    out = plan(tmp_path, sheet, checkpoint(tmp_path, OLD))
    fake_tree(tmp_path, out)
    bam = next(p for p in outputs(out) if p.endswith("/final.bam"))
    return tmp_path / bam.split(str(tmp_path) + "/", 1)[1]


def test_keep_final_bams_false_releases_the_tree_bam(tmp_path, sheets):
    """After a successful run, the onsuccess handler deletes the tree BAM
    behind a final__ link that was made (dispatch_final_bam's marker) and is
    gone again (Snakemake removes it as a temp file; here the test does). A
    later plan does not realign: the align job's other outputs still satisfy
    the reports that read them."""
    a, _ = sheets
    tree_bam = faked(tmp_path, a)
    # make the link for real (a target keeps its temp outputs), then drop it
    res = snakemake(tmp_path, a, "--", checkpoint(tmp_path, OLD), config=NOKEEP)
    assert res.returncode == 0, res.stderr[-3000:]
    link = tmp_path / "results" / "ChIP" / "mapped" / f"final__{OLD}__Spombe.bam"
    assert link.is_symlink() and (tree_bam.parent / "linked").exists()
    link.unlink()
    link.with_name(link.name + ".bai").unlink()

    report = f"{tmp_path}/results/ChIP/reports/bt2_se__{OLD}__Spombe.txt"
    res = snakemake(tmp_path, a, "--", report, config=NOKEEP)
    assert res.returncode == 0, res.stderr[-3000:]
    assert f"Removed {tree_bam} (keep_final_bams: false)" in res.stderr
    assert not tree_bam.exists() and not (tree_bam.parent / "final.bam.bai").exists()
    assert (tree_bam.parent / "flagstat.txt").exists()

    stats = f"{tmp_path}/results/ChIP/reports/summary_ChIP_SE_mapping_stats_{OLD}__Spombe.txt"
    later = snakemake(tmp_path, a, "--dry-run", "--", report, stats, config=NOKEEP)
    assert later.returncode == 0, later.stderr[-3000:]
    assert not jobs(later.stdout) & {"fetch_reads_se", "trim_reads_se", "align_chip",
                                     "dispatch_final_bam"}, later.stdout


def test_keep_final_bams_false_keeps_a_bam_never_linked(tmp_path, sheets):
    """A BAM whose link was never made (its run failed before the link job)
    is kept for the next run, even after a successful run that did not
    need it."""
    a, _ = sheets
    tree_bam = faked(tmp_path, a)
    report = f"{tmp_path}/results/ChIP/reports/bt2_se__{OLD}__Spombe.txt"
    res = snakemake(tmp_path, a, "--", report, config=NOKEEP)
    assert res.returncode == 0, res.stderr[-3000:]
    assert tree_bam.exists()


def test_keep_final_bams_true_releases_nothing(tmp_path, sheets):
    a, _ = sheets
    out = plan(tmp_path, a, checkpoint(tmp_path, OLD))
    fake_tree(tmp_path, out)
    report = f"{tmp_path}/results/ChIP/reports/bt2_se__{OLD}__Spombe.txt"
    res = snakemake(tmp_path, a, "--", report)
    assert res.returncode == 0, res.stderr[-3000:]
    assert next(p for p in outputs(out) if p.endswith("/final.bam"))
    assert all((tmp_path / p.split(str(tmp_path) + "/", 1)[1]).exists()
               for p in outputs(out) if p.endswith("/final.bam"))
