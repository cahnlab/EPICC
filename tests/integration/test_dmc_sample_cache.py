"""dmC (modBAM / bedMethyl) in the sample cache: the input is fetched once
per UID; each genome gets an aligned modBAM and its modkit pileup, or the
validated bedMethyl, then a CX report, each under its own digest. A renamed
sample reuses all of it, a setting reruns only its own step and what follows,
and keep_dmc_intermediates: false releases the aligned modBAM.

Plans the mC test sheet (local mock inputs) with registration off.
"""

import gzip
import re
import shutil
import subprocess

import pytest

from tests.integration.conftest import REPO_ROOT

OPTIONS = str(REPO_ROOT / "tests" / "integration" / "data" / "test_options_mC.yaml")
SHEET = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_mC.tsv"
G = "test_genome"
MODBAM, BEDMETHYL = "WT_leaf_dmC_rep1", "WT_root_dmC_rep1"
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


def cx_link(tmp_path, sid):
    return f"{tmp_path}/results/mC/dmc/cx_report__{sid}__{G}.CX_report.txt.gz"


def rel(tmp_path, p):
    return tmp_path / p.split(str(tmp_path) + "/", 1)[1]


def cached(out, name):
    return next(p for p in outputs(out) if p.endswith("/" + name))


@pytest.fixture
def sheets(tmp_path):
    """The mC sheet, and a copy with the two dmC samples renamed (rep1 -> rep9)."""
    a = tmp_path / "a.tsv"
    shutil.copy(SHEET, a)
    rows = []
    for line in SHEET.read_text().splitlines(keepends=True):
        f = line.split("\t")
        if f[0] == "dmC" and f[3] == "rep1" and f[2] in ("genotype:WT,tissue:leaf",
                                                        "genotype:WT,tissue:root"):
            f[3] = "rep9"
        rows.append("\t".join(f))
    b = tmp_path / "b.tsv"
    b.write_text("".join(rows))
    return a, b


def fake_cache(tmp_path, out):
    """Fake every kept cache output, genome file and the modkit binary of a
    plan; the temp input and the results side stay absent, as after a real
    run."""
    for p in outputs(out):
        if "/input." in p or ("/results/" in p and "/results/sample_cache/" not in p
                              and "/results/.epicc/bin/" not in p):
            continue
        path = rel(tmp_path, p)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.name == "Bisulfite_Genome":
            path.mkdir(exist_ok=True)
        else:
            path.write_text("x")


def test_modbam_aligns_piles_up_and_converts_in_the_cache(tmp_path, sheets):
    out = plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM))
    assert {"fetch_dmc_input", "prepare_modbam", "pileup_modbam", "convert_dmc_cx",
            "dispatch_dmc"} <= jobs(out)
    assert not jobs(out) & {"import_bedmethyl", "align_bismark", "fetch_reads_se"}
    cx = cached(out, "CX_report.txt.gz")
    assert re.search(rf"/sample_cache/s{_B32}/{G}/m{_B32}/p{_B32}/c{_B32}/CX_report\.txt\.gz$", cx)
    assert re.search(rf"/sample_cache/s{_B32}/input\.bam$", cached(out, "input.bam"))


def test_modkit_is_the_env_s_and_the_conversion_is_labelled_by_uid(tmp_path, sheets):
    """modkit is called by name, from the rule's env, and the conversion is
    labelled by UID, not by the input path as the sheet spells it."""
    out = plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM))
    assert re.search(r"^\s+modkit pileup --threads", out, flags=re.M), out
    uid = re.search(rf"/sample_cache/(s{_B32})/", cached(out, "CX_report.txt.gz")).group(1)
    assert f'"{uid} (epicc cache status names its samples)"' in out
    assert "dmc_sample1" not in out[out.index("rule convert_dmc_cx:"):]


def test_bedmethyl_is_imported_without_alignment(tmp_path, sheets):
    out = plan(tmp_path, sheets[0], cx_link(tmp_path, BEDMETHYL))
    assert {"fetch_dmc_input", "import_bedmethyl", "convert_dmc_cx", "dispatch_dmc"} <= jobs(out)
    assert not jobs(out) & {"prepare_modbam", "pileup_modbam", "summarize_modbam"}
    cx = cached(out, "CX_report.txt.gz")
    assert re.search(rf"/sample_cache/s{_B32}/{G}/i{_B32}/c{_B32}/CX_report\.txt\.gz$", cx)


def test_renamed_samples_rerun_nothing_in_the_cache(tmp_path, sheets):
    a, b = sheets
    targets = [cx_link(tmp_path, s) for s in (MODBAM, BEDMETHYL)]
    fake_cache(tmp_path, plan(tmp_path, a, *targets))
    renamed = plan(tmp_path, b, *[t.replace("_rep1__", "_rep9__") for t in targets])
    assert jobs(renamed) == {"dispatch_dmc"}, renamed


def test_contexts_rerun_only_the_conversion(tmp_path, sheets):
    out = plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM))
    fake_cache(tmp_path, out)
    cg = plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM),
              config=('methylation_contexts=["CG"]',))
    assert jobs(cg) == {"convert_dmc_cx", "dispatch_dmc"}, cg
    assert cached(cg, "CX_report.txt.gz") != cached(out, "CX_report.txt.gz")
    assert '"CG" "' in cg   # the conversion keeps only CG


@pytest.mark.parametrize("given", ["options file", "command line"])
def test_combine_mods_reruns_pileup_not_alignment(tmp_path, sheets, given):
    """Off in either place: a value under another option comes as text from --config."""
    fake_cache(tmp_path, plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM)))
    extra = tmp_path / "extra.yaml"
    extra.write_text("dmc_methylation:\n  pileup:\n    combine_mods: false\n")
    how = ({"configfiles": (str(extra),)} if given == "options file"
           else {"config": ("dmc_methylation={pileup: {combine_mods: false}}",)})
    out = plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM), **how)
    assert jobs(out) == {"pileup_modbam", "convert_dmc_cx", "dispatch_dmc"}, out
    assert "--combine-mods" not in out


def test_input_named_bam_holding_bedmethyl_fails_at_fetch(tmp_path):
    """The route comes from the name; fetch_dmc_input stops when the content
    is the other kind."""
    wrong = tmp_path / "wrong.bam"
    with gzip.open(wrong, "wt") as fh:
        fh.write("chr1\t10\t11\tm\t5\t+\t10\t11\t255,0,0\t5\t40.0\t2\t3\t0\t0\t0\t0\t0\n")
    sheet = tmp_path / "s.tsv"
    lines = SHEET.read_text().splitlines(keepends=True)
    row = next(l for l in lines if l.startswith("dmC") and "rep1" in l and "tissue:leaf" in l)
    f = row.split("\t")
    f[4] = str(wrong)
    sheet.write_text(lines[0] + "\t".join(f))
    out = plan(tmp_path, sheet, cx_link(tmp_path, MODBAM))
    fetched = cached(out, "input.bam")
    res = snakemake(tmp_path, sheet, "--", fetched)
    assert res.returncode != 0
    log = rel(tmp_path, fetched).parent / "logs" / "fetch_dmc.bam.log"
    assert "named as a modBAM but holds a bedMethyl" in log.read_text()


def test_aligned_modbam_is_released_unless_kept(tmp_path, sheets):
    """keep_dmc_intermediates: false: no results links to the pileup or the
    aligned modBAM, and onsuccess deletes the aligned modBAM from the cache
    once the CX report is linked. The pileup stays, so a methylation_contexts
    change afterwards reruns only the conversion."""
    a, _ = sheets
    out = plan(tmp_path, a, cx_link(tmp_path, MODBAM))
    fake_cache(tmp_path, out)
    pileup = rel(tmp_path, cached(out, "pileup.bedmethyl.gz"))
    bam = rel(tmp_path, cached(out, "aligned.bam"))
    cx = rel(tmp_path, cached(out, "CX_report.txt.gz"))
    res = snakemake(tmp_path, a, "--", cx_link(tmp_path, MODBAM))
    assert res.returncode == 0, res.stderr[-3000:]
    assert f"Removed {bam} (keep_dmc_intermediates: false)" in res.stderr
    assert not bam.exists() and not (bam.parent / "aligned.bam.bai").exists()
    assert pileup.exists() and cx.exists() and (bam.parent / "read_counts.txt").exists()
    cg = plan(tmp_path, a, cx_link(tmp_path, MODBAM), config=('methylation_contexts=["CG"]',))
    assert jobs(cg) == {"convert_dmc_cx", "dispatch_dmc"}, cg


def test_kept_intermediates_are_linked(tmp_path, sheets):
    a, _ = sheets
    config = ("keep_intermediates=custom", "keep_dmc_intermediates=True")
    out = plan(tmp_path, a, f"{tmp_path}/results/mC/dmc/aligned__{MODBAM}__{G}.bam",
               f"{tmp_path}/results/mC/dmc/pileup__{BEDMETHYL}__{G}.bedmethyl.gz", config=config)
    assert {"link_dmc_aligned", "link_dmc_pileup"} <= jobs(out)


@pytest.mark.parametrize("config,kept", [
    (("keep_intermediates=standard", "keep_dmc_inputs=True"), False),
    (("keep_intermediates=none",), False),
    (("keep_intermediates=all",), True),
    (("keep_intermediates=custom",), False),
    (("keep_intermediates=custom", "keep_dmc_inputs=True"), True),
])
def test_downloaded_inputs_follow_the_tier(tmp_path, sheets, config, kept):
    """all keeps the dmC inputs, standard and none don't, custom asks the switch."""
    out = plan(tmp_path, sheets[0], cx_link(tmp_path, MODBAM), config=config)
    assert "fetch_dmc_input" in jobs(out)
    removed = re.findall(r"^Would remove temporary output (\S+/input\.bam)$", out, flags=re.M)
    assert bool(removed) is not kept, out[-1500:]
