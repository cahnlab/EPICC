"""dmC cache rules (sample_tree.smk): what they depend on, and prepare_modbam's
shell run on synthetic BAMs.

The cache rules must not rerun when nothing about the data or settings
changed. Snakemake reruns a job whose params or set of input files changed,
so a path into the checkout as a param or input reran the cached modBAM
preparation, pileup and CX conversion whenever the checkout moved or epicc
was reinstalled, and the input's path as the sheet spells it reran the
conversion when the same file was written another way.
"""

import ast
import gzip
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
# the cache rules: sample_tree.smk, and the per-replicate tracks
TREE = "".join((REPO / "workflow" / "rules" / f).read_text()
               for f in ("sample_tree.smk", "sample_tracks.smk"))
SNAKEFILE = (REPO / "workflow" / "Snakefile").read_text()

# Everything in the sample cache: none may hold a path into the checkout.
TREE_RULES = re.findall(r"^rule (\w+):", TREE, re.M)


def _rule(name):
    start = TREE.index(f"rule {name}:")
    nxt = re.search(r"^(?:rule|checkpoint|# ---) ", TREE[start + 1:], re.M)
    return TREE[start:start + 1 + nxt.start()] if nxt else TREE[start:]


def _block(rule, key):
    """The text of one directive (params:, input:) of a rule."""
    m = re.search(rf"^    {key}:\n((?:        .*\n|\s*\n)*)", _rule(rule), re.M)
    return m.group(1) if m else ""


@pytest.mark.parametrize("rule", TREE_RULES)
def test_no_checkout_path_in_params_or_inputs(rule):
    for key in ("params", "input"):
        text = _block(rule, key)
        for name in ("REPO_FOLDER", "DMC_VALIDATE", "BEDMETHYL_TO_CX", "BG2BW", "scripts", "workflow"):
            assert name not in text, f"{rule} {key} names {name}:\n{text}"


def test_modkit_version_is_the_one_of_the_env():
    """MODKIT_VERSION is a setting of the pileup digest: it names the version
    epibutton_mc.yaml installs."""
    env = (REPO / "workflow" / "envs" / "epibutton_mc.yaml").read_text()
    pinned = re.search(r"^\s*- ont-modkit=(\S+)$", env, re.M).group(1)
    assert f'MODKIT_VERSION = "{pinned}"' in SNAKEFILE


@pytest.mark.parametrize("combine, options", [
    (True, "--combine-mods --modified-bases C"), (False, "--modified-bases 5mC")])
def test_pileup_names_the_modified_bases(combine, options):
    """modkit refuses to run unless told which modified bases to count."""
    m = re.search(r"mods = (.*?),\n", _block("pileup_modbam", "params"), re.S)
    settings = {"_settings": lambda digest, key: {"combine_mods": combine}[key]}
    got = eval(m.group(1), settings)(SimpleNamespace(pdig="d"))
    assert got == options
    assert "{params.mods}" in _shell("pileup_modbam")


def test_conversion_label_is_the_uid_not_the_path():
    params = _block("convert_dmc_cx", "params")
    assert "UID_SOURCE" not in params
    assert "pdir.split('/')[0]" in params


# --- prepare_modbam's shell ---------------------------------------------------

SAMTOOLS = shutil.which("samtools")


def _shell(rule):
    """The shell text as Snakemake sees it: the Python string literal,
    decoded (\\ line continuations, \\n)."""
    body = _rule(rule)
    start = body.index('shell:\n        """') + len('shell:\n        ')
    return ast.literal_eval(body[start:body.rindex('"""') + 3])


def _dmc_place():
    return re.search(r'^DMC_PLACE = """(.*?)"""', TREE, re.M | re.S).group(1)


# An aligner that says it ran, and gives one read placed on chr1.
MM2PLUS = """#!/bin/bash
cat > /dev/null
printf '%s\\n' "$*" >> "$TMPDIR/mm2plus.args"
printf '@HD\\tVN:1.6\\tSO:unsorted\\n@SQ\\tSN:chr1\\tLN:1000\\n'
printf 'r0\\t0\\tchr1\\t7\\t60\\t4M\\t*\\t0\\t0\\tACGT\\tIIII\\tMM:Z:C+m?,0;\\tML:B:C,200\\n'
"""


def _run_prepare(tmp_path, sam_text, chroms):
    sam = tmp_path / "in.sam"
    sam.write_text(sam_text)
    bam = tmp_path / "input.bam"
    subprocess.run([SAMTOOLS, "view", "-b", "-o", str(bam), str(sam)], check=True)
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("".join(f"{c}\t1000\n" for c in chroms))
    stub = tmp_path / "bin" / "mm2plus"
    stub.parent.mkdir()
    stub.write_text(MM2PLUS)
    stub.chmod(0o755)
    out = tmp_path / "m"
    out.mkdir()
    ns = dict(
        input=SimpleNamespace(bam=bam, fasta=tmp_path / "ref.fa", chrom_sizes=sizes),
        output=SimpleNamespace(bam=out / "aligned.bam", bai=out / "aligned.bam.bai",
                               counts=out / "read_counts.txt"),
        params=SimpleNamespace(preset="lr:hqae"), wildcards=SimpleNamespace(genome="g"),
        threads=1, log=tmp_path / "prepare.log", DMC_VALIDATE=REPO / "workflow" / "scripts" / "validate_dmc_input.py",
        DMC_PLACE=_dmc_place())
    cmd = _shell("prepare_modbam").format(**ns)
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                         text=True, env={"PATH": f"{stub.parent}:{Path(SAMTOOLS).parent}:{Path(sys.executable).parent}:/usr/bin:/bin",
                                         "TMPDIR": str(tmp_path)})
    return res, out


@pytest.mark.skipif(any(shutil.which(t) is None for t in ("pigz", "file")), reason="pigz or file not on PATH")
@pytest.mark.parametrize("gzipped", [True, False])
def test_import_bedmethyl_compresses_a_plain_file(tmp_path, gzipped):
    """The fetched input is named .gz whatever it holds."""
    row = "chr1\t10\t11\tm\t5\t+\t10\t11\t255,0,0\t5\t80.00\t4\t1\t0\t0\t0\t0\t0\n"
    source = tmp_path / "input.bedmethyl.gz"
    (gzip.open if gzipped else open)(source, "wt").write(row)
    (tmp_path / "chrom.sizes").write_text("chr1\t1000\n")
    out = tmp_path / "pileup.bedmethyl.gz"
    cmd = _shell("import_bedmethyl").format(
        input=SimpleNamespace(bedmethyl=source, chrom_sizes=tmp_path / "chrom.sizes"), output=out, threads=1,
        log=tmp_path / "log", DMC_PLACE=_dmc_place(), DMC_VALIDATE=REPO / "workflow" / "scripts" / "validate_dmc_input.py")
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr
    with gzip.open(out, "rt") as fh:
        assert fh.read() == row


def _sam(chroms, sort_order, reads, length=1000):
    head = f"@HD\tVN:1.6\tSO:{sort_order}\n" + "".join(f"@SQ\tSN:{c}\tLN:{length}\n" for c in chroms)
    return head + "".join(
        f"r{i}\t{flag}\t{chrom}\t{pos}\t{mapq}\t4M\t*\t0\t0\tACGT\tIIII\tMM:Z:C+m?,0;\tML:B:C,200\n"
        for i, (flag, chrom, pos, mapq) in enumerate(reads))


@pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")
def test_many_contigs_and_unsorted_bam_are_claimed_sorted(tmp_path):
    """10,000 contigs. An unsorted aligned BAM is sorted into the cache rather
    than linked (samtools index refuses it)."""
    chroms = [f"scaffold_{i:05d}" for i in range(10000)]
    reads = [(0, "scaffold_00002", 500, 60), (0, "scaffold_00001", 100, 10),
             (16, "scaffold_00002", 50, 30), (4, "*", 0, 0)]
    res, out = _run_prepare(tmp_path, _sam(chroms, "unsorted", reads), chroms)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "not coordinate-sorted, sorting it" in res.stdout
    assert not (out / "aligned.bam").is_symlink()
    assert (out / "aligned.bam.bai").exists()
    assert (out / "read_counts.txt").read_text() == "total\tmapped\tq20\n4\t3\t2\n"


@pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")
def test_sorted_bam_is_claimed_as_it_is(tmp_path):
    chroms = ["chr1", "chr2"]
    reads = [(0, "chr1", 100, 60), (0, "chr2", 50, 5)]
    res, out = _run_prepare(tmp_path, _sam(chroms, "coordinate", reads), chroms)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "and sorted, using it as it is" in res.stdout
    assert (out / "aligned.bam").samefile(tmp_path / "input.bam")
    assert (out / "read_counts.txt").read_text() == "total\tmapped\tq20\n2\t2\t1\n"


@pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")
@pytest.mark.parametrize("chroms, length, reason", [
    ([], 1000, "BAM is unaligned, will align to g"),
    (["chrA", "chrB"], 1000, "BAM has 0 of the 2 chromosomes of g, will realign"),
    (["chr1", "chr2"], 990, "2 of the 2 chromosomes the BAM shares with g have another length, will realign"),
])
def test_bam_not_on_this_genome_is_aligned(tmp_path, chroms, length, reason):
    """Unaligned (as Dorado writes it), on another genome, or on another
    version of this one (same names, other lengths)."""
    reads = [(0, chroms[0], 100, 60)] if chroms else [(4, "*", 0, 0)]
    res, out = _run_prepare(tmp_path, _sam(chroms, "coordinate", reads, length), ["chr1", "chr2"])
    assert res.returncode == 0, res.stdout + res.stderr
    assert reason in res.stdout
    assert "-ax lr:hqae" in (tmp_path / "mm2plus.args").read_text()
    assert (out / "read_counts.txt").read_text() == "total\tmapped\tq20\n1\t1\t1\n"


@pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")
def test_bam_with_more_contigs_than_the_genome_is_claimed(tmp_path):
    res, _ = _run_prepare(tmp_path, _sam(["chr1", "chrUn"], "coordinate", [(0, "chr1", 100, 60)]), ["chr1"])
    assert res.returncode == 0, res.stdout + res.stderr
    assert "and sorted, using it as it is" in res.stdout
