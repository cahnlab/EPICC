"""atac_shift.sh: ATAC-seq reads moved onto the Tn5 cut sites, +4 bp for a 5'
end on the plus strand and -5 bp for one on the minus strand, for single-end
reads and for pairs alike."""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "atac_shift.sh"
pytestmark = pytest.mark.skipif(any(shutil.which(t) is None for t in ("samtools", "alignmentSieve", "bedtools")),
                                reason="needs samtools, alignmentSieve (deeptools) and bedtools")

SINGLE = [("s1", 0, 101, "50M"), ("s2", 16, 201, "50M"), ("s3", 0, 301, "10S30M5D10M"), ("s4", 16, 401, "20M100N20M")]
PAIR = [("p1", 99, 501, "50M", 601, 150), ("p1", 147, 601, "50M", 501, -150)]


def shift(tmp_path, reads, length_of_chr1=5000):
    sam = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length_of_chr1}\n"
    for name, flag, pos, cigar, *mate in reads:
        length = sum(int(n) for n in cigar.replace("M", " ").replace("S", " ").replace("D", "d ").replace("N", "n ").split()
                     if n.isdigit())
        ref, mpos, size = ("=", *mate) if mate else ("*", 0, 0)
        sam += f"{name}\t{flag}\tchr1\t{pos}\t42\t{cigar}\t{ref}\t{mpos}\t{size}\t{'A' * length}\t{'I' * length}\n"
    (tmp_path / "in.sam").write_text(sam)
    subprocess.run("samtools view -b in.sam > in.bam && samtools index -c in.bam", shell=True, check=True, cwd=tmp_path)
    proc = subprocess.run(["bash", str(SCRIPT), "in.bam", "out.bam", "tmp.sort", "2"], cwd=tmp_path,
                          capture_output=True, text=True, env=os.environ)
    if proc.returncode:
        return proc
    assert (tmp_path / "out.bam.csi").exists()
    bed = subprocess.run(["bedtools", "bamtobed", "-i", "out.bam"], cwd=tmp_path, check=True, capture_output=True,
                         text=True).stdout
    return {(f[3].split("/")[0], f[5]): (int(f[1]), int(f[2])) for f in map(str.split, bed.splitlines())}


# 0-based start and end: the 5' end moves, the 3' end stays
WANT_SINGLE = {("s1", "+"): (104, 150), ("s2", "-"): (200, 245), ("s3", "+"): (304, 345), ("s4", "-"): (400, 535)}


def test_single_end_reads(tmp_path):
    assert shift(tmp_path, SINGLE) == WANT_SINGLE


def test_past_512_mb(tmp_path):
    """The chromosomes of wheat and barley: a .bai can't index them."""
    far = 700_000_000
    moved = shift(tmp_path, [(name, flag, pos + far, *rest) for name, flag, pos, *rest in SINGLE], 800_000_000)
    assert moved == {read: (start + far, end + far) for read, (start, end) in WANT_SINGLE.items()}


def test_every_index_is_a_csi():
    """`samtools index` alone writes a .bai, and stops past 512 Mb."""
    code = [p for p in SCRIPT.parents[1].rglob("*") if p.suffix in (".smk", ".sh", ".py", ".R")]
    calls = [line.strip() for p in code for line in p.read_text().splitlines() if "samtools index " in line]
    assert len(calls) > 10 and not [c for c in calls if "samtools index -c" not in c]
    assert not [p.name for p in code if ".bam.bai" in p.read_text()]


def test_pairs_and_both_kinds_together(tmp_path):
    (tmp_path / "pair").mkdir()
    pair = shift(tmp_path / "pair", PAIR)
    assert pair[("p1", "+")][0] == 504 and pair[("p1", "-")][1] == 645
    assert shift(tmp_path, SINGLE + PAIR) == {**WANT_SINGLE, **pair}


def test_nothing_to_shift(tmp_path):
    proc = shift(tmp_path, [("p1", 65, 501, "50M", 3001, 0), ("p1", 129, 3001, "50M", 501, 0)])
    assert proc.returncode == 1 and "no single-end read and no proper pair" in proc.stderr
