"""normalize_gtf.py: genes can be counted on every GTF that check_gtf writes, or
RNA-seq stops before the alignments, naming what is wrong."""

import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "normalize_gtf.py"


def row(kind, attributes, start=1):
    return f"chr1\tsrc\t{kind}\t{start}\t{start + 9}\t.\t+\t.\t{attributes}\n"


def normalize(tmp_path, text):
    (tmp_path / "in.gtf").write_text(text)
    proc = subprocess.run([sys.executable, str(SCRIPT), "in.gtf", "out.gtf"], cwd=tmp_path,
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return (tmp_path / "out.gtf").read_text(), proc.stdout + proc.stderr


def check(path):
    return subprocess.run([sys.executable, str(SCRIPT), "--check", str(path)], capture_output=True, text=True)


GOOD = "# a comment\n" + row("transcript", 'transcript_id "t1"; gene_id "g1"') \
    + row("exon", 'transcript_id "t1"; gene_id "g1"; gene_name "gene:x";')


def test_a_good_gtf_stays_as_it_is(tmp_path):
    text, said = normalize(tmp_path, GOOD)
    assert text == GOOD and "[" not in said
    assert check(tmp_path / "out.gtf").returncode == 0


def test_exons_take_the_gene_of_their_transcript(tmp_path):
    text, _ = normalize(tmp_path, row("exon", 'transcript_id "t1";') + row("CDS", 'transcript_id "t1";')
                        + row("transcript", 'transcript_id "t1"; gene_id "g 1";'))
    for line in text.splitlines()[:2]:
        assert 'gene_id "g 1"' in line and 'transcript_id "t1"' in line
    assert check(tmp_path / "out.gtf").returncode == 0


def test_the_prefix_of_ensembl_goes_from_gene_ids_only(tmp_path):
    text, _ = normalize(tmp_path, row("exon", 'transcript_id "transcript:t1"; gene_id "gene:AT1G01010"; n "gene:x";'))
    assert text == row("exon", 'transcript_id "transcript:t1"; gene_id "AT1G01010"; n "gene:x";')


@pytest.mark.parametrize("text", [row("CDS", 'transcript_id "t1"; gene_id "g1";'), row("exon", 'transcript_id "t9";')])
def test_what_no_gene_can_be_counted_on(tmp_path, text):
    """A warning when the GTF is made, as ChIP-seq needs no exon; an error before
    the RNA alignments."""
    _, said = normalize(tmp_path, text)
    assert "exon" in said
    proc = check(tmp_path / "out.gtf")
    assert proc.returncode == 1 and "[X]" in proc.stderr + proc.stdout and "exon" in proc.stderr + proc.stdout
