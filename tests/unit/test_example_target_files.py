"""The example target files of data/, which config/epicc-options.yaml names:
each is valid for its option and right for the ColCEN genome."""

import csv
import gzip
import re
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow"))

from scripts.samplefile_validation import check_extra_output_files  # noqa: E402

OPTIONS = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
FILES = {key: OPTIONS[key] for key in ("motif_target_file", "rnaseq_target_file", "srna_target_file",
                                       "heatmap_target_file", "browser_target_file")}


def rows(name):
    return [line.split("\t") for line in (REPO / FILES[name]).read_text().splitlines()]


@pytest.fixture(scope="module")
def genes():
    """{gene ID: (chromosome, start, end)}, 0-based, of ColCEN."""
    with gzip.open(REPO / "data" / "ColCEN_genes_info.tab.gz", "rt") as table:
        return {r["GID"]: (r["Chr"], int(r["Start"]), int(r["End"])) for r in csv.DictReader(table, delimiter="\t")}


@pytest.fixture(scope="module")
def labels():
    """{label: gene ID} of the gene list."""
    header, *listed = rows("rnaseq_target_file")
    assert header == ["GID", "Label"]
    return {label: gene for gene, label in listed}


def test_the_defaults_are_valid(monkeypatch, tmp_path):
    config = {**FILES, "full_analysis": True, "motifs": True, "GO": True}
    monkeypatch.chdir(tmp_path)  # found from any folder, as in an installed EPICC
    check_extra_output_files(config, repo_folder=str(REPO))
    with pytest.raises(ValueError, match="srna_target_file: 'data/nothing.gff3' does not exist"):
        check_extra_output_files({**config, "srna_target_file": "data/nothing.gff3"}, repo_folder=str(REPO))


def test_genes_and_regions(genes, labels):
    assert set(labels.values()) <= set(genes)
    regions = {name: (chrom, int(start), int(end)) for chrom, start, end, name, _, _ in rows("heatmap_target_file")}
    assert regions == {label: genes[gene] for label, gene in labels.items()}
    assert {row[5] for row in rows("heatmap_target_file")} == {"+", "-"}
    assert FILES["motif_target_file"] == FILES["heatmap_target_file"]


def test_loci_show_their_gene(genes, labels):
    for chrom, start, end, label, _, ht_start, ht_width in rows("browser_target_file"):
        gene_chrom, gene_start, gene_end = genes[labels[label]]
        assert chrom == gene_chrom and int(start) < gene_start and gene_end < int(end)
        # the highlighted part is the gene
        assert abs(int(ht_start) - gene_start) <= 1
        assert abs(int(ht_start) + int(ht_width) - gene_end) <= 1


def test_mirnas(genes):
    loci = rows("srna_target_file")
    ids = [re.search(r"ID=([^;]+)", row[8]).group(1) for row in loci]
    assert len(set(ids)) == len(loci) > 100
    for row in loci:
        gene = re.search(r"Parent=([^;]+)", row[8]).group(1)
        assert row[2] == "miRNA" and genes[gene][0] == row[0]
