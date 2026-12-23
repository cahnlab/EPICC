"""The BED files of genes and TEs EPICC makes from a genome's annotation
(region_beds.py), and what reads them: a source or a name may hold spaces, an
annotation genes the FASTA doesn't have, and a TE file more than six columns."""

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
SCRIPT = REPO / "workflow" / "scripts" / "region_beds.py"
RULES = REPO / "workflow" / "rules"
SIZES = "Chr2\t5000\nChr1\t9000\nChr3\t700\n"
GFF = """##gff-version 3
Chr1\tCurated Genomic\tgene\t101\t400\t.\t+\t.\tID=g1;Note="a kinase", putative
Chr1\tx\tmRNA\t101\t400\t.\t+\t.\tID=g1.1;Parent=g1
Chr1\tx\tpseudogene\t51\t90\t.\t?\t.\tID=g2;Name=β-tubulin
Chr2\tx\tgene\t11\t20\t.\t-\t.\tID=g3
Chr1\tx\tgene\t701\t800\t.\t+\t.\tID=g4
Chr1\tx\tgene\t901\t990\t.\t+\t.\tID=g4
"""


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True)


def genes(tmp_path, gff):
    (tmp_path / "g.gff").write_text(gff)
    (tmp_path / "chrom.sizes").write_text(SIZES)
    coding, every = tmp_path / "coding.bed", tmp_path / "all.bed"
    return run("genes", tmp_path / "g.gff", tmp_path / "chrom.sizes", coding, every), coding, every


def test_genes_in_the_order_of_the_genome(tmp_path):
    proc, coding, every = genes(tmp_path, GFF)
    assert proc.returncode == 0 and "left out" not in proc.stdout
    assert every.read_text().splitlines() == [
        "Chr2\t10\t20\tID=g3\t.\t-",
        "Chr1\t50\t90\tID=g2;Name=beta-tubulin\t.\t.",
        'Chr1\t100\t400\tID=g1;Note="a kinase", putative\t.\t+',
        "Chr1\t700\t800\tID=g4\t.\t+",
        "Chr1\t900\t990\tID=g4;copy=2\t.\t+"]
    assert [line.split("\t")[3][:5] for line in coding.read_text().splitlines()] == ["ID=g3", "ID=g1", "ID=g4", "ID=g4"]


def _gff(*features):
    return "".join(f"Chr1\tx\t{t}\t{n * 10 + 1}\t{n * 10 + 9}\t.\t+\t.\t{attributes}\n"
                   for n, (t, attributes) in enumerate(features))


CODING = {
    # name: (features, IDs of the protein-coding genes, whether the types were used)
    "a CDS under a transcript": ([("gene", "ID=a"), ("mRNA", "ID=a.1;Parent=a"), ("CDS", "ID=c;Parent=a.1"),
                                  ("gene", "ID=b"), ("ncRNA", "ID=b.1;Parent=b"), ("exon", "Parent=b.1")], ["a"], False),
    "a CDS right under its gene": ([("gene", "ID=a"), ("CDS", "Parent=a"), ("gene", "ID=b")], ["a"], False),
    "any type of gene": ([("protein_coding_gene", "ID=a"), ("mRNA", "ID=a.1;Parent=a"), ("CDS", "Parent=a.1"),
                          ("ncRNA_gene", "ID=b"), ("lnc_RNA", "ID=b.1;Parent=b")], ["a"], False),
    # TAIR10: the protein is a feature of its own, or is not in the file
    "a CDS of a transcript and a protein": ([("gene", "ID=a"), ("mRNA", "ID=a.1;Parent=a"), ("protein", "ID=a.1-P"),
                                             ("CDS", "Parent=a.1,a.1-P"), ("gene", "ID=b")], ["a"], False),
    "lines in any order": ([("CDS", "Parent=a.1"), ("mRNA", "ID=a.1;Parent=a"), ("gene", "ID=b"), ("gene", "ID=a")],
                           ["a"], False),
    "pseudogenes, segments and groups": (
        [("gene_group", "ID=g"), ("gene", "ID=a;Parent=g"), ("V_gene_segment", "ID=a.1;Parent=a"), ("CDS", "Parent=a.1"),
         ("pseudogene", "ID=p"), ("CDS", "Parent=p")], ["a"], False),
    "no CDS": ([("gene", "ID=a"), ("protein_coding_gene", "ID=b"), ("tRNA_gene", "ID=c"), ("pseudogene", "ID=d")],
               ["a", "b"], True),
    "a CDS of no gene": ([("gene", "ID=a"), ("CDS", "Parent=elsewhere")], ["a"], True),
}


@pytest.mark.parametrize("name", CODING)
def test_protein_coding_genes(tmp_path, name):
    features, want, by_type = CODING[name]
    proc, coding, every = genes(tmp_path, _gff(*features))
    assert proc.returncode == 0, proc.stderr
    assert [line.split("\t")[3].split(";")[0][3:] for line in coding.read_text().splitlines()] == want
    assert len(every.read_text().splitlines()) == sum("gene" in t for t, _ in features)
    assert ("gives no gene a coding sequence (CDS)" in proc.stdout) == by_type


def test_coding_genes_on_sequences_the_genome_lacks(tmp_path):
    """The annotation has a CDS: the genome's own genes, none with one, are not
    taken for protein-coding by their type."""
    away = _gff(("gene", "ID=a"), ("mRNA", "ID=a.1;Parent=a"), ("CDS", "Parent=a.1")).replace("Chr1", "ChrZ")
    proc, coding, every = genes(tmp_path, _gff(("gene", "ID=b"), ("ncRNA", "ID=b.1;Parent=b")) + away)
    assert proc.returncode == 0, proc.stderr
    assert coding.read_text() == "" and len(every.read_text().splitlines()) == 1
    assert "coding sequence (CDS)" not in proc.stdout and "1 genes are left out" in proc.stdout


def test_genes_the_genome_does_not_have_are_left_out(tmp_path):
    proc, _, every = genes(tmp_path, GFF + "ChrZ\tx\tgene\t1\t9\t.\t+\t.\tID=z1\nPt\tx\tgene\t1\t9\t.\t+\t.\tID=p1\n")
    assert proc.returncode == 0
    assert "WARNING: 2 genes are left out: they are on 2 sequences" in proc.stdout and "(ChrZ, Pt)" in proc.stdout
    assert len(every.read_text().splitlines()) == 5


@pytest.mark.parametrize("gff,why", [
    (GFF.replace("Chr", "chromosome"), "No gene of the annotation is on this genome.*chromosome1.*the FASTA has Chr2"),
    ("Chr1\tx\texon\t1\t9\t.\t+\t.\tID=e\n", "no feature of type gene")])
def test_an_annotation_without_a_gene_of_the_genome(tmp_path, gff, why):
    proc = genes(tmp_path, gff)[0]
    assert proc.returncode == 1 and re.search(why, proc.stderr)


TES = {
    "extra columns": ("Chr1\t10\t60\tTE1\tGypsy\t+\tLTR\t0.1\n", ["Chr1\t10\t60\tTE1\t0\t+"]),
    "header, comments, track": ("#x\ntrack name=TEs\nchrom\tstart\tend\tname\nChr1\t10\t60\tTE1\n\n",
                                ["Chr1\t10\t60\tTE1\t0\t."]),
    "three columns": ("Chr1\t10\t60\n", ["Chr1\t10\t60\tTE_1\t0\t."]),
    "scores and strands": ("Chr1\t1\t2\ta b\t12.5\tC\nChr1\t3\t4\tb\t.\t-\r\n",
                           ["Chr1\t1\t2\ta b\t12.5\t.", "Chr1\t3\t4\tb\t0\t-"]),
    "GFF3": ("##gff-version 3\nChr1\tEDTA 2\tTIR\t11\t60\t.\t?\t.\tsequence_ID=9;ID=TE1;Name=n\n"
             "Chr1\tEDTA\tTIR\t71\t90\t1e3\t+\t.\tName=n\n", ["Chr1\t10\t60\tTE1\t0\t.", "Chr1\t70\t90\tTE_3\t1e3\t+"]),
}


@pytest.mark.parametrize("name", TES)
@pytest.mark.parametrize("gz", [False, True])
def test_te_files_become_bed6(tmp_path, name, gz):
    text, want = TES[name]
    source, out = tmp_path / "TEs", tmp_path / "out.bed"
    source.write_bytes(gzip.compress(text.encode()) if gz else text.encode())
    proc = run("tes", source, out)
    assert proc.returncode == 0, proc.stderr
    assert out.read_text().splitlines() == want


@pytest.mark.parametrize("text,why", [("a b c\nd e f\n", "Line 2 of the TE file is neither BED nor GFF3"),
                                      ("#nothing\n", "no region")])
def test_a_wrong_te_file(tmp_path, text, why):
    (tmp_path / "TEs").write_text(text)
    proc = run("tes", tmp_path / "TEs", tmp_path / "out.bed")
    assert proc.returncode == 1 and why in proc.stderr


def shell_of(rules, name, **values):
    text = (RULES / rules).read_text()
    body = re.search(rf'{name}.*?("""\n.*?""")', text, re.S).group(1)
    return "set -euo pipefail\n" + ast.literal_eval(body).format(**values)


def bash(script, cwd):
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, cwd=cwd)


@pytest.mark.parametrize("name,code", [("TEs%20and more.bed", 0), ("repeated.bed", 1), ("absent.bed", 1)])
def test_the_te_rule(tmp_path, name, code):
    """A % in the name, and names used twice."""
    if code == 0:
        (tmp_path / name).write_text("Chr1\t10\t60\tTE1\nChr1\t70\t90\tTE2\n")
    elif name == "repeated.bed":
        (tmp_path / name).write_text("Chr1\t10\t60\tTE1\nChr1\t70\t90\tTE1\n")
    proc = bash(shell_of("environment_setup.smk", "TE_PREP_SHELL = ", REGION_BEDS_SCRIPT=SCRIPT, threads=1, log="log",
                         params=SimpleNamespace(te_file=name), output=SimpleNamespace(te_file="out.bed"),
                         wildcards=SimpleNamespace(ref_genome="G")), tmp_path)
    assert proc.returncode == code, proc.stdout + proc.stderr
    assert {"TEs%20and more.bed": "2 TEs in out.bed", "repeated.bed": "Repeated names, for example:\nTE1",
            "absent.bed": "does not exist:\n absent.bed"}[name] in proc.stdout


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="needs bedtools")
def test_annotation_of_regions(tmp_path):
    """get_annotations_for_bedfile: the category and the gene of each region,
    and none on a sequence without genes."""
    (tmp_path / "chrom.sizes").write_text("Chr1\t20000\nChr2\t20000\nChr3\t700\n")
    (tmp_path / "genes.bed").write_text('Chr1\t5000\t6000\tNote="a b;sequence_ID=1;ID=gene:g1;Name=n\t.\t+\n'
                                        "Chr2\t5000\t6000\tID=g2\t.\t-\n")
    places = {"p": ("Chr1", 4000, 4100, "Promoter", "g1"), "b": ("Chr1", 5500, 5600, "Gene_body", "g1"),
              "t": ("Chr1", 6100, 6200, "Terminator", "g1"), "d": ("Chr1", 9000, 9100, "Distal_downstream", "g1"),
              "u": ("Chr1", 100, 200, "Distal_upstream", "g1"), "m": ("Chr2", 6100, 6200, "Promoter", "g2"),
              "z": ("Chr3", 10, 20, "No_gene", "NA")}
    rows = sorted((c, s, e, n) for n, (c, s, e, _, _) in places.items())
    (tmp_path / "r.bed").write_text("".join(f"{c}\t{s}\t{e}\t{n}\n" for c, s, e, n in rows))
    (tmp_path / "header").write_text("no")
    proc = bash(shell_of("combined_analysis.smk", "rule get_annotations_for_bedfile:", log="log",
                         input=SimpleNamespace(bedfile="r.bed", region_file="genes.bed", chrom_sizes="chrom.sizes", header="header"),
                         output=SimpleNamespace(temp_bedfile="t.bed", annotated_file="out.bed"),
                         params=SimpleNamespace(target_name="T")), tmp_path)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    table = [line.split("\t") for line in (tmp_path / "out.bed").read_text().splitlines()]
    assert table[0] == ["Chr", "Start", "Stop", "RegionID", "Distance", "Gene_strand", "GID", "Category"]
    assert {r[3]: (r[7], r[6]) for r in table[1:]} == {n: v[3:] for n, v in places.items()}
    assert {r[3]: r[4] for r in table[1:]} == {"p": "901", "b": "0", "t": "-101", "d": "-3001", "u": "4801",
                                               "m": "101", "z": "NA"}
