"""The edgeR inputs: count_rna's counts.tab (run with a stub featureCounts)
and deg_inputs.py, which prep_files_for_DEGs and
prep_files_for_differential_srna_clusters share."""

import ast
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from deg_inputs import (  # noqa: E402
    COUNTS_TAB_COLUMNS, edger_samples, read_counts_tab, rna_tables, srna_counts,
)

TREE = (REPO / "workflow" / "rules" / "sample_tree.smk").read_text()


def _shell(text, name):
    start = text.index(f"rule {name}:")
    body = text[start:]
    s = body.index('shell:\n        """') + len('shell:\n        ')
    return ast.literal_eval(body[s:body.index('"""', s + 3) + 3])


# featureCounts output for -s 0/1/2. g1: three exons on chr1, two of them
# overlapping (Length 250 = 101-250 + 301-400); g3: exons on two chromosomes
# and strands; NA: an ID pandas and R would read as missing, on a
# chromosome past 2^31 bp (printed whole, not as 3e+09).
FC_GENES = [
    ("g1", "chr1;chr1;chr1", "101;151;301", "200;250;400", "+;+;+", "250"),
    ("g2", "chr2", "1", "1000", "-", "1000"),
    ("g3", "chr3;chr4", "5;10", "50;90", "+;-", "127"),
    ("NA", "chrBig", "3000000001", "3000000100", "+", "100"),
]
FC_COUNTS = {0: [10, 20, 3, 8], 1: [4, 15, 1, 2], 2: [6, 5, 2, 6]}
FC_SUMMARY = {"Unassigned_Unmapped": 0, "Unassigned_MultiMapping": 7,
              "Unassigned_NoFeatures": 8, "Unassigned_Ambiguity": 9,
              "Unassigned_Duplicate": 11}

STUB = r"""#!/bin/bash
# featureCounts stand-in: writes the fixture for -s N to -o FILE.
if [[ "$1" == "-v" ]]; then echo "featureCounts v2.0.6"; exit 0; fi
while [[ $# -gt 0 ]]; do
    case "$1" in
        -s) s="$2"; shift 2 ;;
        -o) out="$2"; shift 2 ;;
        *) shift ;;
    esac
done
cp "$FIXTURES/s$s.txt" "$out"
cp "$FIXTURES/s$s.txt.summary" "$out.summary"
"""


def _fixtures(tmp_path):
    fx = tmp_path / "fx"
    fx.mkdir()
    for s, counts in FC_COUNTS.items():
        rows = ["# Program:featureCounts v2.0.6; Command:...",
                "Geneid\tChr\tStart\tEnd\tStrand\tLength\tfinal.bam"]
        rows += ["\t".join([*g, str(n)]) for g, n in zip(FC_GENES, counts)]
        (fx / f"s{s}.txt").write_text("\n".join(rows) + "\n")
        summ = ["Status\tfinal.bam", f"Assigned\t{sum(counts)}"]
        summ += [f"{k}\t{v + s}" for k, v in FC_SUMMARY.items()]
        (fx / f"s{s}.txt.summary").write_text("\n".join(summ) + "\n")
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "featureCounts").write_text(STUB)
    (bindir / "featureCounts").chmod(0o755)
    return fx, bindir


def _count_rna(tmp_path, name="lib"):
    (tmp_path / name / "logs").mkdir(parents=True)
    fx, bindir = _fixtures(tmp_path / name)
    out = tmp_path / name / "counts.tab"
    ns = dict(input=SimpleNamespace(bam="final.bam", gtf="genes.gtf"),
              output=SimpleNamespace(counts=out),
              params=SimpleNamespace(options="-t exon -g gene_id --ignoreDup"),
              threads=1, log=tmp_path / name / "logs" / "counts.log")
    cmd = _shell(TREE, "count_rna").format(**ns)
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                         text=True, cwd=tmp_path,
                         env={"PATH": f"{bindir}:/usr/bin:/bin", "FIXTURES": str(fx)})
    assert res.returncode == 0, res.stderr + res.stdout
    return out


# --- count_rna ---------------------------------------------------------------

def test_counts_tab_layout(tmp_path):
    out = _count_rna(tmp_path)
    lines = [l.split("\t") for l in out.read_text().splitlines()]
    assert all(len(l) == len(COUNTS_TAB_COLUMNS) for l in lines)
    assert lines[:5] == [
        ["N_unmapped", "0", "1", "2", ".", ".", ".", ".", "."],
        ["N_multimapping", "7", "8", "9", ".", ".", ".", ".", "."],
        ["N_noFeature", "8", "9", "10", ".", ".", ".", ".", "."],
        ["N_ambiguous", "9", "10", "11", ".", ".", ".", ".", "."],
        ["N_duplicate", "11", "12", "13", ".", ".", ".", ".", "."],
    ]
    # STAR's columns (unstranded, forward, reverse), then the annotation:
    # start 0-based, the span of the exons, featureCounts' Length
    assert lines[5:] == [
        ["g1", "10", "4", "6", "chr1", "100", "400", "+", "250"],
        ["g2", "20", "15", "5", "chr2", "0", "1000", "-", "1000"],
        ["g3", "3", "1", "2", "chr3,chr4", "4", "90", "+,-", "127"],
        ["NA", "8", "2", "6", "chrBig", "3000000000", "3000000100", "+", "100"],
    ]


# --- deg_inputs.py -----------------------------------------------------------

def _rows(*libs):
    return pd.DataFrame([{"levels_label": lab, "replicate": rep,
                          "mapped_name": f"{lab}_RNA_{rep}__G"} for lab, rep in libs])


def test_edger_samples_order_colour_and_names():
    samples, mapped = edger_samples(_rows(("WT_leaf", "rep1"), ("WT", "rep2"), ("WT", "rep1")))
    assert samples.to_dict("list") == {
        "Replicate": ["WT__rep1", "WT__rep2", "WT_leaf__rep1"],
        "Sample": ["WT", "WT", "WT_leaf"],
        "Color": [1, 1, 2],
    }
    assert mapped == {"WT__rep1": "WT_RNA_rep1__G", "WT__rep2": "WT_RNA_rep2__G",
                      "WT_leaf__rep1": "WT_leaf_RNA_rep1__G"}


def test_edger_samples_rejects_a_shared_replicate_name():
    rows = _rows(("WT", "rep1"))
    rows = pd.concat([rows, rows.assign(mapped_name="other__G")])
    with pytest.raises(ValueError, match="share the replicate name 'WT__rep1'"):
        edger_samples(rows)


@pytest.mark.parametrize("strandedness,column", [("unstranded", 0), ("forward", 1), ("reverse", 2)])
def test_rna_tables(tmp_path, strandedness, column):
    out = _count_rna(tmp_path)
    samples, mapped = edger_samples(_rows(("WT", "rep2"), ("WT", "rep1")))
    counts, genes = rna_tables(samples, mapped, lambda m: out, strandedness)
    assert list(counts.columns) == ["GID", "WT__rep1", "WT__rep2"]
    assert list(counts["GID"]) == ["N_unmapped", "N_multimapping", "N_noFeature",
                                   "N_ambiguous", "N_duplicate", "g1", "g2", "g3", "NA"]
    assert list(counts["WT__rep1"][5:].astype(int)) == FC_COUNTS[column]
    assert genes.to_dict("list") == {
        "GID": ["g1", "g2", "g3", "NA"], "Chr": ["chr1", "chr2", "chr3,chr4", "chrBig"],
        "Start": [100, 0, 4, 3000000000], "Stop": [400, 1000, 90, 3000000100],
        "Strand": ["+", "-", "+,-", "+"], "Length": [250, 1000, 127, 100],
    }


def test_rna_tables_unknown_strandedness(tmp_path):
    samples, mapped = edger_samples(_rows(("WT", "rep1")))
    with pytest.raises(ValueError, match="unknown rna_tracks strandedness 'both'"):
        rna_tables(samples, mapped, lambda m: tmp_path / "x", "both")


def test_rna_tables_annotations_must_agree(tmp_path):
    a = _count_rna(tmp_path, "a")
    b = tmp_path / "b.tab"
    b.write_text(a.read_text().replace("\t1000\n", "\t999\n"))
    samples, mapped = edger_samples(_rows(("WT", "rep1"), ("WT", "rep2")))
    paths = {"WT_RNA_rep1__G": a, "WT_RNA_rep2__G": b}
    with pytest.raises(ValueError, match="genes of WT__rep2 differ from those of WT__rep1"):
        rna_tables(samples, mapped, paths.get, "reverse")


def test_rna_tables_old_counts_tab(tmp_path):
    old = tmp_path / "old.tab"
    old.write_text("N_unmapped\t0\t0\t0\ng1\t1\t2\t3\n")
    samples, mapped = edger_samples(_rows(("WT", "rep1")))
    with pytest.raises(ValueError, match="no gene annotation columns.*--forcerun count_rna"):
        rna_tables(samples, mapped, lambda m: old, "reverse")


def test_srna_counts_renames_to_replicates(tmp_path):
    f = tmp_path / "Counts.txt"
    f.write_text("Coords\tName\tMIRNA\tclean__WT_RNA_rep2__G_condensed\tclean__WT_RNA_rep1__G_condensed\n"
                 "1:1-10\tCl_1\tN\t5\t7\n")
    samples, mapped = edger_samples(_rows(("WT", "rep2"), ("WT", "rep1")))
    out = srna_counts(f, samples, mapped)
    assert out.to_dict("list") == {"Name": ["Cl_1"], "WT__rep1": [7], "WT__rep2": [5]}


def test_srna_counts_missing_column(tmp_path):
    f = tmp_path / "Counts.txt"
    f.write_text("Name\tclean__WT_RNA_rep1__G_condensed\nCl_1\t7\n")
    samples, mapped = edger_samples(_rows(("WT", "rep1"), ("WT", "rep2")))
    with pytest.raises(ValueError, match="no column for: WT_RNA_rep2__G"):
        srna_counts(f, samples, mapped)


def test_read_counts_tab_keeps_ids_as_text(tmp_path):
    f = tmp_path / "c.tab"
    f.write_text("N_unmapped\t0\t0\t0\t.\t.\t.\t.\t.\n001\t1\t2\t3\tchr1\t0\t10\t+\t10\n"
                 "NA\t1\t2\t3\tchr1\t0\t10\t+\t10\nnull\t1\t2\t3\tchr1\t0\t10\t+\t10\n")
    assert list(read_counts_tab(f)["GID"]) == ["N_unmapped", "001", "NA", "null"]
