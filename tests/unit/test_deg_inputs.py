"""The edgeR inputs: count_rna's counts.tab (run with a stub featureCounts)
and deg_inputs.py, which prep_files_for_DEGs and
prep_files_for_differential_srna_clusters share."""

import ast
import subprocess
import sys
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from deg_inputs import (  # noqa: E402
    COUNTS_TAB_COLUMNS, clear_comparison, comparable, edger_samples, read_counts_tab, rna_tables, srna_counts,
    write_table,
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
    return pd.DataFrame([{"levels_label": lab, "Replicate_ID": rep,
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


RNA_COMPARED = [
    "RNA/DEG/DEG_an__{G}__WT_vs_mut.txt", "RNA/DEG/FC_an__{G}__WT_vs_mut.txt", "RNA/DEG/unique_DEGs__an__{G}.txt",
    "RNA/DEG/summary_DEG_stats__an__{G}.txt", "RNA/DEG/ReadyToPlot__an__{G}.RData",
    "RNA/chkpts/calling_DEGs__an__{G}.done", "RNA/plots/Volcano__an__{G}__WT_vs_mut.pdf",
    "RNA/plots/plot_expression__an__{G}__unique_DEGs.pdf", "RNA/GO/TopGO__an__{G}__unique_DEGs.done",
    "RNA/GO/topGO__an__{G}__UP_in_mut__BP_GOs.txt", "RNA/GO/topGO__an__{G}__DOWN_in_WT__MF_GIDs.txt",
    "RNA/plots/topGO__an__{G}__UP_in_mut__BP_treemap.pdf", "combined/plots/MDS_RNAseq_an_{G}.pdf",
    "combined/plots/BCV_RNAseq_an_{G}.pdf", "combined/plots/Heatmap_RNAseq_cpm__an__{G}.pdf",
    "combined/plots/Heatmap_RNAseq_zscore__an__{G}.pdf"]
SRNA_COMPARED = [f"sRNA/clusters/an__{{G}}__on_tgt/{f}.txt" for f in (
    "DEG_WT_vs_mut", "FC_WT_vs_mut", "unique_DEGs", "samples_for_edgeR", "counts_for_edgeR")] + [
    "sRNA/reports/summary_DEG_stats__an__{G}__on_tgt.txt", "sRNA/plots/Volcano__an__{G}__on_tgt__WT_vs_mut.pdf",
    "sRNA/chkpts/calling_differential_sRNA_clusters__an__{G}__on_tgt.done", "combined/plots/MDS_sRNA_an_{G}__on_tgt.pdf",
    "combined/plots/BCV_sRNA_an_{G}__on_tgt.pdf", "combined/plots/Heatmap_sRNA_cpm__an__{G}__on_tgt.pdf",
    "combined/plots/Heatmap_sRNA_zscore__an__{G}__on_tgt.pdf"]


@pytest.mark.parametrize("target,compared,kept", [
    (None, RNA_COMPARED, ["RNA/DEG/genes_rpkm__an__G.txt", "RNA/DEG/counts__WT_RNA_rep1__G.tab",
                          "RNA/GO/topGO__an__G__mygenes__BP_GOs.txt", "RNA/GO/TopGO__an__G__mygenes.done",
                          "RNA/plots/plot_expression__an__G__mygenes.pdf"]),
    ("tgt", SRNA_COMPARED, ["sRNA/clusters/an__G__on_tgt/Counts.txt", "sRNA/clusters/an__G__on_tgt/Results.txt"])])
def test_clear_comparison(tmp_path, target, compared, kept):
    """Every file of the comparison goes; those of the genome G_v2, of another
    target or analysis and of the user's own lists stay."""
    clear_comparison(tmp_path, "an", "G", target)    # nothing there: no error
    others = {f.format(G="G_v2") for f in compared} | {f.format(G="G").replace("an_", "an2_", 1) for f in compared}
    if target:
        others |= {f.format(G="G").replace("on_tgt", "on_tgt2") for f in compared}
    for name in others | {f.format(G="G") for f in compared} | set(kept):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text("old")
    clear_comparison(str(tmp_path), "an", "G", target)
    assert {str(p.relative_to(tmp_path)) for p in tmp_path.rglob("*") if p.is_file()} == others | set(kept)


def test_read_counts_tab_keeps_ids_as_text(tmp_path):
    f = tmp_path / "c.tab"
    f.write_text("N_unmapped\t0\t0\t0\t.\t.\t.\t.\t.\n001\t1\t2\t3\tchr1\t0\t10\t+\t10\n"
                 "NA\t1\t2\t3\tchr1\t0\t10\t+\t10\nnull\t1\t2\t3\tchr1\t0\t10\t+\t10\n")
    assert list(read_counts_tab(f)["GID"]) == ["N_unmapped", "001", "NA", "null"]


IDS = ["001", "NA", 'a"b', '"c', '"d"', "e'f"]


@pytest.mark.parametrize("rules,rule", [("RNAseq.smk", "prep_files_for_DEGs"),
                                        ("smallRNA.smk", "prep_files_for_differential_srna_clusters")])
def test_ids_are_written_as_they_are(tmp_path, rules, rule):
    """The rule's own run: block, on IDs that a table writer would put in
    quotes: the R scripts read these tables without looking for any."""
    libs = _rows(("WT", "rep1"), ("WT", "rep2"), ("mut", "rep1")).assign(env="sRNA", Assay="RNAseq", Genome="G")
    counts = tmp_path / "Counts.txt"
    counts.write_text("Name\t" + "\t".join(f"clean__{m}_condensed" for m in libs["mapped_name"]) + "\n"
                      + "".join(f"{i}\t1\t2\t3\n" for i in IDS))
    (tmp_path / "RNA" / "DEG").mkdir(parents=True)
    for m in libs["mapped_name"]:
        (tmp_path / "RNA" / "DEG" / f"counts__{m}.tab").write_text(
            "N_unmapped\t0\t0\t0\t.\t.\t.\t.\t.\n" + "".join(f"{i}\t1\t2\t3\tchr1\t0\t9\t+\t9\n" for i in IDS))
    text = (REPO / "workflow" / "rules" / rules).read_text()
    body = text[text.index(f"rule {rule}:"):]
    body = body[body.index("    run:\n") + len("    run:\n"):]
    out = {k: str(tmp_path / k) for k in ("rna_samples", "rna_counts", "genes", "srna_samples", "srna_counts")}
    # by the library's name, whatever the order of the sheet
    reads = [tmp_path / f"mapped_reads__{m}.txt" for m in sorted(libs["mapped_name"])]
    total = {m: 100 + i for i, m in enumerate(libs["mapped_name"])}
    for m, path in zip(sorted(total), reads):
        path.write_text(f"{total[m]}\n")
    exec(textwrap.dedent(body[:body.index("\nrule ")]), {
        "samples": libs, "RESULTS_DIR": str(tmp_path), "params": SimpleNamespace(ref_genome="G", strand="reverse"),
        "input": SimpleNamespace(count_file=str(counts), mapped_reads=reads), "Path": Path,
        "srna_libraries": lambda genome: sorted(libs["mapped_name"]), "output": SimpleNamespace(**out),
        "wildcards": SimpleNamespace(analysis_name="an", ref_genome="G"), "clear_comparison": clear_comparison,
        "comparable": comparable, "edger_samples": edger_samples, "rna_tables": rna_tables,
        "srna_counts": srna_counts, "write_table": write_table})
    written = [Path(out[k]) for k in ("rna_counts", "genes", "srna_counts") if Path(out[k]).exists()]
    assert len(written) == (2 if rules == "RNAseq.smk" else 1)
    if rules == "smallRNA.smk":
        table = pd.read_csv(out["srna_samples"], sep="\t")
        name_of = edger_samples(libs)[1]
        assert list(table["Mapped_reads"]) == [total[name_of[r]] for r in table["Replicate"]]
    for table in written:
        ids = [line.split("\t")[0] for line in table.read_text().splitlines()[1:]]
        assert [i for i in ids if not i.startswith("N_")] == IDS, table.name
