"""The builder's Plot order block (tools/epicc-builder.html).

Its helpers run in node (tests/unit/js/plot_order_test.js), skipped where
node is absent. The parity test checks that the builder's preview lists the
columns in the order the pipeline draws them, on a shipped sample sheet.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
JS = REPO / "tests" / "unit" / "js" / "plot_order_test.js"
sys.path.insert(0, str(REPO / "tests" / "unit"))
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
sys.path.insert(0, str(REPO / "workflow"))

import test_plot_labels as tpl  # noqa: E402
from sample_sheet import read_sample_sheet  # noqa: E402

needs_node = pytest.mark.skipif(shutil.which("node") is None, reason="node not available")


@needs_node
def test_builder_plot_order_helpers_in_node():
    proc = subprocess.run(["node", str(JS)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr


ORDERS = [
    None,
    {"group_by": "sample"},
    {"samples": "sheet", "marks": "sheet"},
    {"group_by": "sample", "samples": {"genotype": ["rdr126ddm1", "Col0"], "tissue": ["seedling"]},
     "marks": ["mC", "sRNA_24nt", "RNAseq", "ATAC", "H3K9me2"]},
]


def _sheet_rows(sheet):
    """The sheet's rows in sheet order, as the builder sees them (a row mapped
    to several genomes is one row, its Genome comma-joined)."""
    df = read_sample_sheet(str(tpl.DATA / sheet)).sort_values("sheet_row", kind="stable")
    genomes = df.groupby("sheet_row")["Genome"].agg(",".join)
    df = df.drop_duplicates("sheet_row")
    return [{**{k: str(r[k]) for k in ("Assay", "Levels", "IP_target", "Control", "Sample_ID")},
             "Genome": genomes[r["sheet_row"]]} for _, r in df.iterrows()]


def _builder_columns(rows, spec, genome=None):
    payload = {"rows": rows, "genome": genome,
               "spec": {"group_by": spec["group_by"],
                        "samples": ([[f, lv] for f, lv in spec["samples"]]
                                    if isinstance(spec["samples"], list) else spec["samples"]),
                        "marks": spec["marks"]},
               "sizes": [21, 24], "contexts": ["CG", "CHG", "CHH"]}
    proc = subprocess.run(["node", str(JS), "--columns"], input=json.dumps(payload),
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return [[col["label"], col["assay"].split("_")[0], col["mark"]] for col in json.loads(proc.stdout)]


def _pipeline_columns(ns, genome):
    c = ns["_plot_columns"](SimpleNamespace(ref_genome=genome, env="all", strand="plus"))
    analysis = ns["analysis_samples"].set_index("sample_name")
    out = []
    for i in c["plot_index"]:
        sid = c["keys"][i].rsplit("__", 1)[0]
        out.append([analysis.loc[sid, "levels_label"], analysis.loc[sid, "Assay"].split("_")[0],
                    c["tracks"][i]])
    return out


@needs_node
@pytest.mark.parametrize("order", ORDERS[:2])
def test_preview_shows_one_genome_as_the_pipeline_draws_it(tmp_path, order):
    """A two-genome sheet: ATAC mapped to both, EMseq to the second only. The
    preview of each genome lists that genome's columns, as its plots do."""
    lines = (tpl.DATA / "test_samples_colcen.tsv").read_text().splitlines(keepends=True)
    out = []
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if not line.startswith("#") and len(f) > 2:
            if f[0] == "ATAC":
                f[1] = "ColCEN,Alt"
            elif f[0] == "EMseq":
                f[1] = "Alt"
            line = "\t".join(f) + "\n"
        out.append(line)
    sheet = tmp_path / "two_genomes.tsv"
    sheet.write_text("".join(out))
    ns, _ = tpl._builders(str(sheet), False, plot_order=order)
    rows = _sheet_rows(str(sheet))
    for genome in ("ColCEN", "Alt"):
        want = _pipeline_columns(ns, genome)
        assert want
        assert _builder_columns(rows, ns["PLOT_ORDER"], genome) == want


@needs_node
@pytest.mark.parametrize("order", ORDERS)
def test_preview_matches_the_pipeline(order):
    sheet = "test_samples_colcen.tsv"
    ns, genome = tpl._builders(sheet, False, plot_order=order)
    c = ns["_plot_columns"](SimpleNamespace(ref_genome=genome, env="all", strand="plus"))
    analysis = ns["analysis_samples"].set_index("sample_name")
    want = []
    for i in c["plot_index"]:
        sid = c["keys"][i].rsplit("__", 1)[0]
        want.append([analysis.loc[sid, "levels_label"], analysis.loc[sid, "Assay"].split("_")[0],
                     c["tracks"][i]])

    spec = ns["PLOT_ORDER"]
    samples = spec["samples"]
    payload = {"rows": _sheet_rows(sheet),
               "spec": {"group_by": spec["group_by"],
                        "samples": [[f, lv] for f, lv in samples] if isinstance(samples, list) else samples,
                        "marks": spec["marks"]},
               "sizes": [21, 24], "contexts": ["CG", "CHG", "CHH"]}
    proc = subprocess.run(["node", str(JS), "--columns"], input=json.dumps(payload),
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    got = [[col["label"], col["assay"].split("_")[0], col["mark"]] for col in json.loads(proc.stdout)]
    assert got == want
