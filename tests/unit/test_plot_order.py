"""Column order of heatmaps, profiles and browsers (`plot_order`).

- plot_order.py: the option is checked and normalized, and the sort keys
  order samples and marks as documented.
- _plot_columns (exec'd out of combined_analysis.smk, as in
  test_plot_labels.py): the default order is the matrix's, the other settings
  reorder the display table, and data lists (bigwigs, keys, the browser
  extraction table) never move.
- matrix_sample_labels.py prints the display rows in display order.
- the R plots draw in display order (order_samples in matrix_io.R).
"""

import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tests" / "unit"))
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
sys.path.insert(0, str(REPO / "workflow"))

import test_plot_labels as tpl  # noqa: E402
from matrix_sample_labels import display_rows  # noqa: E402
from plot_order import (  # noqa: E402
    DEFAULT, column_key, colour_order, mark_key, plot_order_spec,
    plot_order_warnings, sample_keys,
)
from sample_sheet import read_sample_sheet  # noqa: E402

COLCEN = "test_samples_colcen.tsv"


# --- the option ----------------------------------------------------------------

class TestSpec:
    def test_missing_is_the_default(self):
        assert plot_order_spec({}) == DEFAULT
        assert plot_order_spec({"plot_order": None}) == DEFAULT

    def test_shipped_options_are_the_default(self):
        import yaml
        cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        assert plot_order_spec(cfg) == DEFAULT

    def test_partial_block_keeps_other_defaults(self):
        spec = plot_order_spec({"plot_order": {"group_by": "sample"}})
        assert spec == {"group_by": "sample", "samples": "alphabetical", "marks": "default"}

    def test_factor_levels_and_mark_list(self):
        spec = plot_order_spec({"plot_order": {
            "samples": {"genotype": ["WT", "met1"], "tissue": ["leaf"]},
            "marks": ["H3K9me2", "mC", "ATAC"]}})
        assert spec["samples"] == [("genotype", ["WT", "met1"]), ("tissue", ["leaf"])]
        assert spec["marks"] == ["H3K9me2", "mC", "ATAC"]

    @pytest.mark.parametrize("levels", [[1, 2], [1.1], [True], ["WT", None]])
    def test_unquoted_levels_are_refused(self, levels):
        # YAML turns 01 into 1 and yes into True, which would never match the
        # Levels text: the user is asked to quote them.
        with pytest.raises(ValueError, match="quote"):
            plot_order_spec({"plot_order": {"samples": {"day": levels}}})

    def test_quoted_numeric_levels(self):
        import yaml
        cfg = yaml.safe_load('plot_order: {samples: {day: ["01", "1.10"]}}')
        assert plot_order_spec(cfg)["samples"] == [("day", ["01", "1.10"])]

    @pytest.mark.parametrize("value,match", [
        ("sheet", "must be a mapping"),
        ({"order": "x"}, "unknown key"),
        ({"group_by": "assay"}, "group_by"),
        ({"samples": "random"}, "samples"),
        ({"samples": {"genotype": "WT"}}, "list of its levels"),
        ({"samples": {"genotype": ["WT", "WT"]}}, "more than once"),
        ({"samples": ["WT"]}, "samples"),
        ({"marks": "alphabetical"}, "marks"),
        ({"marks": ["ATAC", ""]}, "marks"),
        ({"marks": ["ATAC", "ATAC"]}, "more than once"),
    ])
    def test_errors(self, value, match):
        with pytest.raises(ValueError, match=match):
            plot_order_spec({"plot_order": value})

    def test_unknown_factor_warns(self):
        spec = plot_order_spec({"plot_order": {"samples": {"genotpye": ["WT"]}}})
        (w,) = plot_order_warnings(spec, ["genotype", "tissue"])
        assert "genotpye" in w
        assert plot_order_warnings(plot_order_spec({}), ["genotype"]) == []


# --- sort keys -------------------------------------------------------------------

ROWS = [  # (name, Levels, sheet row) in the pipeline's alphabetical order
    ("a", "genotype:WT,tissue:root", 3),
    ("b", "genotype:met1,tissue:leaf", 0),
    ("c", "genotype:ddm1,tissue:leaf", 2),
    ("d", "genotype:WT,tissue:leaf", 1),
]


def _order(spec):
    keys = sample_keys(ROWS, spec)
    return sorted(keys, key=lambda n: keys[n][1])


def test_alphabetical_keeps_the_pipeline_order():
    assert _order(dict(DEFAULT)) == ["a", "b", "c", "d"]


def test_sheet_order():
    assert _order(dict(DEFAULT, samples="sheet")) == ["b", "d", "c", "a"]


def test_factor_levels_first_factor_first_unlisted_last():
    spec = plot_order_spec({"plot_order": {"samples": {"tissue": ["leaf"], "genotype": ["WT"]}}})
    # leaf before the unlisted root; within leaf, WT, then the unlisted
    # ddm1 and met1 alphabetically.
    assert _order(spec) == ["d", "c", "b", "a"]


def test_mark_list_names_marks_and_families():
    spec = plot_order_spec({"plot_order": {"marks": ["mCHH", "mC", "ATAC", "H3K4me3"]}})
    marks = [("ChIP", "H3K9me2"), ("ATAC", "ATAC"), ("mC", "mCG"), ("mC", "mCHH"),
             ("RNA", "RNAseq"), ("mC", "mCHG")]
    got = [m for _, m in sorted(marks, key=lambda fm: mark_key(*fm, spec))]
    # mCHH named itself, then the mC family in default order, ATAC, then the
    # unlisted marks in default order; H3K4me3 names no sample and is ignored.
    assert got == ["mCHH", "mCG", "mCHG", "ATAC", "H3K9me2", "RNAseq"]


def test_mark_sheet_order():
    spec = dict(DEFAULT, marks="sheet")
    first = {"RNAseq": 0, "H3K9me2": 4}
    marks = [("ChIP", "H3K9me2"), ("RNA", "RNAseq"), ("ATAC", "ATAC")]
    got = [m for _, m in sorted(marks, key=lambda fm: mark_key(*fm, spec, first))]
    assert got == ["RNAseq", "H3K9me2", "ATAC"]


def test_column_key_group_by():
    s_keys = sample_keys(ROWS, dict(DEFAULT))
    cols = [{"name": n, "family": f, "mark": m, "rep": 0, "strand": 0}
            for n in ("b", "a") for f, m in (("RNA", "RNAseq"), ("ChIP", "H3K9me2"))]
    by_mark = sorted(cols, key=lambda e: column_key(e, dict(DEFAULT), s_keys))
    assert [(e["mark"], e["name"]) for e in by_mark] == [
        ("H3K9me2", "a"), ("H3K9me2", "b"), ("RNAseq", "a"), ("RNAseq", "b")]
    spec = dict(DEFAULT, group_by="sample")
    by_sample = sorted(cols, key=lambda e: column_key(e, spec, s_keys))
    assert [(e["name"], e["mark"]) for e in by_sample] == [
        ("a", "H3K9me2"), ("a", "RNAseq"), ("b", "H3K9me2"), ("b", "RNAseq")]


def test_colours_follow_the_sample_order():
    names = [n for n, _, _ in ROWS]
    labels = ["WT_root", "met1_leaf", "ddm1_leaf", "WT_leaf"]
    s_keys = sample_keys(ROWS, dict(DEFAULT))
    assert colour_order(names, labels, dict(DEFAULT), s_keys) == sorted(labels)
    spec = dict(DEFAULT, samples="sheet")
    assert colour_order(names, labels, spec, sample_keys(ROWS, spec)) == [
        "met1_leaf", "WT_leaf", "ddm1_leaf", "WT_root"]


def test_sheet_row_survives_the_sort():
    df = read_sample_sheet(str(tpl.DATA / COLCEN))
    assert sorted(df["sheet_row"]) == list(range(len(df)))
    first = df.loc[df["sheet_row"] == 0].iloc[0]
    assert (first["Assay"], first["IP_target"]) == ("ChIP", "CenH3")


# --- _plot_columns -------------------------------------------------------------

def _columns(plot_order=None, env="all", strand="unstranded", allreps=False, sheet=COLCEN):
    ns, genome = tpl._builders(sheet, allreps, plot_order=plot_order)
    wc = SimpleNamespace(ref_genome=genome, env=env, strand=strand)
    return ns, wc, ns["_plot_columns"](wc)


def _display_keys(ns, wc):
    return [line.split("\t", 1)[0] for line in ns["define_key_for_plots"](wc, "display").splitlines()]


@pytest.mark.parametrize("allreps", [False, True])
@pytest.mark.parametrize("env", ["all", "ChIP", "RNA", "sRNA", "mC", "ATAC"])
@pytest.mark.parametrize("strand", ["unstranded", "plus"])
def test_default_order_is_the_matrix_order(env, strand, allreps):
    """Without plot_order the plots draw the columns in the order of the
    matrix."""
    ns, wc, c = _columns(env=env, strand=strand, allreps=allreps)
    assert [c["keys"][i] for i in c["plot_index"]] == c["keys"]
    shown = [k for k in _display_keys(ns, SimpleNamespace(ref_genome=wc.ref_genome, env=env))
             if k in set(c["keys"])]
    assert shown == c["keys"]


ORDERS = [
    {"group_by": "sample"},
    {"samples": "sheet"},
    {"marks": "sheet"},
    {"samples": {"genotype": ["rdr126ddm1", "Col0"], "tissue": ["seedling", "leaf"]},
     "marks": ["mC", "RNAseq", "H3K9me2"]},
]


@pytest.mark.parametrize("order", ORDERS)
@pytest.mark.parametrize("strand", ["unstranded", "plus"])
def test_order_never_moves_data_lists(order, strand):
    """bigwigs, keys and the browser's extraction table feed data steps:
    they stay in the default order whatever plot_order says, so an order
    change reruns no matrix and no extraction."""
    _, _, base = _columns(strand=strand)
    _, _, c = _columns(order, strand=strand)
    for field in ("bigwigs", "keys", "tracks"):
        assert c[field] == base[field]
    assert sorted(c["plot_index"]) == list(range(len(c["keys"])))


@pytest.mark.parametrize("order", ORDERS)
def test_display_order_is_one_order_for_both_passes(order):
    """The display table holds both strand passes; each pass's columns come
    out of it in that pass's plot order."""
    for strand in ("unstranded", "plus"):
        ns, wc, c = _columns(order, strand=strand)
        want = [c["keys"][i] for i in c["plot_index"]]
        shown = [k for k in _display_keys(ns, SimpleNamespace(ref_genome=wc.ref_genome, env="all"))
                 if k in set(want)]
        assert shown == want


def _plot_order(c):
    """(sample id, track) per column in plot order: a key is {sid}__{track},
    and an analysis sid holds '__' itself (ChIP_broad__Col0_leaf__CenH3__ColCEN)."""
    return [(c["keys"][i].rsplit("__", 1)[0], c["tracks"][i]) for i in c["plot_index"]]


@pytest.mark.parametrize("samples", ["alphabetical", "sheet", {"genotype": ["ddm1"]}])
def test_group_by_sample_keeps_each_sample_together(samples):
    """A sample is its Levels: every assay and mark of Col0 leaf side by side."""
    _, _, c = _columns({"group_by": "sample", "samples": samples})
    levels = [n.split("__")[1] for n, _ in _plot_order(c)]
    runs = [lv for i, lv in enumerate(levels) if i == 0 or levels[i - 1] != lv]
    assert len(runs) == len(set(levels))
    if samples == "sheet":
        # Col0 leaf (first row of the sheet) comes first, then rdr126 leaf.
        assert runs[:2] == ["Col0_leaf", "rdr126_leaf"]


def test_marks_list_and_factor_levels():
    order = ORDERS[3]
    _, _, c = _columns(order)
    tracks = [t for _, t in _plot_order(c)]
    first_non_mc = next(i for i, t in enumerate(tracks) if not t.startswith("mC"))
    assert all(t.startswith("mC") for t in tracks[:first_non_mc])
    assert tracks[first_non_mc].startswith("RNAseq")  # RNAseq_plus: stranded track
    # mC columns: rdr126ddm1 (dmC) first, then Col0 seedling before Col0
    # flower (unlisted tissue), then the unlisted genotype suvh1.
    mc_samples = []
    for n, t in _plot_order(c):
        if t == "mCG":
            mc_samples.append(n)
    assert mc_samples[0].startswith("dmC__rdr126ddm1_leaf")
    seedling = [i for i, n in enumerate(mc_samples) if "Col0_seedling" in n]
    flower = [i for i, n in enumerate(mc_samples) if "Col0_flower" in n]
    suvh1 = [i for i, n in enumerate(mc_samples) if "suvh1_" in n]
    assert max(seedling) < min(flower) < min(suvh1)


def test_sheet_order_follows_first_rows():
    _, _, c = _columns({"samples": "sheet", "marks": "sheet"}, env="ChIP")
    # CenH3 comes first in the sheet (Col0 leaf, then rdr126 leaf), then
    # H3K9me2, SUVH1, and the CUT&RUN H3K27me3.
    assert [t for _, t in _plot_order(c)] == ["CenH3", "CenH3", "H3K9me2", "SUVH1", "H3K27me3"]
    assert [n.split("__")[1] for n, _ in _plot_order(c)][:2] == ["Col0_leaf", "rdr126_leaf"]


def test_colours_are_one_per_sample_across_envs():
    order = {"samples": "sheet"}
    seen = {}
    for env in ("all", "ChIP", "RNA", "mC", "ATAC", "sRNA"):
        ns, wc, c = _columns(order, env=env)
        for key, colour in zip(c["keys"], c["colors"]):
            levels = key.split("__")[1]
            assert seen.setdefault(levels, colour) == colour, (env, key)


def test_browser_display_is_in_plot_order():
    ns, wc, c = _columns({"group_by": "sample"}, env="ChIP")
    wc = SimpleNamespace(ref_genome=wc.ref_genome, env="ChIP", target_name="t", regionID="line1")
    rows = [line.split("\t")[0] for line in ns["define_key_for_plots"](wc, "browser_display").splitlines()]
    assert rows == [c["keys"][i] for i in c["plot_index"]]


# --- matrix_sample_labels.py ---------------------------------------------------

def _write_matrix(path, keys, nbins=2, values=None):
    header = {"upstream": [0] * len(keys), "downstream": [0] * len(keys), "body": [nbins * 10] * len(keys),
              "bin size": [10] * len(keys), "ref point": [None] * len(keys),
              "unscaled 5 prime": [0] * len(keys), "unscaled 3 prime": [0] * len(keys),
              "group_labels": ["genes"], "group_boundaries": [0, 1],
              "sample_labels": keys,
              "sample_boundaries": [i * nbins for i in range(len(keys) + 1)]}
    vals = values or [float(i + 1) for i in range(len(keys) * nbins)]
    with gzip.open(path, "wt") as fh:
        fh.write("@" + json.dumps(header) + "\n")
        fh.write("\t".join(["chr1", "0", "100", "g1", "0", "+"] + [str(v) for v in vals]) + "\n")


def test_labeller_prints_display_order(tmp_path):
    matrix = tmp_path / "m.gz"
    _write_matrix(matrix, ["a__X", "b__X", "c__X"])
    display = tmp_path / "d.tsv"
    display.write_text("c__X\tC\nzz__Y\tZ\na__X\tA\nb__X\tB\n")
    assert [r.split("\t")[0] for r in display_rows(str(matrix), str(display))] == ["c__X", "a__X", "b__X"]


# --- R: drawn in display order --------------------------------------------------

_needs_r = pytest.mark.skipif(
    shutil.which("Rscript") is None
    or subprocess.run(["Rscript", "-e", "library(data.table); library(jsonlite)"],
                      capture_output=True).returncode != 0,
    reason="Rscript with data.table/jsonlite not found")


@_needs_r
def test_order_samples_moves_columns_with_their_values(tmp_path):
    matrix = tmp_path / "m.gz"
    _write_matrix(matrix, ["a__X", "b__X", "c__X"])
    code = f"""
    source("{REPO / 'workflow' / 'scripts' / 'matrix_io.R'}")
    m <- read_matrix("{matrix}")
    m <- order_samples(m, c("c__X", "a__X", "b__X"))
    d <- group_means(m)
    cat(levels(d$sample), "\\n")
    cat(d$value[d$sample == "c__X"], "\\n")
    r <- try(order_samples(m, c("a__X", "b__X")), silent = TRUE)
    cat(inherits(r, "try-error"), "\\n")
    """
    proc = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    lines = proc.stdout.splitlines()
    assert lines[0].split() == ["c__X", "a__X", "b__X"]
    assert lines[1].split() == ["5", "6"]
    assert lines[2].strip() == "TRUE"


# --- R: the heatmap and profile scripts on a reordered display table ----------

from . import test_heatmap as th  # noqa: E402
from . import test_profile as tp  # noqa: E402


@th.needs_ch
def test_heatmap_draws_display_order_with_each_column_keeping_its_scale(tmp_path):
    """R_heatmap.R reads params_heatmap (matrix order) before moving the
    columns to the display order: each heatmap keeps its own z limits."""
    matrix, cols, scales = tmp_path / "m.gz", tmp_path / "cols.tsv", tmp_path / "s.txt"
    th.build(matrix)
    order = list(reversed(th.ALL_KEYS))
    th.columns_tsv(cols, order)
    th.scales_txt(scales)                     # zMin of the i-th matrix column = i
    proc, pdf, _ = th.run_script(tmp_path, matrix, cols, scales)
    assert proc.returncode == 0, proc.stderr
    assert pdf.stat().st_size > 0
    # The script's own steps, to look at the figure it draws.
    out = th.run_r_ok(f"""
    m <- read_matrix_table("{matrix}")
    display <- read_display_table("{cols}")
    zlim <- read_heatmap_zlim("{scales}", m$samples$label)
    m <- order_samples(m, display$key)
    t <- epicc_theme(NULL)
    prep <- prepare_heatmap(m, display, t, "descend", "mean", "mean", "all")
    ylim <- profile_limits(m, prep$d, "type")
    fig <- build_heatmap(m, display, t, prep, zlim, ylim, "regions")
    cat(names(fig$list), "\\n")
    cat(vapply(m$samples$label, function(k) scale_for_column(zlim, k)$zmin, 0), "\\n")
    """)
    names, zmins = out.splitlines()[:2]
    assert names.split() == order
    assert [float(z) for z in zmins.split()] == [float(th.ALL_KEYS.index(k)) for k in order]


@_needs_r
def test_profile_panels_follow_display_order(tmp_path):
    matrix, cols = tmp_path / "m.gz", tmp_path / "cols.tsv"
    tp.build(matrix, tp.MOST_KEYS, tp.MOST_GROUPS)
    order = tp.MOST_KEYS[2:] + tp.MOST_KEYS[:2]
    tp.columns_tsv(cols, order)
    proc, p1, p2 = tp.run_script(tmp_path, matrix, cols)
    assert proc.returncode == 0, proc.stderr
    assert p1.stat().st_size > 0 and p2.stat().st_size > 0
    out = tp.run_r_ok(f"""
    original <- read_matrix("{matrix}")
    display <- read_display_table("{cols}")
    m <- order_samples(original, display$key)
    t <- epicc_theme(NULL)
    d <- profile_data(m, "mean", .spread(t))
    limits <- profile_limits(m, d, scale_mode("type"))
    p <- plot_profile_per_column(m, display, t, limits, "mean", "regions", "signal", data = d)
    cat(unlist(lapply(p$rows, function(r) levels(r$data$panel))), "\\n")
    # each panel's curve is its own column's
    a <- group_means(original)
    b <- group_means(m)
    ok <- all(vapply(display$key, function(k)
      isTRUE(all.equal(a$value[a$sample == k], b$value[b$sample == k])), TRUE))
    cat(ok, "\\n")
    """)
    panels, ok = out.splitlines()[:2]
    assert panels.split() == order
    assert ok.strip() == "TRUE"


def _wide_sheet(path, n=22):
    head = "Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\tPeak_type\tComments\n"
    rows = [f"RNAseq\tG\tgenotype:g{i:02d}\trep1\tSRR{1000 + i}\tSE\t\t\t\t" for i in range(1, n + 1)]
    rows += [f"ATAC\tG\tgenotype:g{i:02d}\trep1\tSRR{2000 + i}\tSE\t\t\t\t" for i in (1, n)]
    path.write_text(head + "\n".join(rows) + "\n")


@pytest.mark.parametrize("n,palette", [(3, "tab10"), (10, "tab10"), (11, "tab20")])
def test_tab10_up_to_ten_levels(tmp_path, n, palette):
    """Up to 10 levels in a genome, samples take tab10's distinct hues; past
    that tab20, whose neighbours are a dark and a light shade of one hue."""
    sheet = tmp_path / "wide.tsv"
    _wide_sheet(sheet, n)
    ns, genome = tpl._builders(str(sheet), False)
    rna = ns["_plot_columns"](SimpleNamespace(ref_genome=genome, env="RNA", strand="unstranded"))
    colours = list(dict.fromkeys(c for _, c in sorted(zip(rna["sortkeys"], rna["colors"]))))  # plus, minus
    assert colours == ns["_PALETTES"][palette][:n]


@pytest.mark.parametrize("n,shared", [(19, True), (24, False)])
def test_colours_shared_across_plots_up_to_20_levels(tmp_path, n, shared):
    """tab20 repeats past 20 colours: past 20 levels in a genome, each plot is
    coloured over its own samples so none of them share a colour."""
    sheet = tmp_path / "wide.tsv"
    _wide_sheet(sheet, n)
    ns, genome = tpl._builders(str(sheet), False)
    atac = ns["_plot_columns"](SimpleNamespace(ref_genome=genome, env="ATAC", strand="unstranded"))
    rna = ns["_plot_columns"](SimpleNamespace(ref_genome=genome, env="RNA", strand="unstranded"))
    assert len(set(atac["colors"])) == 2
    rna_colour = {k.split("__")[1]: c for k, c in zip(rna["keys"], rna["colors"])}
    atac_colour = {k.split("__")[1]: c for k, c in zip(atac["keys"], atac["colors"])}
    last = f"g{n:02d}"
    assert (atac_colour["g01"] == rna_colour["g01"] and atac_colour[last] == rna_colour[last]) == shared
