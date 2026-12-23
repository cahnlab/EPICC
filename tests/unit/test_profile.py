"""R_profile.R / plot_profile.R: Profile__ and Profile_pergroup__ drawn in R.

The matrices are written in deeptools' format (test_matrix_io.write_matrix):
a `most`-style matrix with interleaved stranded columns and a nostrand group,
and an mC matrix (sample x context columns, NaNs). The checks look inside the
built ggplots (ggplot_build) rather than at pixels: which y range each panel
got, and which values each line draws.
"""

import json
import math
import re
import subprocess
from pathlib import Path

import pytest

from .test_matrix_io import needs_r, write_matrix

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
SCRIPT = SCRIPTS / "R_profile.R"
SMK = REPO / "workflow" / "rules" / "combined_analysis.smk"
NAN = float("nan")
NBINS = 4

MOST_KEYS = ["WT__H3K9me2", "ddm1__H3K9me2", "WT__RNA_plus", "WT__RNA_minus",
             "ddm1__RNA_plus", "ddm1__RNA_minus", "WT__H3K4me3"]
MOST_GROUPS = [("genes", 5), ("genes_nostrand", 3)]
MC_KEYS = ["WT__mCG", "ddm1__mCG", "WT__mCHG", "ddm1__mCHG"]
COLOURS = {"WT": "#1f77b4", "ddm1": "#ff7f0e"}


def _level(key):
    mark = key.split("__")[-1]
    base = {"H3K9me2": 50, "RNA_plus": 8, "RNA_minus": 1, "H3K4me3": 0.05,
            "mCG": 60, "mCHG": 20}[mark]
    return base * (0.5 if key.startswith("ddm1") else 1)


def build(path, keys, groups, nan_every=0, nbins=NBINS, bin_size=100):
    rows, r = [], 0
    for g, n in groups:
        for i in range(n):
            vals = []
            for k in keys:
                lv = _level(k)
                v = [lv * (1 + ((r * 3 + b * 5 + len(k)) % 7) / 7) for b in range(nbins)]
                if nan_every and r % nan_every == 0:
                    v[1] = NAN
                vals += v
            strand = "." if g.endswith("nostrand") else "+-"[i % 2]
            rows.append((("chr1", r * 100, r * 100 + 50, f"{g}{i}", 0, strand), vals))
            r += 1
    write_matrix(path, groups, keys, rows, body=nbins * bin_size, bin_size=bin_size,
                 upstream=0, downstream=0)
    return rows


def columns_tsv(path, keys):
    lines = []
    for k in keys:
        sample, track = k.split("__")
        lines.append(f"{k}\t{sample} {track}\t{COLOURS[sample]}\t{track}\t{sample}")
    path.write_text("\n".join(lines) + "\n")


def run_r(code):
    prog = "".join(f'source("{SCRIPTS / f}")\n' for f in
                   ("matrix_io.R", "plot_scales.R", "plot_theme.R", "plot_profile.R")) + code
    return subprocess.run(["Rscript", "-e", prog], capture_output=True, text=True)


def run_r_ok(code):
    proc = run_r(code)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout


def run_script(tmp, matrix, cols, env="most", mode="type", average="mean", theme=None):
    out1, out2, out3 = tmp / "p1.pdf", tmp / "p2.pdf", tmp / "p3.pdf"
    args = ["Rscript", str(SCRIPT), str(matrix), str(cols), "regions", env, mode, average,
            str(out1), str(out2), str(out3)]
    if theme is not None:
        args.append(str(theme))
    return subprocess.run(args, capture_output=True, text=True), out1, out2


@pytest.fixture
def most(tmp_path):
    path, cols = tmp_path / "most.gz", tmp_path / "cols.tsv"
    rows = build(path, MOST_KEYS, MOST_GROUPS)
    columns_tsv(cols, MOST_KEYS)
    return path, cols, rows


@pytest.fixture
def mc(tmp_path):
    path, cols = tmp_path / "mc.gz", tmp_path / "mc_cols.tsv"
    rows = build(path, MC_KEYS, [("all_TEs", 4), ("all_TEs_nostrand", 2)], nan_every=3)
    columns_tsv(cols, MC_KEYS)
    return path, cols, rows


# Every panel's y range and its facet value, from ggplot_build.
PANEL_RANGES = '''
panel_ranges <- function(p, var) {
  # Profile__ is a column of row plots (plot_profile_per_column()$rows).
  if (!inherits(p, "ggplot")) { for (q in p) panel_ranges(q, var); return(invisible()) }
  b <- ggplot_build(p)
  lay <- b$layout$layout
  for (k in seq_len(nrow(lay))) {
    r <- b$layout$panel_params[[k]]$y.range
    cat(as.character(lay[[var]][k]), sprintf("%.10g", r), "\\n", sep = "\\t")
  }
}
display <- function(path) read_display_table(path)
'''


def parse_ranges(out):
    res = {}
    for line in out.strip().splitlines():
        f = [x for x in line.split("\t") if x.strip()]
        res.setdefault(f[0], []).append((float(f[1]), float(f[2])))
    return res


@needs_r
class TestScript:
    @pytest.mark.parametrize("mode", ["type", "sample", "default", "shared"])
    @pytest.mark.parametrize("average", ["mean", "median"])
    def test_draws_both_pdfs(self, most, tmp_path, mode, average):
        path, cols, _ = most
        proc, p1, p2 = run_script(tmp_path, path, cols, mode=mode, average=average)
        assert proc.returncode == 0, proc.stderr
        assert p1.read_bytes().startswith(b"%PDF") and p2.read_bytes().startswith(b"%PDF")

    @pytest.mark.parametrize("mode", ["type", "default", "shared"])
    def test_mc(self, mc, tmp_path, mode):
        path, cols, _ = mc
        proc, p1, p2 = run_script(tmp_path, path, cols, env="mC", mode=mode)
        assert proc.returncode == 0, proc.stderr
        assert p2.read_bytes().startswith(b"%PDF")

    def test_one_context_whose_labels_dropped_it(self, tmp_path):
        # methylation_contexts: [CG]: the series is the whole label.
        path, cols = tmp_path / "cg.gz", tmp_path / "cg.tsv"
        build(path, ["WT__mCG", "ddm1__mCG"], [("all_genes", 3)])
        cols.write_text("WT__mCG\tWT\t#1f77b4\tmCG\tWT\nddm1__mCG\tddm1\t#ff7f0e\tmCG\tddm1\n")
        proc, _, p2 = run_script(tmp_path, path, cols, env="mC")
        assert proc.returncode == 0, proc.stderr

    def test_display_must_match_the_matrix(self, most, tmp_path):
        path, cols, _ = most
        columns_tsv(cols, MOST_KEYS[:-1])
        proc, _, _ = run_script(tmp_path, path, cols)
        assert proc.returncode != 0
        assert "do not match the matrix columns" in proc.stderr

    def test_mc_needs_a_series(self, mc, tmp_path):
        path, cols, _ = mc
        cols.write_text("".join(f"{k}\t{k}\t#1f77b4\t{k.split('__')[1]}\t\n" for k in MC_KEYS))
        proc, _, _ = run_script(tmp_path, path, cols, env="mC")
        assert proc.returncode != 0
        assert "series" in proc.stderr

    def test_theme_file(self, most, tmp_path):
        path, cols, _ = most
        theme = tmp_path / "t.json"
        theme.write_text(json.dumps({"theme": "presentation",
                                     "overrides": {"line_width": 1.5, "profile_type": "se"}}))
        proc, _, _ = run_script(tmp_path, path, cols, theme=theme)
        assert proc.returncode == 0, proc.stderr
        theme.write_text(json.dumps({"theme": "default", "overrides": {"nope": 1}}))
        proc, _, _ = run_script(tmp_path, path, cols, theme=theme)
        assert proc.returncode != 0
        assert "nope" in proc.stderr

    @pytest.mark.parametrize("ptype", ["fill", "se", "std"])
    def test_profile_types(self, most, tmp_path, ptype):
        path, cols, _ = most
        theme = tmp_path / "t.json"
        theme.write_text(json.dumps({"theme": "default", "overrides": {"profile_type": ptype}}))
        proc, p1, _ = run_script(tmp_path, path, cols, theme=theme)
        assert proc.returncode == 0, proc.stderr


@needs_r
class TestLimits:
    @pytest.mark.parametrize("mode", ["type", "sample"])
    def test_each_column_panel_gets_its_own_columns_limits(self, most, mode):
        """Profile__ on an interleaved stranded matrix: panel `key` spans
        exactly the y range profile_ylims() gives that key -- looked up by
        key, not by position within a mark."""
        path, cols, _ = most
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            lim <- profile_limits(m, profile_data(m, "mean"), "{mode}")
            s <- profile_ylims(m$samples$label, group_means(m, "mean"), "{mode}")
            p <- plot_profile_per_column(m, display("{cols}"), epicc_theme(), lim)$rows
            panel_ranges(p, "panel")
            for (k in m$samples$label) {{
              r <- s[s$key == k, ]
              cat("want", k, sprintf("%.10g", c(r$ymin, r$ymax)), "\\n", sep = "\\t")
            }}''')
        got, want = {}, {}
        for line in out.strip().splitlines():
            f = [x for x in line.split("\t") if x.strip()]
            if f[0] == "want":
                want[f[1]] = (float(f[2]), float(f[3]))
            else:
                got[f[0]] = (float(f[1]), float(f[2]))
        assert list(got) == MOST_KEYS
        for k in MOST_KEYS:
            assert got[k] == pytest.approx(want[k], rel=1e-9), k
        # type mode: RNA_plus and RNA_minus are different marks
        if mode == "type":
            assert got["WT__RNA_plus"] == got["ddm1__RNA_plus"] != got["WT__RNA_minus"]

    def test_per_group_shares_one_range(self, most):
        path, cols, _ = most
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            lim <- profile_limits(m, profile_data(m, "mean"), "type")
            p <- plot_profile_per_group(m, display("{cols}"), epicc_theme(), lim)$plot
            panel_ranges(p, "region")
            cat("want", sprintf("%.10g", shared_ylim(lim)), "\\n", sep = "\\t")''')
        r = parse_ranges(out)
        want = r.pop("want")[0]
        assert list(r) == ["genes(5)", "genes_nostrand(3)"]
        for rng in r.values():
            assert rng[0] == pytest.approx(want, rel=1e-9)

    def test_default_mode_is_one_shared_range(self, most):
        """heatmaps_scales: default: every panel shares default_ylim()'s
        range."""
        path, cols, _ = most
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            lim <- profile_limits(m, profile_data(m, "mean"), "default")
            y <- default_ylim(group_means(m, "mean"))
            p <- plot_profile_per_column(m, display("{cols}"), epicc_theme(), lim)$rows
            panel_ranges(p, "panel")
            cat("want", sprintf("%.10g", y), "\\n", sep = "\\t")''')
        r = parse_ranges(out)
        want = r.pop("want")[0]
        assert len({v[0] for v in r.values()}) == 1
        assert next(iter(r.values()))[0] == pytest.approx(want, rel=1e-9)

    def test_mc_context_panels_share_their_contexts_range(self, mc):
        path, cols, _ = mc
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            lim <- profile_limits(m, profile_data(m, "mean"), "sample")
            dsp <- display("{cols}")
            p <- plot_profile_by_context(m, dsp, epicc_theme(), lim)$plot
            panel_ranges(p, "context")
            for (ctx in c("mCG", "mCHG"))
              cat("want", ctx, sprintf("%.10g", shared_ylim(lim[dsp$track == ctx, ])), "\\n", sep = "\\t")''')
        got, want = {}, {}
        for line in out.strip().splitlines():
            f = [x for x in line.split("\t") if x.strip()]
            if f[0] == "want":
                want[f[1]] = (float(f[2]), float(f[3]))
            else:
                got.setdefault(f[0], []).append((float(f[1]), float(f[2])))
        assert set(got) == {"mCG", "mCHG"}
        for ctx, ranges in got.items():
            assert len(ranges) == 2  # one panel per region group
            for rng in ranges:
                assert rng == pytest.approx(want[ctx], rel=1e-9)

    def test_default_mode_profile_panels_each_autoscale(self, mc):
        """Profile__ under default: each panel on its own curves' range, so
        mCHG isn't drawn on mCG's (the per-context panels autoscale too)."""
        path, cols, _ = mc
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            lim <- profile_limits(m, d, "default", per_column = TRUE)
            p <- plot_profile_per_column(m, display("{cols}"), epicc_theme(), lim, data = d)$rows
            panel_ranges(p, "panel")
            for (k in m$samples$label)
              cat("want", k, sprintf("%.10g", default_ylim(d[d$sample == k, ])), "\\n", sep = "\\t")''')
        got, want = {}, {}
        for line in out.strip().splitlines():
            f = [x for x in line.split("\t") if x.strip()]
            if f[0] == "want":
                want[f[1]] = (float(f[2]), float(f[3]))
            else:
                got[f[0]] = (float(f[1]), float(f[2]))
        for k in MC_KEYS:
            assert got[k] == pytest.approx(want[k], rel=1e-9), k
        assert got["WT__mCHG"][1] < got["WT__mCG"][0]


@needs_r
class TestAllEnv:
    """The `all` matrix is matrix_join_all.py's join of a `most` and an mC
    matrix: repeated bins at the common bin size, 0-filled non-mC rows and
    NaN mC values side by side."""

    KEYS = ["WT__H3K9me2", "WT__H3K4me3"] + MC_KEYS

    @pytest.fixture
    def joined(self, tmp_path):
        groups = [("genes", 5), ("genes_nostrand", 3)]
        most, mc = tmp_path / "most.gz", tmp_path / "mc.gz"
        # most at bin size 50, mC at 100: the join repeats each mC bin twice.
        build(most, self.KEYS[:2], groups, nbins=2 * NBINS, bin_size=50)
        build(mc, MC_KEYS, groups, nan_every=3)
        out, cols = tmp_path / "all.gz", tmp_path / "all_cols.tsv"
        subprocess.run(["python3", str(SCRIPTS / "matrix_join_all.py"), "-o", str(out),
                        "--most", str(most), "--mc", str(mc)], check=True)
        columns_tsv(cols, self.KEYS)
        return out, cols

    @pytest.mark.parametrize("mode", ["type", "sample", "default", "shared"])
    def test_script_draws_the_joined_matrix(self, tmp_path, joined, mode):
        path, cols = joined
        proc, out1, out2 = run_script(tmp_path, path, cols, env="all", mode=mode)
        assert proc.returncode == 0, proc.stderr
        assert out1.stat().st_size > 0 and out2.stat().st_size > 0

    def test_pergroup_has_a_panel_per_mark(self, joined):
        """mC and ChIP each keep their own range in Profile_pergroup__."""
        path, cols = joined
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            p <- plot_profile_by_context(m, display("{cols}"), epicc_theme(),
                                         profile_limits(m, d, "type"), data = d)$plot
            panel_ranges(p, "context")''')
        r = parse_ranges(out)
        assert set(r) == {"H3K9me2", "H3K4me3", "mCG", "mCHG"}
        assert all(len(v) == 2 for v in r.values())  # one per region group
        assert all(hi < 1 for _, hi in r["H3K4me3"])
        assert all(lo > 20 for lo, _ in r["mCG"])

    def test_shared_puts_every_panel_on_one_range(self, joined):
        """heatmaps_scales: shared -- one y range over every curve."""
        path, cols = joined
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            p <- plot_profile_by_context(m, display("{cols}"), epicc_theme(),
                                         profile_limits(m, d, "shared"), data = d)$plot
            panel_ranges(p, "context")''')
        r = parse_ranges(out)
        assert len({rng for v in r.values() for rng in v}) == 1


@needs_r
class TestClipping:
    """A band (se, std) or a fill baseline must not widen a panel past its
    limits: two panels of one mark keep one axis, and an mC fill is not
    dragged to 0."""

    @pytest.mark.parametrize("ptype", ["se", "std", "fill"])
    def test_type_mode_panels_keep_their_marks_range(self, most, ptype):
        path, cols, _ = most
        out = run_r_ok(PANEL_RANGES + f'''
            th <- epicc_theme(); th$profile_type <- "{ptype}"
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean", .spread(th))
            lim <- profile_limits(m, d, "type")
            s <- profile_ylims(m$samples$label, group_means(m, "mean"), "type")
            p <- plot_profile_per_column(m, display("{cols}"), th, lim, data = d)$rows
            panel_ranges(p, "panel")
            for (k in m$samples$label) {{
              r <- s[s$key == k, ]
              cat("want", k, sprintf("%.10g", c(r$ymin, r$ymax)), "\\n", sep = "\\t")
            }}''')
        got, want = {}, {}
        for line in out.strip().splitlines():
            f = [x for x in line.split("\t") if x.strip()]
            if f[0] == "want":
                want[f[1]] = (float(f[2]), float(f[3]))
            else:
                got[f[0]] = (float(f[1]), float(f[2]))
        for k in MOST_KEYS:
            assert got[k] == pytest.approx(want[k], rel=1e-9), k
        assert got["WT__H3K9me2"] == got["ddm1__H3K9me2"]

    def test_band_is_clipped_to_the_panel(self, most):
        path, cols, _ = most
        out = run_r_ok(f'''
            th <- epicc_theme(); th$profile_type <- "std"
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean", "std")
            lim <- profile_limits(m, d, "type")
            ok <- TRUE
            for (p in plot_profile_per_column(m, read_display_table("{cols}"), th, lim, data = d)$rows) {{
              r <- layer_data(p, 1)
              b <- ggplot_build(p)$layout$layout
              k <- as.character(b$panel[match(r$PANEL, b$PANEL)])
              l <- lim[match(k, lim$key), ]
              ok <- ok && all(r$ymin >= l$ymin - 1e-12 & r$ymax <= l$ymax + 1e-12)
            }}
            cat(ok, any(d$lo < lim$ymin[match(d$sample, lim$key)]))''')
        # the unclipped std band does reach below the limits; drawn, it doesn't
        assert out.split() == ["TRUE", "TRUE"]

    @pytest.mark.parametrize("mode", ["type", "default"])
    def test_mc_fill_is_not_dragged_to_zero(self, mc, mode):
        path, cols, _ = mc
        out = run_r_ok(PANEL_RANGES + f'''
            th <- epicc_theme(); th$profile_type <- "fill"
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            lim <- profile_limits(m, d, "{mode}")
            p <- plot_profile_by_context(m, display("{cols}"), th, lim, use_limits = "{mode}" != "default",
                                         data = d)$plot
            panel_ranges(p, "context")''')
        r = parse_ranges(out)
        # mCG sits at 30-120: its panels must not start at 0
        assert all(lo > 20 for lo, _ in r["mCG"])


@needs_r
class TestCurves:
    @pytest.mark.parametrize("average", ["mean", "median"])
    def test_lines_are_profiles_scale(self, most, average):
        """Profile__ draws profiles_scale, the average its limits come from."""
        path, cols, rows = most
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            lim <- profile_limits(m, profile_data(m, "{average}"), "type")
            rows <- plot_profile_per_column(m, display("{cols}"), epicc_theme(), lim, "{average}")$rows
            p <- Filter(function(q) "ddm1__RNA_minus" %in% q$data$panel, rows)[[1]]
            d <- layer_data(p, 1)
            b <- ggplot_build(p)$layout$layout
            k <- b$panel[match(d$PANEL, b$PANEL)]
            sel <- k == "ddm1__RNA_minus" & d$group == min(d$group[k == "ddm1__RNA_minus"])
            cat(sprintf("%.10g", d$y[sel][order(d$x[sel])]))''')
        col = MOST_KEYS.index("ddm1__RNA_minus")
        n = MOST_GROUPS[0][1]
        want = []
        for b in range(NBINS):
            v = sorted(rows[r][1][col * NBINS + b] for r in range(n))
            want.append(sum(v) / n if average == "mean" else
                        (v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2))
        assert [float(x) for x in out.split()] == pytest.approx(want, rel=1e-6)

    def test_se_band(self, mc):
        """se = nanstd (population) / sqrt(regions with a value), per bin."""
        path, _, rows = mc
        out = run_r_ok(f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean", "se")
            s <- d[d$sample == "WT__mCG" & d$group == "all_TEs", ]
            cat(sprintf("%.10g", s$hi - s$value))''')
        got = [float(x) for x in out.split()]
        for b in range(NBINS):
            v = [rows[r][1][b] for r in range(4)]
            v = [x for x in v if not math.isnan(x)]
            mu = sum(v) / len(v)
            sd = math.sqrt(sum((x - mu) ** 2 for x in v) / len(v))
            assert got[b] == pytest.approx(sd / math.sqrt(len(v)), rel=1e-6)


def test_rule_draws_in_r_in_the_plots_env():
    text = SMK.read_text()
    block = text[text.index("rule plotting_profile_on_targetfile:"):]
    block = block[:block.index("\nrule ", 1)]
    assert "conda: CONDA_ENV_PLOTS" in block
    assert "R_profile.R" in block
    # Labels and colours stay out of every data rule; the plot rule takes them.
    assert re.search(r"display = lambda wildcards: define_key_for_plots\(wildcards, \"display\"\)",
                     block)


# --- colour = sample, dash = mark; rows; Profile_permark__; ranges --------------

def full_columns_tsv(path, rows):
    """rows: (key, label, colour, track, series, type, row, colour_label,
    dash_label, heatmap_min, heatmap_max, profile_min, profile_max)."""
    path.write_text("\n".join("\t".join(map(str, r)) for r in rows) + "\n")


INCOMPLETE = ["WT__H3K9me2", "WT__H3K4me3", "ddm1__H3K4me3"]


def _incomplete(tmp_path, ranges=None):
    path, cols = tmp_path / "inc.gz", tmp_path / "inc.tsv"
    build(path, INCOMPLETE, MOST_GROUPS)
    rows = []
    for k in INCOMPLETE:
        s, t = k.split("__")
        lo, hi = (ranges or {}).get(t, ("", ""))
        rows.append((k, f"{s}_{t}", COLOURS[s], t, s, "ChIP", t, s, t, "", "", lo, hi))
    full_columns_tsv(cols, rows)
    return path, cols


@needs_r
class TestLegends:
    def test_dash_follows_the_mark_in_an_incomplete_design(self, tmp_path):
        """ddm1 lacks H3K9me2: its H3K4me3 must still be dashed like WT's."""
        path, cols = _incomplete(tmp_path)
        out = run_r_ok(f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            p <- plot_profile_per_group(m, read_display_table("{cols}"), epicc_theme(),
                                        profile_limits(m, d, "type"), data = d)$plot
            b <- layer_data(p, 1)
            lab <- ggplot_build(p)$plot$data
            g <- unique(data.frame(colour = b$colour, linetype = b$linetype, group = b$group))
            cat(paste(g$colour, g$linetype), sep = "\\n")
            cat("titles", p$scales$get_scales("colour")$name, p$scales$get_scales("linetype")$name, "\\n")''')
        lines = out.strip().splitlines()
        pairs = {tuple(x.split()) for x in lines[:-1]}
        # WT H3K9me2 solid, WT and ddm1 H3K4me3 the same second pattern
        assert pairs == {(COLOURS["WT"], "solid"), (COLOURS["WT"], "dashed"),
                         (COLOURS["ddm1"], "dashed")}
        assert lines[-1].split()[1:] == ["sample", "mark"]

    def test_unshaded_replicates_stay_apart(self, tmp_path):
        """plot_allreps without shades: a sample's replicates share its colour,
        so the replicate joins the dash, in Profile_permark__ as in
        Profile_pergroup__."""
        keys = ["WT_rep1__H3K9me2", "WT_rep2__H3K9me2", "ddm1_rep1__H3K9me2"]
        path, cols = tmp_path / "rep.gz", tmp_path / "rep.tsv"
        build(path, keys, MOST_GROUPS)
        rows = []
        for k in keys:
            s, t = k.split("__")
            sample, rep = s.split("_")
            rows.append((k, f"{s}_{t}", COLOURS[sample], t, s, "ChIP", t, sample,
                         f"{t}_{rep}", "", "", "", ""))
        full_columns_tsv(cols, rows)
        out = run_r_ok(f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            dsp <- read_display_table("{cols}")
            lim <- profile_limits(m, d, "type")
            for (p in list(plot_profile_per_mark(m, dsp, epicc_theme(), lim, data = d)$plot,
                           plot_profile_per_group(m, dsp, epicc_theme(), lim, data = d)$plot)) {{
              b <- layer_data(p, 1)
              g <- unique(data.frame(panel = b$PANEL, colour = b$colour, linetype = b$linetype,
                                     group = b$group))
              cat("lines", nrow(g), nrow(unique(g[, c("panel", "colour", "linetype")])), "\\n")
              cat("title", p$scales$get_scales("linetype")$name, "\\n")
            }}''')
        lines = [ln.split(None, 1) for ln in out.strip().splitlines()]
        counts = [v.split() for k, v in lines if k == "lines"]
        titles = [v.strip() for k, v in lines if k == "title"]
        # every line of a panel has its own colour and dash pair
        assert all(a == b for a, b in counts)
        assert titles == ["regions, replicate", "mark, replicate"]

    def test_dash_map_repeats_past_the_cycle_with_a_message(self):
        proc = run_r('''
            th <- epicc_theme()
            d <- epicc_dash_map(th, paste0("m", 1:12))
            cat(length(th$dash_cycle), d[["m11"]] == d[["m1"]], d[["m10"]] != d[["m1"]])''')
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["10", "TRUE", "TRUE"]
        assert "share one: m1 / m11; m2 / m12" in proc.stderr


@needs_r
class TestRows:
    def test_a_row_per_mark_wrapped(self, tmp_path, monkeypatch):
        keys = [f"s{i}__A" for i in range(8)] + ["s0__B", "s1__B"]
        path, cols = tmp_path / "r.gz", tmp_path / "r.tsv"
        monkeypatch.setitem(globals(), "COLOURS",
                            dict(COLOURS, **{f"s{i}": "#123456" for i in range(8)}))
        _levels = {"A": 5, "B": 2}
        build_rows = []
        for k in keys:
            s, t = k.split("__")
            build_rows.append((k, k, "#123456", t, s, "ChIP", t, s, t, "", "", "", ""))
        full_columns_tsv(cols, build_rows)
        # reuse build() with a level per mark
        monkeypatch.setitem(globals(), "_level", lambda key: _levels[key.split("__")[-1]])
        build(path, keys, MOST_GROUPS)
        out = run_r_ok(f'''
            m <- read_matrix("{path}")
            dsp <- read_display_table("{cols}")
            cat(sapply(profile_rows(dsp, 6), paste, collapse = ","), sep = "\\n")
            th <- epicc_theme()
            r <- plot_profile_per_column(m, dsp, th, profile_limits(m, profile_data(m), "type"))
            legend_w <- epicc_legend_width(th, group_strip_labels(m))
            cat("size", (r$width - legend_w) / th$panel_width, (r$height - 0.6) / th$panel_height,
                length(r$rows), "\\n")''')
        lines = out.strip().splitlines()
        assert lines[:3] == [",".join(keys[:6]), ",".join(keys[6:8]), ",".join(keys[8:])]
        size = lines[3].split()
        assert size[1:] == ["6", "3", "3"]

    def test_script_draws_three_pdfs(self, most, tmp_path):
        path, cols, _ = most
        proc, p1, p2 = run_script(tmp_path, path, cols)
        assert proc.returncode == 0, proc.stderr
        assert (tmp_path / "p3.pdf").read_bytes().startswith(b"%PDF")


@needs_r
class TestPerMark:
    def test_a_panel_per_mark_dash_per_region_group(self, most):
        path, cols, _ = most
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            d <- profile_data(m, "mean")
            lim <- profile_limits(m, d, "type")
            p <- plot_profile_per_mark(m, display("{cols}"), epicc_theme(), lim, data = d)$plot
            panel_ranges(p, "mark")
            b <- layer_data(p, 1)
            cat("dashes", sort(unique(b$linetype)), "\\n")
            for (mk in c("H3K9me2", "RNA_plus"))
              cat("want", mk, sprintf("%.10g", shared_ylim(lim[grepl(paste0("__", mk, "$"), lim$key), ])), "\\n", sep = "\\t")''')
        got, want, dashes = {}, {}, None
        for line in out.strip().splitlines():
            f = [x for x in line.replace("\t", " ").split(" ") if x.strip()]
            if f[0] == "want":
                want[f[1]] = (float(f[2]), float(f[3]))
            elif f[0] == "dashes":
                dashes = f[1:]
            else:
                got[f[0]] = (float(f[1]), float(f[2]))
        assert list(got) == ["H3K9me2", "RNA_plus", "RNA_minus", "H3K4me3"]
        for mk in want:
            assert got[mk] == pytest.approx(want[mk], rel=1e-9)
        assert sorted(dashes) == ["dashed", "solid"]

    def test_all_env_has_every_mark_on_its_own(self, tmp_path):
        keys = ["WT__H3K9me2"] + MC_KEYS
        path, cols = tmp_path / "a.gz", tmp_path / "a.tsv"
        build(path, keys, MOST_GROUPS)
        columns_tsv(cols, keys)
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            p <- plot_profile_per_mark(m, display("{cols}"), epicc_theme(),
                                       profile_limits(m, profile_data(m), "default"),
                                       use_limits = FALSE)$plot
            panel_ranges(p, "mark")''')
        assert list(parse_ranges(out)) == ["H3K9me2", "mCG", "mCHG"]


@needs_r
class TestRanges:
    def test_profile_panels_take_the_range(self, tmp_path):
        path, cols = _incomplete(tmp_path, ranges={"H3K4me3": (-1, 9)})
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            dsp <- display("{cols}")
            d <- profile_data(m)
            lim <- profile_limits(m, d, "type")
            panel_ranges(plot_profile_per_column(m, dsp, epicc_theme(), lim, data = d)$rows, "panel")
            panel_ranges(plot_profile_per_mark(m, dsp, epicc_theme(), lim, data = d)$plot, "mark")
            panel_ranges(plot_profile_per_group(m, dsp, epicc_theme(), lim, data = d)$plot, "region")''')
        r = parse_ranges(out)
        assert r["WT__H3K4me3"] == [(-1, 9)] and r["ddm1__H3K4me3"] == [(-1, 9)]
        assert r["WT__H3K9me2"][0] != (-1, 9)
        assert r["H3K4me3"] == [(-1, 9)] and r["H3K9me2"][0] != (-1, 9)
        # one shared axis: the ranges given joined with the other columns'
        # limits, so H3K9me2 isn't clamped to the edge of H3K4me3's range
        h3k9 = r["WT__H3K9me2"][0]
        want = (min(-1, h3k9[0]), max(9, h3k9[1]))
        assert all(v == pytest.approx(want) for v in r["genes(5)"] + r["genes_nostrand(3)"])

    def test_empty_columns_do_not_widen_a_ranged_panel(self):
        out = run_r_ok('''
            d <- data.frame(sample = c("a", "a", "b", "b"), value = c(40, 50, NaN, NaN))
            cat(.curves_of(d)("b"), "|", panel_range(
              data.frame(key = c("a", "b"), profile_min = c(40, NA), profile_max = c(60, NA)),
              c("a", "b"), .curves_of(d)), "\\n")''')
        assert out.split() == ["NA", "NA", "|", "40", "60"]

    def test_a_range_for_one_mark_does_not_flatten_another(self, tmp_path):
        """A narrow range for H3K4me3, with H3K9me2 far above it."""
        path, cols = _incomplete(tmp_path, ranges={"H3K4me3": (0, 0.001)})
        out = run_r_ok(PANEL_RANGES + f'''
            m <- read_matrix("{path}")
            dsp <- display("{cols}")
            d <- profile_data(m)
            lim <- profile_limits(m, d, "type")
            panel_ranges(plot_profile_per_group(m, dsp, epicc_theme(), lim, data = d)$plot, "region")
            panel_ranges(plot_profile_per_column(m, dsp, epicc_theme(), lim, data = d)$rows, "panel")''')
        r = parse_ranges(out)
        lo, hi = r["genes(5)"][0]
        assert lo <= 0 and hi >= r["WT__H3K9me2"][0][1] > 0.001


@needs_r
@pytest.mark.parametrize("reps", [False, True])
def test_per_mark_profile_names_each_sample_once(tmp_path, reps):
    """Profile_pergroup__ of all/mC has one mark per panel: the legend names
    each sample once by colour (colour_label), whatever its assay, and a dash
    legend only for lines of one panel sharing a colour. It coloured by
    series before, so one sample read WT_ChIP, WT and WT_WGBS."""
    keys = ["WT__H3K9me2", "ddm1__H3K9me2", "WT__mCG", "ddm1__mCG"]
    series = ["WT_ChIP", "ddm1_ChIP", "WT_WGBS", "ddm1_WGBS"]
    if reps:
        keys, series = keys + ["WT2__mCG"], series + ["WT_WGBS_rep2"]
    path, cols = tmp_path / "m.gz", tmp_path / "cols.tsv"
    build(path, keys, [("genes", 4)])
    colour = {"WT": "#1f77b4", "ddm1": "#ff7f0e", "WT2": "#1f77b4"}
    rows = []
    for k, s in zip(keys, series):
        sample, mark = k.split("__")
        label = "WT" if sample == "WT2" else sample
        dash = f"{mark}_rep2" if sample == "WT2" else f"{mark}_rep1"
        rows.append("\t".join([k, s, colour[sample], mark, s, mark, mark, label, dash]))
    cols.write_text("\n".join(rows) + "\n")
    out = run_r_ok(f'''
        m <- read_matrix("{path}")
        dsp <- read_display_table("{cols}")
        lim <- profile_limits(m, profile_data(m, "mean"), "type")
        p <- plot_profile_by_context(m, dsp, epicc_theme(), lim)$plot
        b <- ggplot_build(p)
        cat(b$plot$scales$get_scales("colour")$get_limits(), "\\n")
        cat(!is.null(p$scales$get_scales("linetype")), "\\n")''')
    colours, has_dash = out.strip().splitlines()[:2]
    assert colours.split() == ["WT", "ddm1"]
    assert has_dash.strip() == ("TRUE" if reps else "FALSE")
