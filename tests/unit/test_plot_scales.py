"""plot_scales.R: heatmap colour limits and average-profile y limits per
matrix column, for `heatmaps_scales: type | sample`.

The fixture matrix has the cases that are easy to break:
  - two marks with ranges two orders of magnitude apart (H3K9me2, H3K4me3);
  - H3K9me next to H3K9me2 (a mark must not take a longer mark's columns);
  - a stranded track whose plus/minus columns interleave by sample
    (WT__RNA_plus, WT__RNA_minus, ddm1__RNA_plus, ddm1__RNA_minus);
  - mC columns with NaNs (no range -> the heat_m* fallback), an all-zero mC
    context and an all-zero non-mC mark;
  - an all-NaN column (no profile -> 0..0.01);
  - a constant count of 1e6.
"""

import math
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from .test_matrix_io import needs_r, write_matrix

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"

NAN = float("nan")
NBINS = 5
MC = (100, 50, 20)
KEYS = [
    "WT__H3K9me2", "ddm1__H3K9me2",
    "WT__H3K9me",
    "WT__H3K4me3",
    "WT__RNA_plus", "WT__RNA_minus", "ddm1__RNA_plus", "ddm1__RNA_minus",
    "WT__mCG", "WT__mCHH",
    "WT__H3K27me3",
    "WT__empty",
    "WT__counts",
]
GROUPS = [("genes", 6), ("genes_nostrand", 3)]


def column_values(key, row):
    """NBINS values of one column for region `row`."""
    k = [((row * 7 + b * 3 + len(key)) % 10) / 10 for b in range(NBINS)]
    mark = key.split("__")[-1]
    if mark == "H3K9me2":
        base = 40 if key.startswith("WT") else 20
        return [base + 10 * x for x in k]
    if mark == "H3K9me":
        return [5 + x for x in k]
    if mark == "H3K4me3":
        return [0.02 * x for x in k]
    if mark.startswith("RNA"):
        scale = 8 if mark.endswith("plus") else 2
        return [scale * x * (2 if key.startswith("ddm1") else 1) for x in k]
    if mark == "mCG":
        v = [60 + 20 * x for x in k]
        if row % 3 == 0:
            v[1] = NAN
        return v
    if mark in ("mCHH", "H3K27me3"):
        return [0.0] * NBINS
    if mark == "empty":
        return [NAN] * NBINS
    if mark == "counts":
        return [1000000.0] * NBINS
    raise AssertionError(key)


def build(path):
    nrows = sum(n for _, n in GROUPS)
    rows = []
    for r in range(nrows):
        vals = [v for key in KEYS for v in column_values(key, r)]
        rows.append((("chr1", r * 100, r * 100 + 50, f"g{r}", 0, "+-."[r % 3]), vals))
    write_matrix(path, GROUPS, KEYS, rows, body=1000, bin_size=200,
                 upstream=0, downstream=0)
    return rows


def percentile(v, q):
    v = sorted(v)
    h = (len(v) - 1) * q
    lo = math.floor(h)
    return v[lo] + (h - lo) * (v[min(lo + 1, len(v) - 1)] - v[lo])


def nan_mean(v):
    v = [x for x in v if not math.isnan(x)]
    return sum(v) / len(v) if v else NAN


def pad(vals):
    v = [x for x in vals if not math.isnan(x)]
    if not v:
        return (0.0, 0.01)
    lo, hi = min(v), max(v)
    p = (hi - lo) * 0.1
    if p <= 0:
        p = abs(hi) * 0.1
    if p <= 0:
        p = 0.01
    return (lo - p, hi + p)


def expected(rows, mode):
    """(zmin, zmax, ymin, ymax) of each column."""
    cols = {}
    for i, key in enumerate(KEYS):
        values = [v for _, vals in rows for v in vals[i * NBINS:(i + 1) * NBINS]]
        rng = (NAN, NAN) if any(math.isnan(v) for v in values) else \
            (percentile(values, 0.1), percentile(values, 0.9))
        prof, start = [], 0
        for _, n in GROUPS:
            for b in range(NBINS):
                prof.append(nan_mean([rows[r][1][i * NBINS + b] for r in range(start, start + n)]))
            start += n
        cols[key] = (rng, prof)
    fallback = {"mCG": MC[0], "mCHG": MC[1], "mCHH": MC[2]}
    units = {}
    for key in KEYS:
        units.setdefault(key.split("__")[-1] if mode == "type" else key, []).append(key)
    out = {}
    for unit, keys in units.items():
        lo = [cols[k][0][0] for k in keys if not math.isnan(cols[k][0][0])]
        hi = [cols[k][0][1] for k in keys if not math.isnan(cols[k][0][1])]
        z = (min(lo) if lo else 0.0, max(hi) if hi else 0.0)
        if z == (0.0, 0.0):
            z = (0.0, float(fallback.get(keys[0].split("__")[-1], 0.005)))
        y = pad([v for k in keys for v in cols[k][1]])
        for k in keys:
            out[k] = z + y
    return [out[k] for k in KEYS]


def r_scales(matrix, mode):
    prog = f'''
        source("{SCRIPTS / "matrix_io.R"}"); source("{SCRIPTS / "plot_scales.R"}")
        m <- read_matrix("{matrix}")
        s <- matrix_scales(m, "{mode}", mc_zmax = c(mCG = {MC[0]}, mCHG = {MC[1]}, mCHH = {MC[2]}))
        y <- profile_ylims(s$key, group_means(m, "mean"), "{mode}")
        write.table(cbind(s, y[, c("ymin", "ymax")]), sep = "\\t", quote = FALSE,
                    row.names = FALSE, col.names = FALSE)
    '''
    proc = subprocess.run(["Rscript", "-e", prog], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return [line.split("\t") for line in proc.stdout.splitlines()]


def parse_flags(text):
    """'--zMin 1 2 --zMax 3 4' -> {'--zMin': [1.0, 2.0], '--zMax': [3.0, 4.0]}."""
    flags = {}
    for w in text.split():
        if w.startswith("--"):
            cur = flags.setdefault(w, [])
        else:
            cur.append(float(w))
    return flags


def run_scales_rule(matrix, workdir, mode):
    """The file computing_matrix_scales' shell writes."""
    smk = (REPO / "workflow" / "rules" / "combined_analysis.smk").read_text()
    smk = smk[smk.index("rule computing_matrix_scales:"):]
    shell = re.search(r'shell:\s*"""(.*?)"""', smk, re.S).group(1)
    out = workdir / "params_heatmap.txt"
    script = shell.format(
        params=SimpleNamespace(ref_genome="G", env="most", target_name="T", matrix="regions",
                               scales=mode, scales_script=SCRIPTS / "R_matrix_scales.R",
                               cg_scale=MC[0], chg_scale=MC[1], chh_scale=MC[2]),
        input=SimpleNamespace(matrix=matrix), output=SimpleNamespace(params_heatmap=out),
        log=workdir / "rule.log")
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + script],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    return out.read_text()


@pytest.fixture
def matrix(tmp_path):
    path = tmp_path / "most.gz"
    return path, build(path)


@needs_r
class TestModes:
    @pytest.mark.parametrize("mode", ["type", "sample"])
    def test_matches_the_expected_limits(self, matrix, mode):
        path, rows = matrix
        got = r_scales(path, mode)
        assert [r[0] for r in got] == KEYS                    # column order, one row each
        want = expected(rows, mode)
        for key, r, w in zip(KEYS, got, want):
            assert [float(x) for x in r[2:6]] == pytest.approx(w, rel=1e-9, abs=1e-12), key

    def test_type_mode_one_range_per_mark(self, matrix):
        path, _ = matrix
        got = {r[0]: [float(x) for x in r[2:6]] for r in r_scales(path, "type")}
        assert got["WT__H3K9me2"] == got["ddm1__H3K9me2"]
        # H3K9me is its own mark, not part of H3K9me2
        assert got["WT__H3K9me"] != got["WT__H3K9me2"]
        assert got["WT__H3K9me"][1] < 7 < got["WT__H3K9me2"][1]
        # marks two orders of magnitude apart keep their own ranges
        assert got["WT__H3K4me3"][1] < 0.05 and got["WT__H3K9me2"][1] > 40

    def test_interleaved_stranded_columns(self, matrix):
        path, _ = matrix
        got = r_scales(path, "type")
        by_key = {r[0]: [float(x) for x in r[2:6]] for r in got}
        # plus and minus are distinct marks; each column carries its own
        assert by_key["WT__RNA_plus"] == by_key["ddm1__RNA_plus"]
        assert by_key["WT__RNA_minus"] == by_key["ddm1__RNA_minus"]
        assert by_key["WT__RNA_plus"] != by_key["WT__RNA_minus"]
        marks = [r[1] for r in got]
        assert marks[4:8] == ["RNA_plus", "RNA_minus", "RNA_plus", "RNA_minus"]

    @pytest.mark.parametrize("mode", ["type", "sample"])
    def test_fallbacks(self, matrix, mode):
        path, _ = matrix
        got = {r[0]: [float(x) for x in r[2:6]] for r in r_scales(path, mode)}
        assert got["WT__mCG"][:2] == [0, MC[0]]      # NaN percentiles -> heat_mcg
        assert got["WT__mCHH"][:2] == [0, MC[2]]     # all-zero context -> heat_mchh
        assert got["WT__H3K27me3"][:2] == [0, 0.005]  # all-zero other mark
        assert got["WT__H3K27me3"][2:] == pytest.approx([-0.01, 0.01])  # flat zero profile
        assert got["WT__empty"][2:] == [0, 0.01]     # no profile at all

    def test_default_has_no_per_column_limits(self, matrix):
        path, _ = matrix
        got = r_scales(path, "default")
        assert len(got) == len(KEYS)
        assert all(r[2:6] == ["NA"] * 4 for r in got)


@needs_r
class TestLookups:
    def _run(self, matrix, code):
        prog = f'''
            source("{SCRIPTS / "matrix_io.R"}"); source("{SCRIPTS / "plot_scales.R"}")
            m <- read_matrix("{matrix}"); s <- matrix_scales(m, "type")
            {code}
        '''
        proc = subprocess.run(["Rscript", "-e", prog], capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        return proc.stdout

    def test_scale_for_column_by_key_and_index(self, matrix):
        path, _ = matrix
        out = self._run(path, '''
            a <- scale_for_column(s, "ddm1__RNA_minus"); b <- scale_for_column(s, 8)
            c <- scale_for_column(s, "WT__RNA_plus")
            cat(identical(a, b), a$zmax == s$zmax[6], c$zmax == s$zmax[7], a$zmax != c$zmax, "\\n")
        ''')
        assert out.split() == ["TRUE", "TRUE", "TRUE", "TRUE"]

    def test_unknown_column_is_an_error(self, matrix):
        path, _ = matrix
        prog = f'''
            source("{SCRIPTS / "matrix_io.R"}"); source("{SCRIPTS / "plot_scales.R"}")
            s <- matrix_scales(read_matrix("{path}"), "type"); scale_for_column(s, "nope")
        '''
        proc = subprocess.run(["Rscript", "-e", prog], capture_output=True, text=True)
        assert proc.returncode != 0 and "No scale for column nope" in proc.stderr

    def test_shared_ylim_collapses_min_and_max(self, matrix):
        path, _ = matrix
        out = self._run(path, '''
            l <- profile_ylims(s$key, group_means(m, "mean"), "type")
            y <- shared_ylim(l); cat(y[1] == min(l$ymin), y[2] == max(l$ymax))''')
        assert out.split() == ["TRUE", "TRUE"]

    def test_flags_in_column_order(self, matrix):
        path, _ = matrix
        out = self._run(path, 'cat(scale_flags(s))')
        heat = parse_flags(out)
        assert len(heat["--zMin"]) == len(heat["--zMax"]) == len(KEYS)
        assert heat["--zMax"][8:10] == [MC[0], MC[2]]


@needs_r
def test_type_mode_refuses_keys_without_a_mark(tmp_path):
    rows = [(("chr1", 0, 10, "r0", 0, "+"), [1.0, 2.0])]
    path = tmp_path / "bare.gz"
    write_matrix(path, [("genes", 1)], ["A", "B__X"], rows, body=100, bin_size=100,
                 upstream=0, downstream=0)
    proc = subprocess.run(["Rscript", "-e", f'''
        source("{SCRIPTS / "matrix_io.R"}"); source("{SCRIPTS / "plot_scales.R"}")
        m <- read_matrix("{path}"); invisible(matrix_scales(m, "sample"))
        matrix_scales(m, "type")'''], capture_output=True, text=True)
    assert proc.returncode != 0
    assert "<sample>__<mark>; got A" in proc.stderr


@needs_r
@pytest.mark.parametrize("mode", ["type", "sample", "default", "shared"])
def test_rule_writes_the_flags_in_column_order(matrix, tmp_path, mode):
    path, rows = matrix
    text = run_scales_rule(path, tmp_path, mode)
    if mode in ("default", "shared"):
        assert text == ""
        return
    want = expected(rows, mode)
    got = parse_flags(text)
    assert got["--zMin"] == pytest.approx([w[0] for w in want], rel=1e-12)
    assert got["--zMax"] == pytest.approx([w[1] for w in want], rel=1e-12)
