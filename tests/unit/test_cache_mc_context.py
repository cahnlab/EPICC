"""R_cache_mc_replicate_for_context.R gives readBismark's object, byte for byte.

The script keeps a context's rows with awk before R parses them, instead of
DMRcaller::readBismark on the whole report and a subset. The RDS it writes
must be the very bytes of ``saveRDS(readBismark(cx)[context == ctx])``,
which is what the DMR rules read, so the reference here is computed that
way, by DMRcaller itself, from the rule's conda env.
"""
import gzip
import os
import random
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "scripts" / "R_cache_mc_replicate_for_context.R"
CONTEXTS = ("CG", "CHG", "CHH")


def _conda_dirs():
    """.snakemake/conda of this checkout, then of the main one.

    A git worktree has no rule envs of its own; the main checkout, the
    parent of ``git rev-parse --git-common-dir``, is where they are built.
    """
    dirs = [REPO / ".snakemake" / "conda"]
    try:
        common = subprocess.run(
            ["git", "rev-parse", "--path-format=absolute", "--git-common-dir"],
            cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return dirs
    main = Path(common).parent / ".snakemake" / "conda"
    if main.resolve() != dirs[0].resolve():
        dirs.append(main)
    return dirs


def _mc_env():
    """A rule env (epibutton_mc.yaml) under .snakemake/conda with DMRcaller."""
    for conda in _conda_dirs():
        if not conda.is_dir():
            continue
        for p in sorted(conda.iterdir()):
            if ((p / "lib" / "R" / "library" / "DMRcaller").is_dir()
                    and (p / "bin" / "Rscript").exists()
                    and (p / "bin" / "pigz").exists()):
                return p
    return None


ENV = _mc_env()
pytestmark = pytest.mark.skipif(
    ENV is None,
    reason="no conda env with DMRcaller and pigz under .snakemake/conda, "
           "here or in the main checkout "
           "(build one with: conda env create -p .snakemake/conda/mc-unit-test "
           "-f workflow/envs/epibutton_mc.yaml)")


def _env():
    env = dict(os.environ)
    env["PATH"] = f"{ENV / 'bin'}:{env['PATH']}"
    return env


def _rows(seed=7):
    """CX rows over chromosomes in an unsorted order. chr10 holds only CHH
    (its level must still be in a CG or CHG subset), and no row is CHG on
    chrM. Some positions are uncovered (0, 0), as in Bismark's genome-wide
    report."""
    rnd = random.Random(seed)
    rows = []
    for chrom, contexts in (("chr2", CONTEXTS), ("chr10", ("CHH",)),
                            ("chr1", CONTEXTS), ("chrM", ("CG", "CHH"))):
        for pos in range(1, 400, 3):
            ctx = rnd.choice(contexts)
            tri = {"CG": "CGA", "CHG": "CAG", "CHH": "CTT"}[ctx]
            m = rnd.randint(0, 12)
            u = 0 if m == 0 and rnd.random() < 0.5 else rnd.randint(0, 12)
            rows.append(f"{chrom}\t{pos}\t{rnd.choice('+-')}\t{m}\t{u}\t{ctx}\t{tri}\n")
    return rows


def _write(path, rows, compress=True):
    opener = gzip.open if compress else open
    with opener(path, "wt") as fh:
        fh.writelines(rows)


def _reference(cx, ctx, out):
    code = (
        "suppressPackageStartupMessages(library(DMRcaller));"
        "a <- commandArgs(TRUE);"
        "m <- readBismark(a[1]);"
        "saveRDS(m[m$context == a[2]], a[3])"
    )
    subprocess.run([str(ENV / "bin" / "Rscript"), "-e", code, str(cx), ctx, str(out)],
                   check=True, capture_output=True, env=_env())


def _cache(cx, ctx, out, tmpdir=None):
    env = _env()
    if tmpdir is not None:
        env["TMPDIR"] = str(tmpdir)
    return subprocess.run([str(ENV / "bin" / "Rscript"), str(SCRIPT), ctx, str(out), str(cx)],
                          capture_output=True, text=True, env=env)


@pytest.mark.parametrize("compress", [True, False], ids=["gz", "plain"])
def test_same_bytes_as_readbismark(tmp_path, compress):
    cx = tmp_path / ("rep.CX_report.txt.gz" if compress else "rep.CX_report.txt")
    _write(cx, _rows(), compress)
    for ctx in CONTEXTS:
        ref, new = tmp_path / f"ref_{ctx}.rds", tmp_path / f"new_{ctx}.rds"
        _reference(cx, ctx, ref)
        res = _cache(cx, ctx, new)
        assert res.returncode == 0, res.stderr
        assert new.read_bytes() == ref.read_bytes(), ctx


def test_context_without_rows(tmp_path):
    """A report with no CHG row at all (a dmC sample called CpG only) gives
    the same empty GRanges, all chromosome levels kept."""
    cx = tmp_path / "cg_only.CX_report.txt.gz"
    _write(cx, [r for r in _rows() if "\tCHG\t" not in r])
    ref, new = tmp_path / "ref.rds", tmp_path / "new.rds"
    _reference(cx, "CHG", ref)
    res = _cache(cx, "CHG", new)
    assert res.returncode == 0, res.stderr
    assert "Cached 0 positions" in res.stdout
    assert new.read_bytes() == ref.read_bytes()


def test_empty_report(tmp_path):
    """No row at all: an empty GRanges, as readBismark gave, not a failure on
    the chromosome list awk never wrote."""
    cx = tmp_path / "empty.CX_report.txt.gz"
    _write(cx, [])
    ref, new = tmp_path / "ref.rds", tmp_path / "new.rds"
    _reference(cx, "CG", ref)
    res = _cache(cx, "CG", new)
    assert res.returncode == 0, res.stderr
    assert "Cached 0 positions" in res.stdout
    assert new.read_bytes() == ref.read_bytes()


def test_malformed_row_in_another_context_fails(tmp_path):
    """readBismark parsed every row, so a cut row failed every context's job;
    the awk filter must not let it through for the contexts it doesn't match."""
    rows = _rows()
    rows[5] = "\t".join(rows[5].split("\t")[:4]) + "\n"
    cx = tmp_path / "cut_row.CX_report.txt.gz"
    _write(cx, rows)
    out = tmp_path / "out.rds"
    res = _cache(cx, "CHG", out)
    assert res.returncode != 0
    assert "line 6 has 4 fields, not 7" in res.stderr
    assert "exit status 3" in res.stderr
    assert not out.exists()


def test_path_with_spaces_and_quote(tmp_path):
    d = tmp_path / "it's a dir"
    d.mkdir()
    cx = d / "rep.CX_report.txt.gz"
    _write(cx, _rows())
    ref, new = tmp_path / "ref.rds", d / "new CG.rds"
    _reference(cx, "CG", ref)
    res = _cache(cx, "CG", new)
    assert res.returncode == 0, res.stderr
    assert new.read_bytes() == ref.read_bytes()


def test_backslash_in_temp_dir(tmp_path):
    """TMPDIR is routed under output_dir, so R's temp dir can hold a
    backslash; the chromosome list must still be read back (awk -v would
    have turned "\\t" in the path into a tab)."""
    tmpdir = tmp_path / "run\\tmp"
    tmpdir.mkdir()
    cx = tmp_path / "rep.CX_report.txt.gz"
    _write(cx, _rows())
    ref, new = tmp_path / "ref.rds", tmp_path / "new.rds"
    _reference(cx, "CHG", ref)
    res = _cache(cx, "CHG", new, tmpdir=tmpdir)
    assert res.returncode == 0, res.stderr
    assert new.read_bytes() == ref.read_bytes()


def test_truncated_report_fails(tmp_path):
    """A cut gz must fail the job, not cache the rows before the cut."""
    whole = tmp_path / "whole.gz"
    _write(whole, _rows() * 50)
    data = whole.read_bytes()
    cx = tmp_path / "cut.CX_report.txt.gz"
    cx.write_bytes(data[: len(data) // 2])
    out = tmp_path / "out.rds"
    res = _cache(cx, "CG", out)
    assert res.returncode != 0
    assert "failed" in res.stderr
    assert not out.exists()


def test_unknown_context_fails(tmp_path):
    cx = tmp_path / "rep.CX_report.txt.gz"
    _write(cx, _rows())
    res = _cache(cx, "CAG", tmp_path / "out.rds")
    assert res.returncode != 0
    assert "unknown methylation context" in res.stderr
