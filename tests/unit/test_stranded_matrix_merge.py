"""The matrix rules must produce exactly the region groups the plots expect.

`making_stranded_matrix_on_targetfile` runs computeMatrix once per strand pass
of a target (target_regions.passes): `unstranded`, or `plus` / `minus` and a
`nostrand` pass for regions with no sense strand ('.', '?', no strand column).
Within a pass each target file is one -R of computeMatrix, so one region group,
named g1, g2, ... (`gN_nostrand` in the nostrand pass). `merging_matrix` rbinds
the passes: plus and minus share a group's name and fold into one group,
nostrand groups stay apart, the groups come back in target-file order, and
each takes its region label (the target's name for a single file, each file's
name for several, or the labels given).

deeptools 3 read a `#` line of a BED as the end of a region group; deeptools 4
panics on it ("BED file doesn't have 3, 6 or 12 fields"), and on UCSC `track`
and `browser` lines. EPICC drops them all (target_regions.py) and makes groups
from separate files instead (`epicc output --input-file a.bed,b.bed`).

These tests run the real shell bodies out of combined_analysis.smk, rather than
a copy, on computeMatrix and a small bigwig; they need deeptools and
bedGraphToBigWig on PATH.
"""

import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflow" / "rules" / "combined_analysis.smk"
SCRIPTS = REPO / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

import target_regions  # noqa: E402

pytestmark = pytest.mark.requires_deeptools

if shutil.which("computeMatrix") is None or shutil.which("bedGraphToBigWig") is None:
    pytest.skip("deeptools or bedGraphToBigWig not found", allow_module_level=True)


def _read_header(path):
    with gzip.open(path, "rt") as fh:
        return json.loads(fh.readline().lstrip("@"))


def _region_names(path):
    with gzip.open(path, "rt") as fh:
        fh.readline()
        return [line.split("\t")[3] for line in fh]


def _shell(rule, next_rule):
    text = SMK.read_text()
    start = text.index(f"rule {rule}:")
    block = text[start:text.index(next_rule, start)]
    return re.search(r'shell:\s*"""(.*?)"""', block, re.DOTALL).group(1)


def _render(body, values):
    # Snakemake substitutes {...} and then collapses the doubled braces that
    # protect literal bash expansions: do it in that order.
    for placeholder, value in values.items():
        body = body.replace("{" + placeholder + "}", value)
    return body.replace("{{", "{").replace("}}", "}")


def _bash(script, tmp_path):
    workdir = tmp_path / f"tmp{len(list(tmp_path.glob('tmp*')))}"
    workdir.mkdir()
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + script],
                          capture_output=True, text=True,
                          env={"PATH": os.environ["PATH"], "TMPDIR": str(workdir)})
    assert proc.returncode == 0, f"{proc.stdout}\n{proc.stderr}"
    return proc


@pytest.fixture
def bigwig(tmp_path):
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("chr1\t100000\n")
    bg = tmp_path / "s.bg"
    bg.write_text("chr1\t0\t50000\t1\nchr1\t50000\t100000\t3\n")
    bw = tmp_path / "s.bw"
    subprocess.run(["bedGraphToBigWig", str(bg), str(sizes), str(bw)], check=True)
    return bw


def _matrices(tmp_path, bigwig, files, target_name="target", region_labels=None,
              base="scale-regions -m 500"):
    """Run the matrix rule for every pass of `files` (paths), then merging_matrix,
    as Snakemake would. Returns the final matrix."""
    headers = []
    for f in files:
        h = Path(f"{f}.header")
        h.write_text(target_regions.header_flag(f) + "\n")
        headers.append(h)
    labels = target_regions.group_labels(files, target_name, region_labels)
    classes = [target_regions.strand_classes(f, h.read_text().strip())
               for f, h in zip(files, headers)]
    passes = target_regions.passes(classes)
    groups = " ".join(shlex.quote(str(x)) for f, h, name in zip(
        files, headers, target_regions.internal_labels(len(files))) for x in (f, h, name))
    body = _shell("making_stranded_matrix_on_targetfile", "rule merging_matrix:")
    outs = []
    for p in passes:
        out = tmp_path / f"matrix__{p}.gz"
        _bash(_render(body, {
            "TARGET_REGIONS_SCRIPT": str(SCRIPTS / "target_regions.py"),
            "MATRIX_GROUP_ORDER_SCRIPT": str(SCRIPTS / "matrix_group_order.py"),
            "params.strand": p, "params.groups": groups, "params.matrix": "regions",
            "params.env": "ChIP", "params.target_name": target_name,
            "params.ref_genome": "G", "params.base": base,
            "params.bs": "100", "params.before": "100", "params.after": "100",
            "params.middle": "", "input.bigwigs": str(bigwig), "params.sample_keys": "s__X",
            "threads": "1", "output.matrix": str(out), "log": str(tmp_path / "m.log"),
        }), tmp_path)
        outs.append(out)
    final = tmp_path / "final.gz"
    renames = target_regions.group_renames(labels, passes, classes)
    merge = _shell("merging_matrix", "def get_all_matrix_inputs")
    _bash(_render(merge, {
        "input": " ".join(map(str, outs)), "output": str(final), "log": str(tmp_path / "x.log"),
        "params.matrix": "regions", "params.env": "ChIP", "params.target_name": target_name,
        "params.ref_genome": "G", "MATRIX_GROUP_ORDER_SCRIPT": str(SCRIPTS / "matrix_group_order.py"),
        "params.renames": " ".join(shlex.quote(f"{n}={lab}") for n, lab in renames),
    }), tmp_path)
    return final, passes


@pytest.fixture
def left_half(tmp_path):
    """Signal on the first half of the chromosome only."""
    (tmp_path / "chrom.sizes").write_text("chr1\t100000\n")
    (tmp_path / "l.bg").write_text("chr1\t0\t50000\t1\n")
    subprocess.run(["bedGraphToBigWig", "l.bg", "chrom.sizes", "l.bw"], cwd=tmp_path, check=True)
    return tmp_path / "l.bw"


SKIP = "scale-regions -m 500 --missingDataAsZero --skipZeros"


@pytest.mark.parametrize("silent", ["+", "-", "."])
def test_a_strand_without_signal(tmp_path, left_half, silent):
    """--skipZeros drops every region of one pass: the others are plotted."""
    strands = ["+", "-", "."]
    bed = _bed(tmp_path / "a.bed", [f"chr1\t{70000 if s == silent else 1000 * (i + 1)}\t"
                                    f"{71000 if s == silent else 1000 * (i + 1) + 500}\tr{i}\t0\t{s}"
                                    for i, s in enumerate(strands)])
    final, passes = _matrices(tmp_path, left_half, [bed], base=SKIP)
    assert len(passes) == 3
    assert sorted(_region_names(final)) == [f"r{i}" for i, s in enumerate(strands) if s != silent]
    header = _read_header(final)
    assert header["group_boundaries"][-1] == 2 and "g1" not in header["group_labels"]


def test_no_region_with_signal_says_so(tmp_path, left_half):
    bed = _bed(tmp_path / "a.bed", ["chr1\t70000\t71000\tr\t0\t+", "chr1\t80000\t81000\ts\t0\t-"])
    with pytest.raises(AssertionError, match="No region has any signal in these samples"):
        _matrices(tmp_path, left_half, [bed], base=SKIP)


def _bed(path, lines):
    path.write_text("".join(line + "\n" for line in lines))
    return path


class TestOneFile:
    def test_stranded_halves_fold_into_one_group(self, tmp_path, bigwig):
        f = _bed(tmp_path / "genes.bed", [
            "chr1\t1000\t2000\tg1\t0\t+", "chr1\t3000\t4000\tg2\t0\t-",
            "chr1\t5000\t6000\tg3\t0\t+"])
        final, passes = _matrices(tmp_path, bigwig, [f], "all_genes")
        assert passes == ["plus", "minus"]
        h = _read_header(final)
        assert h["group_labels"] == ["all_genes"]
        assert h["group_boundaries"] == [0, 3]

    def test_nostrand_rows_are_a_group_of_their_own(self, tmp_path, bigwig):
        f = _bed(tmp_path / "tes.bed", [
            "chr1\t1000\t2000\tt1\t0\t+", "chr1\t3000\t4000\tt2\t0\t?",
            "chr1\t5000\t6000\tt3\t0\t-", "chr1\t7000\t8000\tt4\t0\t."])
        final, passes = _matrices(tmp_path, bigwig, [f], "all_TEs")
        assert passes == ["plus", "minus", "nostrand"]
        h = _read_header(final)
        assert h["group_labels"] == ["all_TEs", "all_TEs_nostrand"]
        assert h["group_boundaries"] == [0, 2, 4]

    def test_unstranded_file_is_one_group_named_after_the_target(self, tmp_path, bigwig):
        f = _bed(tmp_path / "loci.bed", ["chr1\t1000\t2000", "chr1\t3000\t4000"])
        final, passes = _matrices(tmp_path, bigwig, [f], "loci")
        assert passes == ["unstranded"]
        assert _read_header(final)["group_labels"] == ["loci"]

    def test_only_plus_strand_runs_one_pass(self, tmp_path, bigwig):
        # A pass with no region isn't run: computeMatrix panics on an empty BED.
        f = _bed(tmp_path / "plus.bed", ["chr1\t1000\t2000\tg1\t0\t+"])
        final, passes = _matrices(tmp_path, bigwig, [f])
        assert passes == ["plus"]
        assert _read_header(final)["group_boundaries"] == [0, 1]

    def test_comment_lines_are_dropped_everywhere(self, tmp_path, bigwig):
        f = _bed(tmp_path / "c.bed", [
            "track name=genes", "#chrom\tstart\tend\tname\tscore\tstrand",
            "chr1\t1000\t2000\tg1\t0\t+", "# a comment",
            "browser position chr1:1-100", "chr1\t3000\t4000\tg2\t0\t-", "", "#end"])
        final, _ = _matrices(tmp_path, bigwig, [f])
        assert sorted(_region_names(final)) == ["g1", "g2"]
        assert _read_header(final)["group_labels"] == ["target"]

    def test_header_after_comments(self, tmp_path, bigwig):
        f = _bed(tmp_path / "h.bed", ["# notes", "chrom\tstart\tend",
                                      "chr1\t1000\t2000", "chr1\t3000\t4000"])
        final, _ = _matrices(tmp_path, bigwig, [f])
        assert _read_header(final)["group_boundaries"] == [0, 2]


def _values(path):
    with gzip.open(path, "rt") as fh:
        fh.readline()
        return [line.rstrip("\n").split("\t")[6:] for line in fh]


class TestBed12:
    def test_metagene_reads_the_blocks(self, tmp_path, bigwig):
        """BED12 rows keep their blocks, so --metagene scales over the exons."""
        # one transcript over the 1 -> 3 step of the bigwig at 50,000; its two
        # exons both lie in the 3 part, so the metagene profile is flat at 3
        f = _bed(tmp_path / "tx.bed", [
            "chr1\t40000\t60000\ttx1\t0\t+\t40000\t60000\t0\t2\t1000,1000,\t10000,19000,"])
        (tmp_path / "whole").mkdir()
        (tmp_path / "meta").mkdir()
        whole, _ = _matrices(tmp_path / "whole", bigwig, [f])
        meta, _ = _matrices(tmp_path / "meta", bigwig, [f], base="scale-regions -m 500 --metagene")
        body = lambda path: [float(v) for v in _values(path)[0][1:-1] if v != "nan"]
        assert min(body(meta)) == pytest.approx(3) and max(body(meta)) == pytest.approx(3)
        assert min(body(whole)) == pytest.approx(1)


class TestSeveralFiles:
    def test_each_file_a_group_in_the_given_order(self, tmp_path, bigwig):
        a = _bed(tmp_path / "regions1.bed", ["chr1\t1000\t2000\ta1\t0\t-",
                                             "chr1\t3000\t4000\ta2\t0\t-"])
        b = _bed(tmp_path / "regions2.bed.gz.bed", ["chr1\t5000\t6000\tb1\t0\t+"])
        final, passes = _matrices(tmp_path, bigwig, [a, b])
        # regions1 has no plus-strand region, so rbind would list it second.
        h = _read_header(final)
        assert h["group_labels"] == ["regions1", "regions2"]
        assert h["group_boundaries"] == [0, 2, 3]
        assert _region_names(final)[:2] == ["a1", "a2"]

    def test_nostrand_groups_follow_their_file(self, tmp_path, bigwig):
        a = _bed(tmp_path / "genes.bed", ["chr1\t1000\t2000\tg1\t0\t+",
                                          "chr1\t3000\t4000\tg2\t0\t."])
        b = _bed(tmp_path / "loci.bed", ["chr1\t5000\t6000", "chr1\t7000\t8000\tl2\t0\t-"])
        final, passes = _matrices(tmp_path, bigwig, [a, b])
        assert passes == ["plus", "minus", "nostrand"]
        h = _read_header(final)
        assert h["group_labels"] == ["genes", "genes_nostrand", "loci", "loci_nostrand"]
        assert h["group_boundaries"] == [0, 1, 2, 3, 4]

    def test_a_file_with_no_strand_keeps_its_name(self, tmp_path, bigwig):
        a = _bed(tmp_path / "genes.bed", ["chr1\t1000\t2000\tg1\t0\t+",
                                          "chr1\t3000\t4000\tg2\t0\t-"])
        b = _bed(tmp_path / "TEs.bed", ["chr1\t5000\t6000\tt1\t0\t.", "chr1\t7000\t8000"])
        final, passes = _matrices(tmp_path, bigwig, [a, b])
        h = _read_header(final)
        assert h["group_labels"] == ["genes", "TEs"]
        assert h["group_boundaries"] == [0, 2, 4]

    def test_unstranded_files_stay_unstranded(self, tmp_path, bigwig):
        a = _bed(tmp_path / "a.bed", ["chr1\t1000\t2000"])
        b = _bed(tmp_path / "b.bed", ["chr1\t5000\t6000", "chr1\t7000\t8000"])
        final, passes = _matrices(tmp_path, bigwig, [a, b])
        assert passes == ["unstranded"]
        assert _read_header(final)["group_labels"] == ["a", "b"]

    def test_region_labels_rename_the_groups(self, tmp_path, bigwig):
        a = _bed(tmp_path / "genes.bed", ["chr1\t1000\t2000\tg1\t0\t+",
                                          "chr1\t3000\t4000\tg2\t0\t."])
        b = _bed(tmp_path / "loci.bed", ["chr1\t5000\t6000"])
        final, _ = _matrices(tmp_path, bigwig, [a, b], region_labels=["Genes", "Other loci"])
        assert _read_header(final)["group_labels"] == ["Genes", "Genes_nostrand", "Other loci"]

    def test_a_file_named_like_a_nostrand_group(self, tmp_path, bigwig):
        a = _bed(tmp_path / "genes.bed", ["chr1\t1000\t2000\tg1\t0\t+"])
        b = _bed(tmp_path / "genes_nostrand.bed", ["chr1\t5000\t6000"])
        with pytest.raises(ValueError, match="strandless regions"):
            _matrices(tmp_path, bigwig, [a, b])
        final, _ = _matrices(tmp_path, bigwig, [a, b], region_labels=["genes", "other"])
        assert _read_header(final)["group_labels"] == ["genes", "other"]
