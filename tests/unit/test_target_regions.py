"""target_regions.py: comment lines, headers, strand classes, passes and the
region groups of a heatmap / profile target (no deeptools needed)."""

import gzip
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import matrix_group_order  # noqa: E402
import target_regions as tr  # noqa: E402


def _bed(path, lines):
    path.write_text("".join(line + "\n" for line in lines))
    return path


@pytest.mark.parametrize("line,comment", [
    ("#chrom\tstart", True), ("  # x", True), ("", True), ("\t", True),
    ("track name=x", True), ("browser position chr1:1-2", True),
    ("chr1\t1\t2", False), ("tracking\t1\t2", False), ("chrtrack\t1\t2", False),
])
def test_is_comment(line, comment):
    assert tr.is_comment(line) is comment


class TestHeader:
    def test_bed_first_line(self, tmp_path):
        assert tr.header_flag(_bed(tmp_path / "a.bed", ["chr1\t1\t2"])) == "no"

    def test_column_header(self, tmp_path):
        assert tr.header_flag(_bed(tmp_path / "a.bed", ["chrom\tstart\tend", "chr1\t1\t2"])) == "yes"

    def test_comments_before_the_first_row(self, tmp_path):
        # A '#' first line was taken for the header before, so the real first
        # region was dropped with it.
        f = _bed(tmp_path / "a.bed", ["#chrom\tstart\tend", "track x", "chr1\t1\t2"])
        assert tr.header_flag(f) == "no"

    def test_gzipped(self, tmp_path):
        f = tmp_path / "a.bed.gz"
        with gzip.open(f, "wt") as fh:
            fh.write("# c\nchr1\t1\t2\n")
        assert tr.header_flag(f) == "no"
        assert list(tr.data_rows(f, "no")) == [["chr1", "1", "2"]]


class TestStrandClasses:
    def test_classes(self, tmp_path):
        f = _bed(tmp_path / "a.bed", ["chr1\t1\t2\ta\t0\t+", "chr1\t1\t2\tb\t0\t?",
                                      "#x\t1\t2\tc\t0\t-"])
        assert tr.strand_classes(f, "no") == ["plus", "nostrand"]

    def test_no_strand_column_is_nostrand(self, tmp_path):
        assert tr.strand_classes(_bed(tmp_path / "a.bed", ["chr1\t1\t2"]), "no") == ["nostrand"]

    def test_windows_line_endings(self, tmp_path):
        f = tmp_path / "crlf.bed"
        f.write_bytes(b"chr1\t1\t2\ta\t0\t+\r\nchr1\t3\t4\tb\t0\t-\r\n")
        assert tr.header_flag(f) == "no"
        assert tr.strand_classes(f, "no") == ["plus", "minus"]

    def test_header_skipped(self, tmp_path):
        f = _bed(tmp_path / "a.bed", ["chrom\ts\te\tn\tscore\tstrand", "chr1\t1\t2\ta\t0\t-"])
        assert tr.strand_classes(f, "yes") == ["minus"]


@pytest.mark.parametrize("classes,stranded,want", [
    ([["plus", "minus"]], True, ["plus", "minus"]),
    ([["plus", "minus", "nostrand"]], True, ["plus", "minus", "nostrand"]),
    ([["nostrand"]], True, ["unstranded"]),
    ([["plus", "minus"]], False, ["unstranded"]),
    ([["plus"]], True, ["plus"]),
    ([["minus"], ["nostrand"]], True, ["minus", "nostrand"]),
    ([["nostrand"], ["nostrand"]], True, ["unstranded"]),
    ([], True, ["unstranded"]),
])
def test_passes(classes, stranded, want):
    assert tr.passes(classes, stranded) == want


def test_passes_refuse_unknown_classes():
    with pytest.raises(ValueError, match="unknown strand class.*stranded"):
        tr.passes([["stranded"]])


class TestLabels:
    def test_single_file_takes_the_target_name(self):
        assert tr.group_labels(["/x/regions.bed"], "my_target") == ["my_target"]

    def test_several_files_take_their_names(self):
        assert tr.group_labels(["/x/up.bed.gz", "/y/down.bed"], "t") == ["up", "down"]

    def test_same_name_twice_is_an_error(self):
        with pytest.raises(ValueError, match="share a name.*genes"):
            tr.group_labels(["/a/genes.bed", "/b/genes.bed.gz"], "t")

    def test_only_bed_extensions_are_stripped(self):
        assert tr.group_labels(["/x/rep.1.bed", "/x/rep.2.bed"], "t") == ["rep.1", "rep.2"]

    def test_a_name_clashing_with_a_nostrand_group(self):
        with pytest.raises(ValueError, match="strandless regions.*genes_nostrand"):
            tr.group_labels(["/x/genes.bed", "/x/genes_nostrand.bed"], "t")

    def test_given_labels(self):
        assert tr.group_labels(["/a/genes.bed", "/b/genes.bed"], "t", ["A", "B c"]) == ["A", "B c"]
        assert tr.group_labels(["/a/x.bed"], "t", ["Genes"]) == ["Genes"]
        with pytest.raises(ValueError, match="2 region label.*1 target"):
            tr.group_labels(["/a/x.bed"], "t", ["A", "B"])
        with pytest.raises(ValueError, match="share a name"):
            tr.group_labels(["/a/x.bed", "/a/y.bed"], "t", ["A", "A"])
        with pytest.raises(ValueError, match="one line"):
            tr.group_labels(["/a/x.bed"], "t", ["A\tB"])
        with pytest.raises(ValueError, match="comma"):
            tr.group_labels(["/a/x.bed", "/a/y.bed"], "t", ["Genes, up", "B"])

    def test_renames(self):
        assert tr.group_renames(["genes", "TEs"], ["plus", "minus", "nostrand"],
                                [["plus", "nostrand"], ["nostrand"]]) == [
            ("g1", "genes"), ("g1_nostrand", "genes_nostrand"), ("g2", "TEs")]

    def test_group_order(self):
        assert tr.group_order(["a", "b"], ["plus", "minus"]) == ["a", "b"]
        assert tr.group_order(["a", "b"], ["plus", "minus", "nostrand"]) == [
            "a", "a_nostrand", "b", "b_nostrand"]
        # b has no stranded region: its regions keep its name
        assert tr.group_order(["a", "b"], ["plus", "minus", "nostrand"],
                              [["plus", "nostrand"], ["nostrand"]]) == ["a", "a_nostrand", "b"]
        assert tr.group_order(["a", "b"], ["unstranded"], [["nostrand"], ["nostrand"]]) == ["a", "b"]


class TestSplit:
    def test_writes_six_columns_and_fixes_strand(self, tmp_path, capsys):
        f = _bed(tmp_path / "a.bed", ["chr1\t1\t2", "chr1\t3\t4\tn\t0\t?\textra",
                                      "chr1\t5\t6\t\t0\t+"])
        out = tr.split("unstranded", tmp_path / "o", [(f, "no", "A")], err=sys.stderr)
        assert [lab for _, lab in out] == ["A"]
        rows = Path(out[0][0]).read_text().splitlines()
        assert rows == ["chr1\t1\t2\t.\t0\t.", "chr1\t3\t4\tn\t0\t.", "chr1\t5\t6\t.\t0\t+"]
        assert "1 region(s) had an unaccepted strand" in capsys.readouterr().err

    def test_four_columns_padded_in_place(self, tmp_path, capsys):
        f = _bed(tmp_path / "a.bed", ["chr1\t1\t2\tn", "chr1\t3\t4\tm\t7"])
        out = tr.split("unstranded", tmp_path / "o", [(f, "no", "A")], err=sys.stderr)
        rows = Path(out[0][0]).read_text().splitlines()
        assert rows == ["chr1\t1\t2\tn\t0\t.", "chr1\t3\t4\tm\t7\t."]
        assert "WARNING" not in capsys.readouterr().err

    def test_bed12_keeps_its_blocks(self, tmp_path):
        """A --metagene matrix reads the exon blocks (Evan's review of #167)."""
        row = "chr1\t100\t900\ttx1\t0\t+\t100\t900\t0\t2\t100,200,\t0,600,"
        f = _bed(tmp_path / "tx.bed", [row, row.replace("tx1", "tx2").replace("\t+\t", "\t?\t")])
        out = tr.split("unstranded", tmp_path / "o", [(f, "no", "A")])
        rows = Path(out[0][0]).read_text().splitlines()
        assert [len(r.split("\t")) for r in rows] == [12, 12]
        assert rows[1].split("\t")[5] == "."
        # one row short of 12 columns: the whole file is written as BED6
        g = _bed(tmp_path / "mixed.bed", [row, "chr1\t5\t6\tx\t0\t+"])
        out = tr.split("plus", tmp_path / "p", [(g, "no", "B")])
        assert {len(r.split("\t")) for r in Path(out[0][0]).read_text().splitlines()} == {6}

    def test_skips_groups_empty_in_the_pass(self, tmp_path):
        a = _bed(tmp_path / "a.bed", ["chr1\t1\t2\tx\t0\t-"])
        b = _bed(tmp_path / "b.bed", ["chr1\t1\t2\ty\t0\t+"])
        out = tr.split("plus", tmp_path / "o", [(a, "no", "A"), (b, "no", "B")])
        assert [lab for _, lab in out] == ["B"]

    def test_nostrand_labels(self, tmp_path):
        a = _bed(tmp_path / "a.bed", ["chr1\t1\t2\tx\t0\t.", "chr1\t1\t2", "chr1\t5\t6\ty\t0\t+"])
        b = _bed(tmp_path / "b.bed", ["chr1\t1\t2\tz\t0\t."])
        out = tr.split("nostrand", tmp_path / "o", [(a, "no", "A"), (b, "no", "B")])
        assert [lab for _, lab in out] == ["A_nostrand", "B"]
        assert len(Path(out[0][0]).read_text().splitlines()) == 2

    def test_cli_fails_on_an_empty_pass(self, tmp_path):
        a = _bed(tmp_path / "a.bed", ["chr1\t1\t2\tx\t0\t-"])
        assert tr.main(["split", "plus", str(tmp_path / "o"), str(a), "no", "A"]) == 1


def _matrix(path, labels, bounds, names):
    import json
    header = {"group_labels": labels, "group_boundaries": bounds,
              "sample_labels": ["s"], "sample_boundaries": [0, 1]}
    with gzip.open(path, "wt") as fh:
        fh.write("@" + json.dumps(header) + "\n")
        for n in names:
            fh.write(f"chr1\t0\t1\t{n}\t0\t+\t1\n")


def _read(path):
    import json
    with gzip.open(path, "rt") as fh:
        h = json.loads(fh.readline()[1:])
        return h, [line.split("\t")[3] for line in fh]


def test_matrix_group_order(tmp_path):
    src, dst = tmp_path / "in.gz", tmp_path / "out.gz"
    _matrix(src, ["g2", "g1"], [0, 1, 3], ["b1", "a1", "a2"])
    matrix_group_order.reorder(src, dst, [("g1", "A"), ("g1_nostrand", "A_nostrand"), ("g2", "B")])
    h, names = _read(dst)
    assert h["group_labels"] == ["A", "B"]
    assert h["group_boundaries"] == [0, 2, 3]
    assert names == ["a1", "a2", "b1"]
    with pytest.raises(ValueError, match="not in the target's group order"):
        matrix_group_order.reorder(src, dst, [("g1", "A")])


def test_matrix_group_order_in_order_renames_only(tmp_path):
    src, dst = tmp_path / "in.gz", tmp_path / "out.gz"
    _matrix(src, ["g1", "g2"], [0, 2, 3], ["a1", "a2", "b1"])
    matrix_group_order.reorder(src, dst, [("g1", "A"), ("g2", "B")])
    h, names = _read(dst)
    assert (h["group_labels"], names) == (["A", "B"], ["a1", "a2", "b1"])
    # nothing to change: a byte copy
    matrix_group_order.reorder(src, dst, [("g1", "g1"), ("g2", "g2")])
    assert dst.read_bytes() == src.read_bytes()
