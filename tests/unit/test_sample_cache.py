"""The UID tree's digests and report (workflow/scripts/sample_cache.py)."""

import json
import re
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import sample_cache as cache  # noqa: E402

TRIM = {"step": "trim", "layout": "PE", "adapter1": "auto", "quality_threshold": 20}


def manifest(out):
    return json.loads((Path(out) / ".epicc" / "manifest.json").read_text())


def registered(out, *uids):
    """A manifest holding samples with these UIDs (record_digests records
    users only of UIDs the manifest holds)."""
    path = Path(out) / ".epicc" / "manifest.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"schema": 1, "samples": {f"x{i}": {"uid": u}
                                            for i, u in enumerate(uids)}}))


class TestDigest:
    def test_form(self):
        d = cache.settings_digest("t", TRIM)
        assert re.fullmatch(r"t[0-9a-hjkmnp-tv-z]{8}", d)

    def test_key_order_does_not_matter(self):
        assert cache.settings_digest("t", TRIM) == \
            cache.settings_digest("t", dict(reversed(list(TRIM.items()))))

    def test_any_value_changes_it(self):
        assert cache.settings_digest("t", TRIM) != \
            cache.settings_digest("t", {**TRIM, "quality_threshold": 25})
        assert cache.settings_digest("t", TRIM)[1:] == cache.settings_digest("a", TRIM)[1:]


class TestRecord:
    def test_records_settings_and_users(self, tmp_path):
        registered(tmp_path, "s1")
        d = cache.settings_digest("t", TRIM)
        cache.record_digests(tmp_path, {d: TRIM}, {"s1": {"WT_rep1"}})
        cache.record_digests(tmp_path, {}, {"s1": {"mut_rep1"}})
        m = manifest(tmp_path)
        assert m["digests"] == {d: TRIM}
        assert m["uid_samples"] == {"s1": ["WT_rep1", "mut_rep1"]}

    def test_unchanged_does_not_write(self, tmp_path):
        registered(tmp_path, "s1")
        d = cache.settings_digest("t", TRIM)
        cache.record_digests(tmp_path, {d: TRIM}, {"s1": {"a"}})
        path = tmp_path / ".epicc" / "manifest.json"
        before = path.stat().st_mtime_ns
        cache.record_digests(tmp_path, {d: TRIM}, {"s1": {"a"}})
        assert path.stat().st_mtime_ns == before

    def test_users_only_of_registered_uids(self, tmp_path):
        """A dry-run planning with UIDs of a length not written yet (its
        current ones collide) records no users under them."""
        registered(tmp_path, "s1")
        cache.record_digests(tmp_path, {}, {"s1": {"a"}, "s1x": {"a"}})
        assert manifest(tmp_path)["uid_samples"] == {"s1": ["a"]}

    def test_two_settings_under_one_digest(self, tmp_path):
        cache.record_digests(tmp_path, {"tdup": TRIM})
        with pytest.raises(ValueError, match="names two settings"):
            cache.record_digests(tmp_path, {"tdup": {**TRIM, "layout": "SE"}})


class TestStatus:
    def test_no_tree(self, tmp_path):
        assert "does not exist" in cache.status(tmp_path)[0]

    def test_report(self, tmp_path):
        registered(tmp_path, "sabc")
        d = cache.settings_digest("t", TRIM)
        cache.record_digests(tmp_path, {d: TRIM}, {"sabc": {"WT_rep1"}})
        tdir = tmp_path / "sample_cache" / "sabc" / d
        tdir.mkdir(parents=True)
        (tdir / "trim__R1.fastq.gz").write_bytes(b"x" * 2048)
        lines = cache.status(tmp_path)
        assert lines[0].endswith("2.0 KB in 1 UID(s)")
        assert any(l.startswith("sabc") and "WT_rep1" in l for l in lines)
        assert any(l.strip().startswith(d) and '"quality_threshold": 20' in l for l in lines)


class TestRelease:
    """keep_final_bams: false — the tree BAM goes once every link to it has."""

    def tree(self, tmp_path, names, linked=True):
        adir = tmp_path / "sample_cache" / "sabc" / "t1" / "G" / "a1"
        adir.mkdir(parents=True)
        for f in ("final.bam", "final.bam.bai", "align.txt"):
            (adir / f).write_text("x")
        if linked:
            (adir / cache.LINKED).write_text("")
        links = []
        for n in names:
            link = tmp_path / "ChIP" / "mapped" / f"final__{n}.bam"
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(adir / "final.bam")
            links.append(link)
        return adir, links

    def release(self, tmp_path, adir, links):
        return cache.release_cached({str(adir / "final.bam"): [str(p) for p in links]}, str(tmp_path))

    def test_removes_bam_once_links_are_gone(self, tmp_path):
        adir, links = self.tree(tmp_path, ["a__G"])
        links[0].unlink()
        removed = self.release(tmp_path, adir, links)
        assert sorted(Path(f).name for f in removed) == ["final.bam", "final.bam.bai"]
        assert sorted(p.name for p in adir.iterdir()) == ["align.txt"]

    def test_keeps_bam_while_a_link_exists(self, tmp_path):
        adir, links = self.tree(tmp_path, ["a__G", "b__G"])
        links[0].unlink()
        assert self.release(tmp_path, adir, links) == []
        assert (adir / "final.bam").exists()

    def test_dangling_link_still_counts(self, tmp_path):
        # a link whose target is gone is still a link someone may rerun into
        adir, links = self.tree(tmp_path, ["a__G"])
        (adir / "final.bam").unlink()
        assert self.release(tmp_path, adir, links) == []

    def test_keeps_bam_never_linked(self, tmp_path):
        # aligned by a run that failed before its link job: the next run reuses it
        adir, links = self.tree(tmp_path, ["a__G"], linked=False)
        links[0].unlink()
        assert self.release(tmp_path, adir, links) == []
        assert (adir / "final.bam").exists()

    def test_keeps_bam_another_analysis_links(self, tmp_path):
        # this run's link is gone, but another sheet's (or an old name's) is not
        adir, links = self.tree(tmp_path, ["a__G", "other__G"])
        links[0].unlink()
        assert self.release(tmp_path, adir, links[:1]) == []
        assert (adir / "final.bam").exists()

    def test_already_released(self, tmp_path):
        adir, links = self.tree(tmp_path, ["a__G"])
        links[0].unlink()
        self.release(tmp_path, adir, links)
        assert self.release(tmp_path, adir, links) == []


class TestReleaseCxReport:
    """keep_cx_reports: false — a cached CX report goes once its links have,
    unless another analysis's methylcall link still points at it."""

    def tree(self, tmp_path, names):
        xdir = tmp_path / "sample_cache" / "sabc" / "t1" / "G" / "b1" / "x1"
        xdir.mkdir(parents=True)
        for f in ("CX_report.txt.gz", "splitting.txt", "mbias.txt"):
            (xdir / f).write_text("x")
        (xdir / cache.LINKED).write_text("")
        links = []
        for n in names:
            link = tmp_path / "mC" / "methylcall" / f"{n}.deduplicated.CX_report.txt.gz"
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(xdir / "CX_report.txt.gz")
            links.append(link)
        return xdir / "CX_report.txt.gz", links

    def test_removes_cx_once_links_are_gone(self, tmp_path):
        cx, links = self.tree(tmp_path, ["a__G"])
        links[0].unlink()
        removed = cache.release_cached({str(cx): [str(links[0])]}, str(tmp_path))
        assert [Path(f).name for f in removed] == ["CX_report.txt.gz"]
        assert sorted(p.name for p in cx.parent.iterdir()) == ["mbias.txt", "splitting.txt"]

    def test_keeps_cx_another_link_points_at(self, tmp_path):
        cx, links = self.tree(tmp_path, ["a__G", "renamed__G"])
        links[0].unlink()
        assert cache.release_cached({str(cx): [str(links[0])]}, str(tmp_path)) == []
        assert cx.exists()
