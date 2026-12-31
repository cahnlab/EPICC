"""Renaming the UID tree when uid_prefix_length changes (uid_rename.py): the
plan, whole-word substitution, links and Snakemake's job records."""

import json
import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import uid_rename as ur  # noqa: E402


class TestPlan:
    def test_from_digests(self):
        digests = ["abcdefghjk", "abcdefghjk", "zzzzzzzzzz"]
        assert ur.rename_plan(digests, 6, 8) == {"sabcdef": "sabcdefgh", "szzzzzz": "szzzzzzzz"}
        assert ur.rename_plan(digests, 8, 6) == {"sabcdefgh": "sabcdef", "szzzzzzzz": "szzzzzz"}
        assert ur.rename_plan(digests, 8, 8) == {}

    def test_from_two_lengths(self):
        """A stopped rename leaves folders under two lengths: both go to the
        length asked for, and the one already there is left out."""
        assert ur.rename_plan(["abcdefghjk"], [6, 8], 7) == \
            {"sabcdef": "sabcdefg", "sabcdefgh": "sabcdefg"}
        assert ur.rename_plan(["abcdefghjk"], [6, 8], 6) == {"sabcdefgh": "sabcdef"}

    def test_shared_old_uid(self):
        with pytest.raises(ur.RenameError, match=r"shared.*\bx\b.*\by\b"):
            ur.rename_plan({"abcdefgh1": ["x"], "abcdefgh2": ["y"]}, 8, 9)

    def test_merging_folders_are_refused(self, tmp_path):
        """A shorter length that gives two existing folders one name is
        refused before anything is renamed."""
        root = tmp_path / "sample_cache"
        (root / "sabcd1").mkdir(parents=True)
        (root / "sabcd2").mkdir()
        with pytest.raises(ur.RenameError, match="one name"):
            ur.rename_folders(str(tmp_path), {"sabcd1": "sabcd", "sabcd2": "sabcd"})
        assert sorted(os.listdir(root)) == ["sabcd1", "sabcd2"]


class TestSubstitute:
    def test_whole_words_only(self):
        plan = {"sabc": "sabcde"}
        assert ur.substitute("../sample_cache/sabc/t1/final.bam", plan) == \
            "../sample_cache/sabcde/t1/final.bam"
        assert ur.substitute("sabc_Cd1 sabcde xsabc sabcx", plan) == "sabcde_Cd1 sabcde xsabc sabcx"

    def test_is_idempotent_when_growing(self):
        plan = {"sabc": "sabcde"}
        once = ur.substitute("sample_cache/sabc/x", plan)
        assert ur.substitute(once, plan) == once


def _tree(out, uid):
    bam = out / "sample_cache" / uid / "t1" / "G" / "a1" / "final.bam"
    bam.parent.mkdir(parents=True)
    bam.write_text("bam")
    shortstack = out / "sample_cache" / uid / "t1" / "G" / "k1" / "shortstack"
    shortstack.mkdir(parents=True)
    links = []
    for rel, target in (("ChIP/mapped/final__a__G.bam", bam),
                        ("sRNA/mapped/a__G/shortstack", shortstack)):
        link = out / rel
        link.parent.mkdir(parents=True, exist_ok=True)
        link.symlink_to(os.path.relpath(target, link.parent))
        links.append(link)
    other = out / "ChIP" / "mapped" / "elsewhere.bam"
    other.symlink_to("/somewhere/sabc0/x.bam")
    return links


class TestRelink:
    def test_links_follow_and_keep_their_time(self, tmp_path):
        out = tmp_path / "out"
        links = _tree(out, "sabc")
        for link in links:
            os.utime(link, ns=(5, 5), follow_symlinks=False)
        ur.rename_folders(str(out), {"sabc": "sabcde"})
        done = ur.relink(str(out), {"sabc": "sabcde"})
        assert sorted(done) == sorted(str(p) for p in links)
        assert links[0].read_text() == "bam" and links[1].is_dir()
        assert all(os.lstat(p).st_mtime_ns == 5 for p in links)
        assert os.readlink(out / "ChIP" / "mapped" / "elsewhere.bam") == "/somewhere/sabc0/x.bam"
        assert ur.relink(str(out), {"sabc": "sabcde"}) == []


def _write_record(subject, key, record):
    """A record as snakemake.persistence.file writes it."""
    os.makedirs(subject, exist_ok=True)
    path = ur._record_path(str(subject), key)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(record, fh)
    return path


class TestRecords:
    def test_record_path_matches_snakemake(self, tmp_path):
        pytest.importorskip("snakemake")
        from snakemake.persistence.file import FilePersistence
        key = "results/sample_cache/sabc/" + "t1/" * 200 + "final.bam"
        fp = FilePersistence.__new__(FilePersistence)
        fp._max_len = None
        assert ur._record_path(str(tmp_path), key) == fp._record_path(str(tmp_path), key)
        assert ur._record_key(str(tmp_path), ur._record_path(str(tmp_path), key)) == key

    def test_rewrites_keys_inputs_and_params(self, tmp_path):
        meta = tmp_path / ".snakemake" / "metadata"
        long_key = "results/sample_cache/sabc/" + "t1/" * 200 + "final.bam"
        _write_record(meta, long_key, {"rule": "align", "input": []})
        _write_record(meta, "results/ChIP/mapped/final__a__G.bam", {
            "rule": "dispatch_final_bam",
            "input": ["results/sample_cache/sabc/t1/G/a1/final.bam"],
            "params": ["../../sample_cache/sabc/t1/G/a1/final.bam"],
            "input_checksums": {"results/sample_cache/sabc/t1/G/a1/final.bam": "x"}})
        _write_record(meta, "results/ChIP/other.txt", {"input": ["results/x"]})
        inc = tmp_path / ".snakemake" / "incomplete"
        _write_record(inc, "results/sample_cache/sabc/t1/trim.fq.gz", {"external_jobid": None})
        count, notes = ur.rewrite_records(str(tmp_path), {"sabc": "sabcde"}, "results")
        assert count == 3 and notes == []
        keys = {ur._record_key(str(meta), os.path.join(r, f))
                for r, _, fs in os.walk(meta) for f in fs}
        assert keys == {long_key.replace("sabc", "sabcde"), "results/ChIP/mapped/final__a__G.bam",
                        "results/ChIP/other.txt"}
        rec = json.loads(Path(ur._record_path(str(meta), "results/ChIP/mapped/final__a__G.bam")).read_text())
        assert rec["input"] == ["results/sample_cache/sabcde/t1/G/a1/final.bam"]
        assert rec["params"] == ["../../sample_cache/sabcde/t1/G/a1/final.bam"]
        assert list(rec["input_checksums"]) == ["results/sample_cache/sabcde/t1/G/a1/final.bam"]
        assert os.path.exists(ur._record_path(str(inc), "results/sample_cache/sabcde/t1/trim.fq.gz"))
        # the long key's old chunk directories are gone
        old_dir = os.path.dirname(ur._record_path(str(meta), long_key))
        assert not os.path.exists(old_dir)
        assert ur.rewrite_records(str(tmp_path), {"sabc": "sabcde"}, "results")[0] == 0

    def test_database_backend_is_named(self, tmp_path):
        (tmp_path / ".snakemake").mkdir()
        (tmp_path / ".snakemake" / "metadata.db").write_text("")
        _, notes = ur.rewrite_records(str(tmp_path), {"sabc": "sabcde"}, "results")
        assert notes and "metadata.db" in notes[0]

    def test_only_this_output_directorys_records(self, tmp_path):
        # Projects share the working directory's .snakemake, and one input has
        # one UID in each: the other project's folders keep their names.
        meta = tmp_path / ".snakemake" / "metadata"
        rec = {"input": ["{d}/sample_cache/sabc/t1/final.bam"],
               "params": ["../../sample_cache/sabc/t1/final.bam"]}
        for d in ("results_a", "results_b", str(tmp_path / "abs_out")):
            _write_record(meta, f"{d}/ChIP/mapped/final__a.bam",
                          {k: [v.format(d=d) for v in vs] for k, vs in rec.items()})
        count, _ = ur.rewrite_records(str(tmp_path), {"sabc": "sabcde"}, "results_a")
        assert count == 1
        read = lambda d: json.loads(Path(ur._record_path(
            str(meta), f"{d}/ChIP/mapped/final__a.bam")).read_text())
        assert read("results_a")["input"] == ["results_a/sample_cache/sabcde/t1/final.bam"]
        assert read("results_b")["input"] == ["results_b/sample_cache/sabc/t1/final.bam"]
        # an absolute output directory matches absolute keys
        out = str(tmp_path / "abs_out")
        assert ur.rewrite_records(str(tmp_path), {"sabc": "sabcde"}, out)[0] == 1
        assert "sabcde" in read(out)["params"][0]


class TestRenameUids:
    def test_nothing_to_do(self, tmp_path):
        assert ur.rename_uids(str(tmp_path), {}, str(tmp_path)) == []

    def test_lock_matters_only_with_a_tree(self, tmp_path):
        (tmp_path / ".snakemake" / "locks").mkdir(parents=True)
        (tmp_path / ".snakemake" / "locks" / "0.output.lock").write_text(str(tmp_path / "out" / "x"))
        assert ur.rename_uids(str(tmp_path / "out"), {"sabc": "sabcde"}, str(tmp_path)) == []
        (tmp_path / "out" / "sample_cache" / "sabc").mkdir(parents=True)
        with pytest.raises(ur.RenameError, match="holds a lock"):
            ur.rename_uids(str(tmp_path / "out"), {"sabc": "sabcde"}, str(tmp_path))

    def test_resumed_rename_checks_the_lock(self, tmp_path):
        # Folders renamed, links and records not yet: a run now holding a
        # lock must not have its records rewritten.
        out = tmp_path / "out"
        link = _tree(out, "sabc")[0]
        ur.rename_folders(str(out), {"sabc": "sabcde"})
        (tmp_path / ".snakemake" / "locks").mkdir(parents=True)
        (tmp_path / ".snakemake" / "locks" / "0.output.lock").write_text(str(tmp_path / "out" / "x"))
        with pytest.raises(ur.RenameError, match="holds a lock"):
            ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path))
        assert "sabcde" not in os.readlink(link)

    def test_records_of_other_workdirs(self, tmp_path, monkeypatch):
        """Records in another working directory that ran on the output
        directory are rewritten too; the output directory is taken as this
        process sees it, not relative to the other directory."""
        here, other = tmp_path / "here", tmp_path / "other"
        here.mkdir()
        monkeypatch.chdir(here)
        _tree(here / "results", "sabc")
        meta = other / ".snakemake" / "metadata"
        key = str(here / "results" / "ChIP" / "mapped" / "final__a__G.bam")
        _write_record(meta, key, {"input": [str(here / "results/sample_cache/sabc/x")]})
        (other / ".snakemake" / "locks").mkdir()
        notes = ur.rename_uids("results", {"sabc": "sabcde"}, str(here), [str(other)])
        assert "1 Snakemake record(s)" in notes[0]
        rec = json.loads(Path(ur._record_path(str(meta), key)).read_text())
        assert rec["input"] == [str(here / "results/sample_cache/sabcde/x")]

    def test_lock_in_another_workdir(self, tmp_path):
        out = tmp_path / "out"
        (out / "sample_cache" / "sabc").mkdir(parents=True)
        locks = tmp_path / "other" / ".snakemake" / "locks"
        locks.mkdir(parents=True)
        (locks / "0.output.lock").write_text(str(tmp_path / "out" / "x"))
        with pytest.raises(ur.RenameError, match="other"):
            ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path), [str(tmp_path / "other")])
        assert (out / "sample_cache" / "sabc").is_dir()


class TestNoExec:
    @pytest.mark.parametrize("argv", [
        ["--dry-run"], ["-n"], ["-np"], ["-pn"], ["-S"], ["-D"], ["-l"],
        ["--summary"], ["--list-rules"], ["--lc"], ["--list-changes=input"],
        ["--lint"], ["--lint=json"], ["--conda-create-envs-only"], ["--dag"],
        ["--cores", "4", "--rulegraph"]])
    def test_runs_no_job(self, argv):
        assert ur.no_exec(argv)

    @pytest.mark.parametrize("argv", [
        [], ["--cores", "4"], ["-p"], ["--nolock"], ["-j4"], ["--touch"],
        ["--", "results/ChIP/x.bam"], ["-s/path/Snakefile"],
        ["--config", "analysis_name=-n"]])
    def test_runs_jobs(self, argv):
        assert not ur.no_exec(argv)


class TestRepoint:
    def test_keeps_the_link_times(self, tmp_path):
        link = tmp_path / "input.bam"
        os.symlink("/gone/x.bam", link)
        os.utime(link, ns=(10**9, 2 * 10**9), follow_symlinks=False)
        ur.repoint(str(link), str(tmp_path / "x.bam"))
        assert os.readlink(link) == str(tmp_path / "x.bam")
        assert os.lstat(link).st_mtime_ns == 2 * 10**9


class TestLocksRecordsAndLinks:
    def test_lock_of_another_output_dir_does_not_block(self, tmp_path):
        out = tmp_path / "out"
        (out / "sample_cache" / "sabc").mkdir(parents=True)
        locks = tmp_path / ".snakemake" / "locks"
        locks.mkdir(parents=True)
        (locks / "0.output.lock").write_text(f"{tmp_path}/other_project/x.bam\n")
        ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path))
        assert (out / "sample_cache" / "sabcde").is_dir()

    def test_relative_lock_path_counts(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        (tmp_path / "results" / "sample_cache" / "sabc").mkdir(parents=True)
        locks = tmp_path / ".snakemake" / "locks"
        locks.mkdir(parents=True)
        (locks / "0.input.lock").write_text("results/ChIP/x.bam\n")
        with pytest.raises(ur.RenameError, match="holds a lock"):
            ur.rename_uids("results", {"sabc": "sabcde"}, str(tmp_path))

    def test_records_reached_through_another_path(self, tmp_path):
        """The output directory reached through a link: its records are
        still this output directory's."""
        real = tmp_path / "real"
        _tree(real / "results", "sabc")
        alias = tmp_path / "alias"
        alias.symlink_to(real)
        meta = tmp_path / "wd" / ".snakemake" / "metadata"
        key = str(alias / "results" / "ChIP" / "mapped" / "final__a__G.bam")
        _write_record(meta, key, {"input": [str(alias / "results/sample_cache/sabc/x")]})
        count, _ = ur.rewrite_records(str(tmp_path / "wd"), {"sabc": "sabcde"},
                                      str(real / "results"))
        assert count == 1

    def test_record_key_linking_outside_is_still_under(self, tmp_path):
        """An import's final.bam is a link to the user's file: the key is
        judged by its directory, not where the link points."""
        out = tmp_path / "out"
        d = out / "sample_cache" / "sabc" / "G" / "g1"
        d.mkdir(parents=True)
        (d / "final.bam").symlink_to(tmp_path / "user.bam")
        assert ur._under(str(d / "final.bam"), str(tmp_path), str(out))

    def test_workdirs_deduped_by_realpath(self, tmp_path):
        (tmp_path / "wd").mkdir()
        (tmp_path / "wd2").symlink_to(tmp_path / "wd")
        meta = tmp_path / "wd" / ".snakemake" / "metadata"
        out = tmp_path / "out"
        _tree(out, "sabc")
        _write_record(meta, str(out / "ChIP/mapped/final__a__G.bam"),
                      {"input": [str(out / "sample_cache/sabc/x")]})
        notes = ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path / "wd"),
                               [str(tmp_path / "wd2")])
        assert "1 Snakemake record(s)" in notes[0]

    @pytest.mark.skipif(os.geteuid() == 0, reason="root writes anywhere")
    def test_unwritable_record_refuses_before_any_change(self, tmp_path):
        out = tmp_path / "out"
        _tree(out, "sabc")
        other = tmp_path / "other"
        meta = other / ".snakemake" / "metadata"
        path = _write_record(meta, str(out / "ChIP/mapped/final__a__G.bam"),
                             {"input": [str(out / "sample_cache/sabc/x")]})
        d = os.path.dirname(path)
        os.chmod(d, 0o555)
        try:
            with pytest.raises(ur.RenameError, match="cannot write") as e:
                ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path), [str(other)])
            assert "workdirs" in str(e.value) and str(other) in str(e.value)
            assert (out / "sample_cache" / "sabc").is_dir()        # nothing renamed
        finally:
            os.chmod(d, 0o755)

    def test_unaccounted_folders_are_named(self, tmp_path):
        out = tmp_path / "out"
        (out / "sample_cache" / "sabc").mkdir(parents=True)
        (out / "sample_cache" / "sold1234").mkdir()
        notes = ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path))
        assert any("1 folder(s)" in n and "sold1234" in n for n in notes)

    def test_prefix_of_a_no_exec_flag(self):
        opts = lambda: ["--dry-run", "--dryrun", "--dag", "--directory", "--cores"]
        assert ur.no_exec(["--dry-r"], opts)
        assert not ur.no_exec(["--d"], opts)                  # ambiguous
        assert not ur.no_exec(["--dry-r"])                    # no option list
        assert ur.no_exec(["--list-conda-envs"]) and ur.no_exec(["--conda-cleanup-envs"])

    def test_repoint_moved(self, tmp_path):
        uid = tmp_path / "sample_cache" / "sabc"
        (uid / "G" / "g1").mkdir(parents=True)
        target = tmp_path / "moved.bam"
        target.write_text("bam")
        for p in (uid / "aligned_input.bam", uid / "G" / "g1" / "final.bam"):
            p.symlink_to(tmp_path / "gone.bam")
        # cluster_srna_bam's hard link to the import's link, a level down
        (uid / "G" / "g1" / "k1").mkdir()
        os.link(uid / "G" / "g1" / "final.bam", uid / "G" / "g1" / "k1" / "condensed.bam",
                follow_symlinks=False)
        (uid / "G" / "g1" / "ok.bam").symlink_to(target)          # not dangling
        (uid / "G" / "g1" / "rel").symlink_to("../missing")       # relative: left
        (uid / "G" / "g1" / "genome.fa").symlink_to(tmp_path / "gone.fa")   # not an input link
        done = ur.repoint_moved(str(uid), str(target))
        assert sorted(done) == sorted(str(p) for p in (uid / "aligned_input.bam",
                                                       uid / "G" / "g1" / "final.bam",
                                                       uid / "G" / "g1" / "k1" / "condensed.bam"))
        assert (uid / "G" / "g1" / "final.bam").read_text() == "bam"
        assert (uid / "G" / "g1" / "k1" / "condensed.bam").read_text() == "bam"
        assert os.readlink(uid / "G" / "g1" / "rel") == "../missing"
        assert os.readlink(uid / "G" / "g1" / "genome.fa") == str(tmp_path / "gone.fa")

    def test_repoint_a_name_that_holds_another_file(self, tmp_path):
        """Two BAMs whose names were swapped: neither link dangles, and each
        leads to the other sample's reads."""
        a, b = tmp_path / "a.bam", tmp_path / "b.bam"
        links = {}
        for uid, was, now in (("sa", a, b), ("sb", b, a)):
            (tmp_path / "sample_cache" / uid).mkdir(parents=True)
            links[uid] = tmp_path / "sample_cache" / uid / "aligned_input.bam"
            links[uid].symlink_to(was)
            now.write_text(uid)
        before = os.lstat(links["sa"]).st_mtime_ns
        for uid, now in (("sa", b), ("sb", a)):
            assert ur.repoint_moved(str(links[uid].parent), str(now)) == [str(links[uid])]
            assert links[uid].read_text() == uid
            assert ur.repoint_moved(str(links[uid].parent), str(now)) == []
        assert os.lstat(links["sa"]).st_mtime_ns == before


class TestRekeyFiles:
    def test_bam_kinds_follow_the_rename(self, tmp_path):
        """A BAM sample with no folder yet: its recorded kind (unaligned)
        must survive the rename, or it would be taken as aligned offline."""
        out = tmp_path / "out"
        (out / "sample_cache").mkdir(parents=True)
        (out / ".epicc").mkdir()
        kinds = out / ".epicc" / "bam_inputs.json"
        kinds.write_text(json.dumps({"sabc": False, "sother": True}))
        ur.rename_uids(str(out), {"sabc": "sabcde"}, str(tmp_path))
        assert json.loads(kinds.read_text()) == {"sabcde": False, "sother": True}
        # again (a stopped rename): nothing changes
        assert ur.rekey_files(str(out), {"sabc": "sabcde"}) == []
        assert json.loads(kinds.read_text()) == {"sabcde": False, "sother": True}

    def test_no_kinds_file(self, tmp_path):
        assert ur.rekey_files(str(tmp_path), {"sabc": "sabcde"}) == []


def test_no_exec_when_the_parser_fails():
    def broken():
        raise AttributeError("no get_argument_parser")
    assert ur.no_exec(["--dry-r"], broken)          # the safe side
    assert not ur.no_exec(["--cores", "4"], broken)  # never asked
