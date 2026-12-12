"""Tests for workflow/scripts/rfam_release.py and the rules that use it.

The Rfam release structural-RNA annotation reads is pinned unless
rfam_pin_release is false; then the main process takes the release Rfam's
CURRENT/README names and records it for the cluster jobs. The release is in
the download paths and the sRNA depletion digest, never CURRENT/.
"""

import http.client
import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO / "workflow"))

from scripts import release_pin, rfam_release  # noqa: E402
from scripts.rfam_release import (  # noqa: E402
    PINNED_RELEASE, RELEASE_FILES, pin_setting, release_from_readme, release_key,
    release_settings, release_url,
)

ENV_SETUP = (_REPO / "workflow" / "rules" / "environment_setup.smk").read_text()
SNAKEFILE = (_REPO / "workflow" / "Snakefile").read_text()

README = """Rfam: Multiple alignments, secondary structures and covariance models
of non-coding RNA families

Release {release}
------------

0. CONTENTS
"""


def _readme(release):
    def fetch(url):
        assert url == f"{rfam_release.RFAM_FTP}/CURRENT/README", url
        return README.format(release=release)
    return fetch


def _no_network(url):
    raise AssertionError(f"queried {url}")


def _all_there(url):
    return True


def _unpinned():
    return {"rfam_pin_release": False}


def _record(tmp_path):
    return json.loads((tmp_path / "rfam_release.json").read_text())


class TestHelpers:
    def test_pin_is_the_current_release_of_2026_12(self):
        assert PINNED_RELEASE == "15.1"

    def test_release_order_is_numeric(self):
        assert release_key("14.10") > release_key("14.9")
        assert sorted(["15.0", "14.10", "14.9", "15.1"], key=release_key) == \
            ["14.9", "14.10", "15.0", "15.1"]

    def test_readme_release(self):
        assert release_from_readme(README.format(release="15.1")) == "15.1"
        with pytest.raises(ValueError):
            release_from_readme("no release here")

    def test_release_url_is_the_release_folder(self):
        assert release_url("15.1", "Rfam.cm.gz") == \
            "https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/Rfam.cm.gz"

    @pytest.mark.parametrize("value,want", [
        (None, True), (True, True), (False, False), ("true", True), ("No", False),
        ("1", True), ("0", False), (1, True), (0, False), ("on", True), ("Off", False),
        (1.0, True), (0.0, False)])
    def test_pin_setting(self, value, want):
        assert pin_setting({"rfam_pin_release": value}) is want

    def test_pin_absent_is_on(self):
        assert pin_setting({}) is True

    @pytest.mark.parametrize("value", ["maybe", "2", 2, 0.5, "1.0", [True]])
    def test_pin_setting_refuses(self, value):
        with pytest.raises(ValueError, match="rfam_pin_release"):
            pin_setting({"rfam_pin_release": value})


class TestRetries:
    """release_pin.retried / url_exists, shared with JASPAR's file check."""

    def test_refused_connection_is_retried(self):
        calls, slept = [], []
        def call():
            calls.append(1)
            if len(calls) < 3:
                raise ConnectionRefusedError("refused")
            return "ok"
        assert release_pin.retried(call, sleep=slept.append) == "ok"
        assert len(calls) == 3 and slept == [release_pin.RETRY_DELAY] * 2

    def test_gives_up_after_the_last_try(self):
        slept = []
        def call():
            raise ConnectionRefusedError("refused")
        with pytest.raises(OSError):
            release_pin.retried(call, tries=3, sleep=slept.append)
        assert len(slept) == 2

    def test_client_error_is_not_retried(self):
        calls = []
        def call():
            calls.append(1)
            raise urllib.error.HTTPError("u", 404, "Not Found", {}, None)
        with pytest.raises(urllib.error.HTTPError):
            release_pin.retried(call, sleep=lambda d: None)
        assert len(calls) == 1

    def test_server_error_is_retried(self):
        calls = []
        def call():
            calls.append(1)
            raise urllib.error.HTTPError("u", 503, "Busy", {}, None)
        with pytest.raises(urllib.error.HTTPError):
            release_pin.retried(call, tries=3, sleep=lambda d: None)
        assert len(calls) == 3

    def test_delay_read_when_called(self, monkeypatch):
        slept = []
        monkeypatch.setattr(release_pin, "RETRY_DELAY", 0.25)
        monkeypatch.setattr(release_pin.time, "sleep", slept.append)
        with pytest.raises(OSError):
            release_pin.retried(_refuse, tries=2)
        assert slept == [0.25]

    @pytest.fixture
    def no_wait(self, monkeypatch):
        monkeypatch.setattr(release_pin.time, "sleep", lambda d: None)

    def _urlopen(self, monkeypatch, error):
        def urlopen(req, timeout):
            raise error(req)
        monkeypatch.setattr(urllib.request, "urlopen", urlopen)

    def test_404_is_missing(self, monkeypatch, no_wait):
        self._urlopen(monkeypatch, lambda r: urllib.error.HTTPError(r.full_url, 404, "x", {}, None))
        assert release_pin.url_exists("https://x/a") is False

    @pytest.mark.parametrize("error", [
        lambda r: urllib.error.URLError(ConnectionRefusedError("refused")),
        lambda r: urllib.error.HTTPError(r.full_url, 503, "Busy", {}, None),
        lambda r: http.client.LineTooLong("header line"),
    ])
    def test_no_answer_raises(self, monkeypatch, no_wait, error):
        """Refused, a server error or a garbled reply: not 'missing'."""
        self._urlopen(monkeypatch, error)
        with pytest.raises(Exception) as e:
            release_pin.url_exists("https://x/a")
        assert not isinstance(e.value, AssertionError)


def _refuse():
    raise ConnectionRefusedError("refused")


class TestReleaseSettings:
    def test_pinned_by_default_without_query(self, tmp_path):
        assert release_settings({}, str(tmp_path), fetch=_no_network) == (PINNED_RELEASE, [])
        assert not (tmp_path / "rfam_release.json").exists()

    def test_unpinned_records_a_newer_release_and_warns(self, tmp_path):
        release, warnings = release_settings(_unpinned(), str(tmp_path),
                                             fetch=_readme("15.2"), exists=_all_there)
        assert release == "15.2"
        assert "reruns cmscan" in warnings[0]
        assert _record(tmp_path) == {"release": "15.2"}

    def test_unpinned_checks_every_file_of_the_release(self, tmp_path):
        asked = []
        def exists(url):
            asked.append(url)
            return True
        release_settings(_unpinned(), str(tmp_path), fetch=_readme("15.2"), exists=exists)
        assert asked == [release_url("15.2", n) for n in RELEASE_FILES]

    def test_release_missing_a_file_falls_back(self, tmp_path):
        def exists(url):
            return "family.txt.gz" not in url
        release, warnings = release_settings(_unpinned(), str(tmp_path),
                                             fetch=_readme("15.2"), exists=exists)
        assert release == PINNED_RELEASE
        assert any("lacks database_files/family.txt.gz" in w for w in warnings)
        assert not (tmp_path / "rfam_release.json").exists()

    def test_unreachable_file_check_is_not_reported_missing(self, tmp_path):
        """A refused connection is no answer: the warning says the files could
        not be checked, not that the folder lacks them (Evan, #171)."""
        def refused(url):
            raise ConnectionRefusedError("refused")
        release, warnings = release_settings(_unpinned(), str(tmp_path),
                                             fetch=_readme("15.2"), exists=refused)
        assert release == PINNED_RELEASE
        assert any("could not be checked" in w for w in warnings)
        assert not any("lacks" in w for w in warnings)
        assert not (tmp_path / "rfam_release.json").exists()

    def test_garbled_file_check_falls_back(self, tmp_path):
        """A reply that is neither an answer nor a network error (a bad
        header) falls back with the same warning instead of stopping the run."""
        def garbled(url):
            raise http.client.LineTooLong("header line")
        release, warnings = release_settings(_unpinned(), str(tmp_path),
                                             fetch=_readme("15.2"), exists=garbled)
        assert release == PINNED_RELEASE
        assert any("could not be checked" in w for w in warnings)

    def test_never_older_than_the_pin(self, tmp_path):
        release, _ = release_settings(_unpinned(), str(tmp_path),
                                      fetch=_readme("14.10"), exists=_no_network)
        assert release == PINNED_RELEASE
        assert _record(tmp_path) == {"release": PINNED_RELEASE}

    def test_never_older_than_the_record(self, tmp_path):
        (tmp_path / "rfam_release.json").write_text('{"release": "15.3"}')
        release, _ = release_settings(_unpinned(), str(tmp_path),
                                      fetch=_readme("15.2"), exists=_no_network)
        assert release == "15.3"

    def test_same_release_needs_no_file_check(self, tmp_path):
        (tmp_path / "rfam_release.json").write_text('{"release": "15.2"}')
        release, _ = release_settings(_unpinned(), str(tmp_path),
                                      fetch=_readme("15.2"), exists=_no_network)
        assert release == "15.2"

    def test_network_failure_uses_the_record(self, tmp_path):
        (tmp_path / "rfam_release.json").write_text('{"release": "15.2"}')
        def down(url):
            raise OSError("connection refused")
        release, warnings = release_settings(_unpinned(), str(tmp_path), fetch=down)
        assert release == "15.2"
        assert any("Could not read the current Rfam release" in w for w in warnings)

    def test_network_failure_without_record_uses_the_pin(self, tmp_path):
        def down(url):
            raise OSError("connection refused")
        assert release_settings(_unpinned(), str(tmp_path), fetch=down)[0] == PINNED_RELEASE

    def test_cluster_jobs_read_the_record(self, tmp_path):
        (tmp_path / "rfam_release.json").write_text('{"release": "15.2"}')
        assert release_settings(_unpinned(), str(tmp_path), main=False,
                                fetch=_no_network) == ("15.2", [])

    def test_cluster_jobs_without_record_use_the_pin(self, tmp_path):
        assert release_settings(_unpinned(), str(tmp_path), main=False,
                                fetch=_no_network) == (PINNED_RELEASE, [])

    def test_unreadable_record_is_ignored(self, tmp_path):
        (tmp_path / "rfam_release.json").write_text('{"release": "../x"}')
        assert release_settings(_unpinned(), str(tmp_path), main=False)[0] == PINNED_RELEASE

    def test_not_needed_neither_queries_nor_warns(self, tmp_path):
        assert release_settings(_unpinned(), str(tmp_path), needed=False,
                                fetch=_no_network) == (PINNED_RELEASE, [])

    def test_frozen_keeps_the_record_and_writes_nothing(self, tmp_path):
        (tmp_path / "rfam_release.json").write_text('{"release": "15.2"}')
        release, warnings = release_settings(_unpinned(), str(tmp_path), frozen=True,
                                             fetch=_no_network)
        assert release == "15.2"
        assert any("holds a lock" in w for w in warnings)
        assert _record(tmp_path) == {"release": "15.2"}

    def test_record_dir_is_created(self, tmp_path):
        record_dir = tmp_path / "results" / ".epicc"
        release_settings(_unpinned(), str(record_dir), fetch=_readme("15.2"),
                         exists=_all_there)
        assert json.loads((record_dir / "rfam_release.json").read_text()) == {"release": "15.2"}


def _rule(name):
    m = re.search(rf"^rule {name}:\n(.*?)(?=^rule |^# ---|\Z)", ENV_SETUP, re.S | re.M)
    assert m, name
    return m.group(1)


class TestRules:
    def test_no_download_reads_current(self):
        assert "/CURRENT/" not in ENV_SETUP

    @pytest.mark.parametrize("rule,files", [
        ("download_rfam", ["Rfam.cm.gz", "Rfam.clanin"]),
        ("download_rfam_family_table", ["database_files/family.txt.gz"]),
    ])
    def test_downloads_from_the_release_folder(self, rule, files):
        body = _rule(rule)
        for f in files:
            assert f"{{RFAM_FTP}}/{{wildcards.rfam_release}}/{f}" in body
        assert "{{rfam_release}}" in body.split("log:")[0]
        assert re.search(r'rfam_release = r"\\d\+\\.\\d\+"', body)
        # one log per release, so two releases' downloads never share one
        assert "{rfam_release}.log" in body

    def test_built_files_are_kept_per_release(self):
        """cmscan, class selection and the index sit under rfam_<release>, so
        analyses sharing a genome folder on two releases rebuild nothing of
        each other's, and switching back reuses what a release built."""
        build = _rule("build_structural_rna_db")
        assert 'f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.cm"' in build
        for f in ("structural_rnas.fa", "infernal.tblout"):
            assert f"/structural_RNAs/{{{{ref_genome}}}}/rfam_{{{{rfam_release}}}}/{f}" in build
        select = _rule("select_structural_rna_classes")
        assert 'f"{GENOMES_DIR}/rfam/{{rfam_release}}/family.txt.gz"' in select
        for f in ("infernal.tblout", "structural_rnas_selected.fa", "structural_rnas_selected.bed"):
            assert f"/structural_RNAs/{{{{ref_genome}}}}/rfam_{{{{rfam_release}}}}/{f}" in select
        srna = (_REPO / "workflow" / "rules" / "smallRNA.smk").read_text()
        assert "/structural_RNAs/{{ref_genome}}/{{source}}/structural_rnas_bt2_index" in srna
        assert 'source = r"fafile|rfam_\\d+\\.\\d+"' in srna
        tree = (_REPO / "workflow" / "rules" / "sample_tree.smk").read_text()
        assert "index = lambda wildcards: structural_rna_index(wildcards.genome)" in tree
        assert "structural_RNAs/{{genome}}_bt2_index" not in tree
        assert "structural_RNAs/{{ref_genome}}_bt2_index" not in srna

    def test_source_of_a_genome(self):
        assert 'return f"rfam_{RFAM_RELEASE}" if _structural_rnas_from_rfam(genome) else "fafile"' \
            in ENV_SETUP

    def test_build_shell_unchanged(self):
        """build_structural_rna_db's shell is the slow cmscan step: a release
        change reruns it through its inputs, not through its code."""
        shell = _rule("build_structural_rna_db").split('shell:\n        """', 1)[1]
        assert "rfam_release" not in shell and "RFAM" not in shell
        assert "{input.rfam_cm}" in shell and "{input.rfam_clanin}" in shell

    def test_release_is_in_the_depletion_digest(self):
        srna = SNAKEFILE[SNAKEFILE.index("def _srna_settings(row):"):]
        srna = srna[:srna.index("\ndef ")]
        auto = srna[srna.index("else:"):]
        assert 'out["d"]["rfam_release"] = RFAM_RELEASE' in auto
        # not for a genome whose structural RNAs come from its own FASTA
        own = srna[srna.index("if override and"):srna.index("else:")]
        assert "RFAM_RELEASE" not in own

    def test_shipped_options_pin(self):
        import yaml
        cfg = yaml.safe_load((_REPO / "config" / "epicc-options.yaml").read_text())
        assert cfg["rfam_pin_release"] is True


def _load_epicc():
    import importlib.util
    from importlib.machinery import SourceFileLoader
    loader = SourceFileLoader("epicc_cli_rfam", str(_REPO / "epicc"))
    spec = importlib.util.spec_from_loader("epicc_cli_rfam", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_rfam", mod)
    loader.exec_module(mod)
    return mod


class TestCli:
    epicc = _load_epicc()

    def _merged(self, tmp_path, monkeypatch, cmd, *flags):
        import yaml
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({"rfam_pin_release": True, "genomes": {}}))
        monkeypatch.chdir(tmp_path)
        args = self.epicc.build_parser().parse_args([cmd, "--samples", "s.tsv", *flags])
        args.options = str(opts)
        args.te_file = None
        return yaml.safe_load(Path(self.epicc._prepare_options_file(args)).read_text())

    @pytest.mark.parametrize("cmd", ["run", "validate"])
    def test_unset_by_default(self, cmd):
        args = self.epicc.build_parser().parse_args([cmd, "--samples", "s.tsv"])
        assert args.rfam_pin_release is None

    def test_output_has_the_flag(self):
        """An output target of an unpinned run must plan with its release."""
        args = self.epicc.build_parser().parse_args(
            ["output", "--samples", "s.tsv", "--plot-type", "srna-clusters",
             "--input-file", "x.gff", "--no-rfam-pin-release"])
        assert args.rfam_pin_release is False

    @pytest.mark.parametrize("cmd", ["run", "validate"])
    @pytest.mark.parametrize("flag,want", [("--rfam-pin-release", True),
                                           ("--no-rfam-pin-release", False)])
    def test_written_to_merged_options(self, tmp_path, monkeypatch, cmd, flag, want):
        assert self._merged(tmp_path, monkeypatch, cmd, flag)["rfam_pin_release"] is want

    def test_not_a_config_override(self):
        args = self.epicc.build_parser().parse_args(
            ["run", "--samples", "s.tsv", "--no-rfam-pin-release"])
        assert not any(o.startswith("rfam_pin_release")
                       for o in self.epicc._collect_config_overrides(args))

    def test_flags_exclusive(self):
        with pytest.raises(SystemExit):
            self.epicc.build_parser().parse_args(
                ["run", "--samples", "s.tsv", "--rfam-pin-release", "--no-rfam-pin-release"])
