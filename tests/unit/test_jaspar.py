"""Tests for workflow/scripts/jaspar.py: the JASPAR database of each genome.

A genome's database is auto (the group of its taxonomy), a JASPAR group, a
URL or a local path; the release is pinned unless jaspar_pin_release is false.
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO_ROOT / "workflow"))

from scripts import jaspar  # noqa: E402
from scripts.jaspar import (  # noqa: E402
    ALL, PINNED_RELEASE, check_meme_file, genome_settings, group_file_name,
    group_from_lineage, group_from_report, group_url, latest_release,
    parse_cli, parse_value, release_settings, release_with_files, url_file_name,
    url_from_group_file,
)

SCRIPT = _REPO_ROOT / "workflow" / "scripts" / "jaspar.py"

# Lineages as NCBI's taxonomy report gives them (parents), checked 2026-12-04.
ARABIDOPSIS = [1, 131567, 2759, 33090, 35493, 131221, 3193, 58023, 78536, 58024,
               3398, 1437183, 71240, 91827, 1437201, 71275, 91836, 3699, 3700,
               980083, 3701]


class TestFileNames:
    def test_group_file(self):
        assert (group_file_name("2026", "plants")
                == "JASPAR2026_CORE_plants_non-redundant_pfms_meme.txt")

    def test_all_taxa_file(self):
        assert group_file_name("2026", ALL) == "JASPAR2026_CORE_non-redundant_pfms_meme.txt"

    def test_url(self):
        assert group_url("2026", "fungi") == (
            "https://jaspar.elixir.no/download/data/2026/CORE/"
            "JASPAR2026_CORE_fungi_non-redundant_pfms_meme.txt")

    @pytest.mark.parametrize("group", list(jaspar.GROUPS) + [ALL])
    def test_url_read_back_from_file_name(self, group):
        name = group_file_name("2024", group)
        assert url_from_group_file(name) == group_url("2024", group)

    def test_url_file_names_differ_by_url(self):
        a = url_file_name("https://a.org/x/motifs.meme")
        b = url_file_name("https://b.org/x/motifs.meme")
        assert a != b
        assert a.startswith("url_") and a.endswith("__motifs.meme")

    def test_url_file_name_drops_query_and_unsafe_chars(self):
        name = url_file_name("https://a.org/my motifs.txt?x=1")
        assert name.endswith("__my-motifs.txt")

    def test_file_names_match_rule_patterns(self):
        import re
        assert re.fullmatch(jaspar.GROUP_FILE_RE, group_file_name("2026", "plants"))
        assert re.fullmatch(jaspar.GROUP_FILE_RE, group_file_name("2026", ALL))
        assert re.fullmatch(jaspar.URL_FILE_RE, url_file_name("https://a.org/m.meme"))


class TestParseValue:
    @pytest.mark.parametrize("value", [None, "", "auto", "AUTO", "  ", "<auto>"])
    def test_auto(self, value):
        assert parse_value(value) == ("auto", None)

    @pytest.mark.parametrize("value", ["plants", "Vertebrates", "all"])
    def test_group(self, value):
        assert parse_value(value) == ("group", value.lower())

    def test_url(self):
        u = "https://jaspar.elixir.no/x.txt"
        assert parse_value(u) == ("url", u)

    @pytest.mark.parametrize("value", ["data/m.meme", "m.txt", "/abs/m"])
    def test_path(self, value):
        assert parse_value(value) == ("path", value)

    def test_misspelt_group_is_an_error(self):
        with pytest.raises(ValueError, match="no JASPAR group"):
            parse_value("plant")


class TestGenomeSettings:
    def test_default_is_auto(self):
        out, warnings = genome_settings({"genomes": {"A": {}, "B": {"jaspar_db": "fungi"}}})
        assert out == {"A": ("auto", None), "B": ("group", "fungi")}
        assert warnings == []

    @pytest.mark.parametrize("strict", [True, False])
    def test_top_level_key_is_refused_with_the_line_to_write(self, strict):
        # refused even with motifs off: a replaced option stops the run
        with pytest.raises(ValueError) as err:
            genome_settings({"jaspar_db": "my/file.meme", "genomes": {"A": {}}}, strict=strict)
        assert "genomes.<GENOME>.jaspar_db" in str(err.value)
        assert 'jaspar_db: "my/file.meme"' in str(err.value)
        assert "--jaspar-db my/file.meme" in str(err.value)

    def test_old_shipped_default_is_refused_saying_auto_replaces_it(self):
        with pytest.raises(ValueError, match="no longer shipped") as err:
            genome_settings({"jaspar_db": jaspar.LEGACY_SHIPPED, "genomes": {"A": {}}})
        assert "Remove jaspar_db" in str(err.value)

    @pytest.mark.parametrize("value", [None, ""])
    def test_empty_top_level_key_is_refused_too(self, value):
        with pytest.raises(ValueError, match="Remove jaspar_db from the options file"):
            genome_settings({"jaspar_db": value, "genomes": {}})

    def test_error_names_the_genome(self):
        with pytest.raises(ValueError, match="genomes.A.jaspar_db"):
            genome_settings({"genomes": {"A": {"jaspar_db": "plant"}}})

    def test_bad_value_only_warns_when_motifs_are_off(self):
        out, warnings = genome_settings({"genomes": {"A": {"jaspar_db": "plant"}}}, strict=False)
        assert out == {"A": ("auto", None)}
        assert "motifs are off" in warnings[0]


class TestGroupFromTaxonomy:
    @pytest.mark.parametrize("taxid,group", [
        (33090, "plants"), (4751, "fungi"), (50557, "insects"),
        (6231, "nematodes"), (7712, "urochordates"), (7742, "vertebrates")])
    def test_each_group(self, taxid, group):
        assert group_from_lineage([1, 131567, 2759, taxid, 99999]) == group

    def test_arabidopsis(self):
        assert group_from_lineage(ARABIDOPSIS) == "plants"

    def test_no_match_is_all(self):
        assert group_from_lineage([1, 131567, 2759, 5794]) == ALL  # Apicomplexa

    def test_report(self):
        report = {"reports": [{"taxonomy": {"tax_id": 3702, "parents": ARABIDOPSIS}}]}
        assert group_from_report(report)[0] == "plants"

    def test_empty_report(self):
        group, note = group_from_report({"reports": []})
        assert group == ALL and "no report" in note
        assert group_from_report(None)[0] == ALL


def _group(tmp_path, taxid, report, source):
    """Run `jaspar.py group`; (exit code, group.json or None, stderr)."""
    taxid_file = tmp_path / "taxid.json"
    taxid_file.write_text(json.dumps({"ncbi_taxid": taxid}))
    report_file = tmp_path / "report.json"
    report_file.write_text(report)
    out = tmp_path / "group.json"
    if out.exists():
        out.unlink()
    r = subprocess.run([sys.executable, "-I", str(SCRIPT), "group",
                        str(taxid_file), str(report_file), str(out), source],
                       capture_output=True, text=True)
    got = json.loads(out.read_text()) if out.exists() else None
    return r.returncode, got, r.stderr


LINEAGE_REPORT = json.dumps({"reports": [{"taxonomy": {"tax_id": 3702, "parents": ARABIDOPSIS}}]})
# What `datasets summary taxonomy taxon 99999999` prints (exit 0), checked 2026-12-04.
UNKNOWN_TAXID_REPORT = json.dumps({"reports": [{"errors": [{
    "invalid_identifiers": ["99999999"],
    "reason": "The taxonomy name you specified (99999999) is not a recognized NCBI Taxonomy name."}],
    "query": ["99999999"]}], "total_count": 1})


class TestGroupScript:
    def test_lineage(self, tmp_path):
        code, got, err = _group(tmp_path, "3702", LINEAGE_REPORT, "taxid")
        assert code == 0 and got["group"] == "plants" and err == ""

    def test_name_lookup_when_resolve_taxid_found_none(self, tmp_path):
        # resolve_taxid's null may be a network failure: the checkpoint looks
        # genus and species up again, and the answer sets the group.
        code, got, _ = _group(tmp_path, None, LINEAGE_REPORT, "name")
        assert code == 0 and got["group"] == "plants" and got["ncbi_taxid"] == 3702

    def test_no_taxid_and_no_name_warns_and_takes_all(self, tmp_path):
        code, got, err = _group(tmp_path, None, "", "none")
        assert code == 0 and got["group"] == ALL and "WARNING" in err

    def test_unknown_name_warns_and_takes_all(self, tmp_path):
        code, got, err = _group(tmp_path, None, "", "unknown_name")
        assert code == 0 and got["group"] == ALL and "does not recognise" in err

    def test_unknown_taxid_names_the_setting(self, tmp_path):
        # A wrong ncbi_taxid is no transient failure: say so, don't say rerun.
        code, got, err = _group(tmp_path, "99999999", UNKNOWN_TAXID_REPORT, "taxid")
        assert code == 1 and got is None
        assert "ncbi_taxid" in err and "rerun" not in err

    @pytest.mark.parametrize("source", ["taxid", "name"])
    @pytest.mark.parametrize("report", ["not json", json.dumps({"reports": []}), ""])
    def test_failed_lookup_stops(self, tmp_path, source, report):
        # A failed lookup is not a no-match: no output, so the next run retries.
        code, got, err = _group(tmp_path, "3702" if source == "taxid" else None, report, source)
        assert code == 1 and got is None and "ERROR" in err


class TestParseCli:
    def test_one_value_for_every_genome(self):
        assert parse_cli("/data/m.meme") == {"*": "/data/m.meme"}

    def test_url_with_query_is_one_value(self):
        u = "https://x.org/m.meme?a=1"
        assert parse_cli(u) == {"*": u}

    def test_per_genome(self):
        assert parse_cli("ColCEN=plants,hg38=/d/v.meme") == {"ColCEN": "plants", "hg38": "/d/v.meme"}

    def test_per_genome_url(self):
        assert parse_cli("G=https://x.org/m.meme?a=1") == {"G": "https://x.org/m.meme?a=1"}

    def test_per_genome_url_with_key_value_query(self):
        assert parse_cli("G=https://x.org/m.meme?a=1,b=2,H=plants") == {
            "G": "https://x.org/m.meme?a=1,b=2", "H": "plants"}
        # With the genomes known, only their names start a new value.
        assert parse_cli("G=https://x.org/m.meme?a=1,b=plants", genomes=["G"]) == {
            "G": "https://x.org/m.meme?a=1,b=plants"}

    def test_misspelt_genome_after_a_plain_url_is_kept_apart(self):
        # No query string, so ',mm1O=' can only be a genome: the unknown-genome
        # check then reports it.
        assert parse_cli("hg38=https://x.org/m.meme,mm1O=vertebrates", genomes=["hg38", "mm10"]) == {
            "hg38": "https://x.org/m.meme", "mm1O": "vertebrates"}

    def test_piece_without_value_names_itself(self):
        with pytest.raises(ValueError, match="'hg38' is not GENOME=VALUE"):
            parse_cli("ColCEN=plants,hg38")

    def test_per_genome_url_with_comma(self):
        assert parse_cli("G=https://x.org/m.meme?ids=1,2,H=plants") == {
            "G": "https://x.org/m.meme?ids=1,2", "H": "plants"}

    def test_group(self):
        assert parse_cli("vertebrates") == {"*": "vertebrates"}

    @pytest.mark.parametrize("bad", ["", "A=plants,B", "A=plants,A=fungi", "A=plant"])
    def test_errors(self, bad):
        with pytest.raises(ValueError):
            parse_cli(bad)


class TestCheckMemeFile:
    def test_good(self, tmp_path):
        f = tmp_path / "m.txt"
        f.write_text("MEME version 4\n\nALPHABET= ACGT\n\nMOTIF MA0001.1 X\n")
        check_meme_file(f)

    def test_html_page(self, tmp_path):
        f = tmp_path / "m.txt"
        f.write_text("<html>Not found</html>")
        with pytest.raises(ValueError, match="not a MEME"):
            check_meme_file(f)

    def test_no_motif(self, tmp_path):
        f = tmp_path / "m.txt"
        f.write_text("MEME version 4\n")
        with pytest.raises(ValueError, match="no MOTIF"):
            check_meme_file(f)

    def test_script_exit_code(self, tmp_path):
        f = tmp_path / "m.txt"
        f.write_text("<html/>")
        r = subprocess.run([sys.executable, "-I", str(SCRIPT), "check", str(f)],
                           capture_output=True, text=True)
        assert r.returncode == 1 and "ERROR" in r.stderr


def _api(pages):
    """A fake fetch serving JASPAR's paged releases API."""
    def fetch(url):
        return pages[url]
    return fetch


PAGES = {
    jaspar.RELEASES_API: {"next": "p2", "results": [{"year": "2026"}, {"year": "2024"}]},
    "p2": {"next": None, "results": [{"year": "2018"}]},
}


def _all_there(url):
    return True


class TestRelease:
    def test_latest(self):
        assert latest_release(_api(PAGES)) == "2026"

    def test_pinned_by_default(self, tmp_path):
        assert release_settings({}, str(tmp_path)) == (PINNED_RELEASE, [])

    def test_null_is_pinned(self, tmp_path):
        def no_network(url):
            raise AssertionError("queried while pinned")
        assert release_settings({"jaspar_pin_release": None}, str(tmp_path),
                                fetch=no_network) == (PINNED_RELEASE, [])

    def test_pinned_string(self, tmp_path):
        assert release_settings({"jaspar_pin_release": "true"}, str(tmp_path))[0] == PINNED_RELEASE
        with pytest.raises(ValueError):
            release_settings({"jaspar_pin_release": "maybe"}, str(tmp_path))

    @pytest.mark.parametrize("value,pinned", [("off", False), ("On", True), (0, False),
                                              (1, True), ("no", False), (1.0, True)])
    def test_pin_reads_as_rfam_pin_does(self, tmp_path, value, pinned):
        """One reading for both pins (release_pin.py), as the builder imports them."""
        def no_network(url):
            raise OSError("offline")
        release, warnings = release_settings({"jaspar_pin_release": value}, str(tmp_path),
                                             fetch=no_network, exists=_all_there)
        assert release == PINNED_RELEASE  # unpinned and offline falls back to it
        # unpinned says so (and fails to query); pinned queries nothing
        assert bool(warnings) is not pinned

    def test_unreachable_file_check_warns_instead_of_skipping(self, tmp_path):
        """A HEAD that can't be asked is no answer: the newest release isn't
        skipped as lacking its files, the run falls back and says why."""
        pages = {jaspar.RELEASES_API: {"next": None,
                                       "results": [{"year": "2028"}, {"year": "2026"}]}}
        def refused(url):
            raise ConnectionRefusedError("refused")
        release, warnings = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                             fetch=_api(pages), exists=refused)
        assert release == PINNED_RELEASE
        assert any("Could not read the latest JASPAR release" in w for w in warnings)
        assert not (tmp_path / "jaspar_release.json").exists()

    @pytest.mark.parametrize("value", [2, "2", 0.5, [True]])
    def test_pin_refuses_other_values(self, tmp_path, value):
        with pytest.raises(ValueError, match="jaspar_pin_release"):
            release_settings({"jaspar_pin_release": value}, str(tmp_path))

    def test_unpinned_records_and_warns(self, tmp_path):
        pages = {jaspar.RELEASES_API: {"next": None,
                                       "results": [{"year": "2028"}, {"year": "2026"}]}}
        release, warnings = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                             fetch=_api(pages), exists=_all_there)
        assert release == "2028"
        assert "reruns the tomtom step" in warnings[0]
        rec = json.loads((tmp_path / "jaspar_release.json").read_text())
        assert rec == {"release": "2028"}

    def test_newest_release_missing_a_group_file_is_skipped(self, tmp_path):
        pages = {jaspar.RELEASES_API: {"next": None,
                                       "results": [{"year": "2028"}, {"year": "2026"}]}}
        def exists(url):
            return "2028_CORE_urochordates" not in url
        release, _ = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                      fetch=_api(pages), exists=exists)
        assert release == "2026"

    def test_recorded_release_needs_no_check(self, tmp_path):
        (tmp_path / "jaspar_release.json").write_text('{"release": "2026"}')
        pages = {jaspar.RELEASES_API: {"next": None, "results": [{"year": "2026"}]}}
        def no_head(url):
            raise AssertionError("checked files of the recorded release again")
        release, _ = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                      fetch=_api(pages), exists=no_head)
        assert release == "2026"

    def test_withdrawn_recorded_release_is_kept_and_named(self, tmp_path):
        (tmp_path / "jaspar_release.json").write_text('{"release": "2028"}')
        pages = {jaspar.RELEASES_API: {"next": None, "results": [{"year": "2026"}]}}
        release, warnings = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                             fetch=_api(pages), exists=_all_there)
        assert release == "2028"
        assert any("no longer listed" in w for w in warnings)
        assert not any("Could not read" in w for w in warnings)

    def test_release_with_files(self):
        assert release_with_files(["2024", "2026"], lambda u: "2026" not in u) == "2024"
        with pytest.raises(ValueError):
            release_with_files(["2026"], lambda u: False)

    def test_jobs_read_the_record(self, tmp_path):
        (tmp_path / "jaspar_release.json").write_text('{"release": "2028"}')
        def no_network(url):
            raise AssertionError("a cluster job queried the API")
        assert release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                main=False, fetch=no_network) == ("2028", [])

    def test_a_locked_run_keeps_its_release(self, tmp_path):
        # A validate beside a running run must not change what its jobs read.
        (tmp_path / "jaspar_release.json").write_text('{"release": "2026"}')
        def no_network(url):
            raise AssertionError("queried while another run holds the release")
        release, warnings = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                             frozen=True, fetch=no_network)
        assert release == "2026"
        assert any("holds a lock" in w for w in warnings)

    def test_a_locked_run_without_record_plans_what_its_jobs_read(self, tmp_path):
        # The lock may be another output directory's run: plan with what this
        # run's jobs will read (no record: the pinned release), never query.
        def no_network(url):
            raise AssertionError("queried while another run holds a lock")
        release, _ = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                      frozen=True, fetch=no_network)
        assert release == PINNED_RELEASE
        assert release == release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                           main=False)[0]
        assert not (tmp_path / "jaspar_release.json").exists()

    def test_unreachable_api_falls_back(self, tmp_path):
        def down(url):
            raise OSError("no route")
        release, warnings = release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                             fetch=down)
        assert release == PINNED_RELEASE
        assert any("Could not read" in w for w in warnings)

    def test_unneeded_does_not_query(self, tmp_path):
        def no_network(url):
            raise AssertionError("queried with motifs off")
        assert release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                needed=False, fetch=no_network) == (PINNED_RELEASE, [])
        (tmp_path / "jaspar_release.json").write_text('{"release": "2028"}')
        assert release_settings({"jaspar_pin_release": False}, str(tmp_path),
                                needed=False, fetch=no_network) == ("2028", [])


class TestRules:
    """The JASPAR rules take no path into the checkout as a param: a moved
    checkout or a reinstalled epicc would rerun every download, and every
    tomtom after it."""

    def test_no_script_param(self):
        smk = (_REPO_ROOT / "workflow" / "rules" / "environment_setup.smk").read_text()
        section = smk[smk.index("JASPAR motif databases"):]
        assert "params.script" not in section
        assert section.count('"{JASPAR_SCRIPT}"') == 2

    def test_tomtom_log_is_kept(self):
        smk = (_REPO_ROOT / "workflow" / "rules" / "ChIPseq.smk").read_text()
        rule = smk[smk.index("rule compare_motifs_to_jaspar:"):]
        rule = rule[:rule.index("\nrule ")]
        assert 'temp(return_log_chip("{env}","{peak_file}", "tomtom"' not in rule
        assert '"logs", "tomtom__{peak_file}.log")' in rule
        assert "rm -rf {params.motifs}/tomtom" in rule
        # a MOTIF line, not a non-empty file: meme-chip can leave a bare header
        assert "grep -q '^MOTIF' {params.motifs}/meme/combined.meme" in rule
