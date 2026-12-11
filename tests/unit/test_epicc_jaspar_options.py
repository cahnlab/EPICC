"""epicc --jaspar-db / --[no-]jaspar-pin-release: parsing, and how they reach
the config (genomes.<GENOME>.jaspar_db and jaspar_pin_release through the
merged options file, so each genome's other keys stay)."""

import argparse
import importlib.util
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest
import yaml

_EPICC_SRC = Path(__file__).resolve().parents[2] / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_jaspar", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_jaspar", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_jaspar", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def _parse(*argv):
    p = argparse.ArgumentParser()
    epicc.add_jaspar_options(p)
    return p.parse_args(list(argv))


def _merged(tmp_path, monkeypatch, *argv):
    opts = tmp_path / "opts.yaml"
    opts.write_text(yaml.safe_dump({
        "jaspar_pin_release": True,
        "genomes": {"ColCEN": {"genus": "Arabidopsis", "jaspar_db": "auto"},
                    "hg38": {"genus": "Homo"}}}))
    monkeypatch.chdir(tmp_path)
    args = _parse(*argv)
    args.options = str(opts)
    args.te_file = None
    return yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())


class TestParse:
    def test_unset_by_default(self):
        args = _parse()
        assert args.jaspar_db is None and args.jaspar_pin_release is None

    def test_group_for_every_genome(self):
        assert _parse("--jaspar-db", "plants").jaspar_db == {"*": "plants"}

    def test_underscore_alias(self):
        assert _parse("--jaspar_db", "fungi").jaspar_db == {"*": "fungi"}

    def test_local_path_made_absolute(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        got = _parse("--jaspar-db", "m.meme").jaspar_db
        assert got == {"*": str(tmp_path / "m.meme")}

    def test_per_genome(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        got = _parse("--jaspar-db", "ColCEN=plants,hg38=v.meme").jaspar_db
        assert got == {"ColCEN": "plants", "hg38": str(tmp_path / "v.meme")}

    def test_url_left_alone(self):
        u = "https://jaspar.elixir.no/x/m.txt?a=1"
        assert _parse("--jaspar-db", u).jaspar_db == {"*": u}

    @pytest.mark.parametrize("bad", ["plant", "A=plants,B", "A=plants,A=fungi"])
    def test_malformed(self, bad):
        with pytest.raises(SystemExit):
            _parse("--jaspar-db", bad)

    def test_pin_flags(self):
        assert _parse("--no-jaspar-pin-release").jaspar_pin_release is False
        assert _parse("--jaspar-pin-release").jaspar_pin_release is True


class TestReachesTheConfig:
    def test_one_value_sets_every_genome(self, tmp_path, monkeypatch):
        merged = _merged(tmp_path, monkeypatch, "--jaspar-db", "vertebrates")
        assert merged["genomes"]["ColCEN"] == {"genus": "Arabidopsis", "jaspar_db": "vertebrates"}
        assert merged["genomes"]["hg38"] == {"genus": "Homo", "jaspar_db": "vertebrates"}

    def test_per_genome_leaves_the_others(self, tmp_path, monkeypatch):
        merged = _merged(tmp_path, monkeypatch, "--jaspar-db", "hg38=vertebrates")
        assert merged["genomes"]["ColCEN"]["jaspar_db"] == "auto"
        assert merged["genomes"]["hg38"]["jaspar_db"] == "vertebrates"

    def test_shipped_genomes_are_covered(self, tmp_path, monkeypatch):
        # The Snakefile merges the options file over the shipped one, so its
        # ColCEN entry counts even when the user's file doesn't define it.
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({"genomes": {"hg38": {"genus": "Homo"}}}))
        monkeypatch.chdir(tmp_path)
        for argv, want in ((("--jaspar-db", "fungi"), {"hg38", "ColCEN"}),
                           (("--jaspar-db", "ColCEN=fungi"), {"ColCEN"})):
            args = _parse(*argv)
            args.options = str(opts)
            args.te_file = None
            merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
            assert {g for g, e in merged["genomes"].items() if e.get("jaspar_db")} == want

    def test_url_query_with_key_value_pairs(self, tmp_path, monkeypatch):
        # ',b=2' after a URL names no configured genome: it is the URL's own.
        u = "https://x.org/m.meme?a=1,b=2"
        merged = _merged(tmp_path, monkeypatch, "--jaspar-db", f"hg38={u},ColCEN=plants")
        assert merged["genomes"]["hg38"]["jaspar_db"] == u
        assert merged["genomes"]["ColCEN"]["jaspar_db"] == "plants"

    def test_per_genome_path_is_absolute_from_the_shell(self, tmp_path, monkeypatch):
        merged = _merged(tmp_path, monkeypatch, "--jaspar-db", "hg38=v.meme")
        assert merged["genomes"]["hg38"]["jaspar_db"] == str(tmp_path / "v.meme")

    def test_misspelt_genome_after_url_is_reported(self, tmp_path, monkeypatch):
        with pytest.raises(SystemExit, match="mm1O"):
            _merged(tmp_path, monkeypatch, "--jaspar-db",
                    "hg38=https://x.org/m.meme,mm1O=vertebrates")

    def test_unknown_genome(self, tmp_path, monkeypatch):
        with pytest.raises(SystemExit, match="mm10"):
            _merged(tmp_path, monkeypatch, "--jaspar-db", "mm10=vertebrates")

    def test_unpin(self, tmp_path, monkeypatch):
        merged = _merged(tmp_path, monkeypatch, "--no-jaspar-pin-release")
        assert merged["jaspar_pin_release"] is False

    @pytest.mark.parametrize("parser", ["p_run", "p_val", "p_out"])
    def test_run_validate_and_output_take_them(self, parser):
        assert f"add_jaspar_options({parser})" in _EPICC_SRC.read_text()


class TestValidateChecksOnlyMotifGenomes:
    """epicc validate checks a genome's JASPAR file only when motifs are on
    and the genome has a sample with narrow peaks to run them on."""

    HEADER = "Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\tPeak_type\tComments\n"

    def _sheet(self, tmp_path, rows):
        sheet = tmp_path / "samples.tsv"
        sheet.write_text(self.HEADER + "".join("\t".join(r) + "\n" for r in rows))
        return sheet

    def test_narrow_pulldown_with_control(self, tmp_path):
        sheet = self._sheet(tmp_path, [
            ["ChIP", "A,B", "g:WT", "rep1", "x.fq", "SE", "TF1", "WT_ChIP_Input_rep1", "narrow", ""],
            ["ChIP", "C", "g:WT", "rep1", "x.fq", "SE", "H3K9me2", "WT_ChIP_Input_rep1", "broad", ""],
            ["CUT_RUN", "D", "g:WT", "rep1", "x.fq", "SE", "TF1", "", "narrow", ""],
            ["#ChIP", "E", "g:WT", "rep1", "x.fq", "SE", "TF1", "WT_ChIP_Input_rep1", "narrow", ""],
            ["RNAseq", "F", "g:WT", "rep1", "x.fq", "SE", "", "", "", ""],
        ])
        assert epicc._motif_genomes(sheet, atac_narrow=True) == {"A", "B"}

    def test_atac_follows_its_peak_type(self, tmp_path):
        sheet = self._sheet(tmp_path, [["ATAC", "A", "g:WT", "rep1", "x.fq", "PE", "", "", "", ""]])
        assert epicc._motif_genomes(sheet, atac_narrow=True) == {"A"}
        assert epicc._motif_genomes(sheet, atac_narrow=False) == set()

    def test_shipped_atac_peak_type(self):
        assert epicc._shipped_option("atac_callpeaks", "peaktype") == "narrow"
        assert epicc._shipped_option("no_such_key", "x") is None

    def test_check_is_gated(self):
        src = _EPICC_SRC.read_text()
        # the switch as the Snakefile reads it (motif_switches); motifs_allreps
        # does nothing without motifs
        assert '.motif_switches(switches)[0]' in src
        assert '    if motifs_on:\n        atac_cfg' in src
        assert 'if gname in motif_genomes and (is_url(jdb)' in src


class TestOutputChecksTheMotifDatabase:
    """epicc output --plot-type motifs (motif_target_file's only route) checks
    a JASPAR file or URL the genome names, as validate does for a run."""

    def _opts(self, tmp_path, value):
        opts = tmp_path / "opts.yaml"
        entry = {"genus": "Homo"} if value is None else {"genus": "Homo", "jaspar_db": value}
        opts.write_text(yaml.safe_dump({"genomes": {"hg38": entry}}))
        return opts

    @pytest.mark.parametrize("value", [None, "auto", "vertebrates", "all"])
    def test_downloaded_databases_are_not_checked(self, tmp_path, monkeypatch, value):
        monkeypatch.setattr(epicc, "url_resolves", lambda *a, **k: pytest.fail("no lookup"))
        assert epicc._jaspar_db_problem(self._opts(tmp_path, value), "hg38") is None

    def test_missing_file(self, tmp_path):
        missing = str(tmp_path / "gone.meme")
        problem = epicc._jaspar_db_problem(self._opts(tmp_path, missing), "hg38")
        assert problem == f"genomes.hg38.jaspar_db: JASPAR database not found: {missing}"

    def test_existing_file(self, tmp_path):
        meme = tmp_path / "m.meme"
        meme.write_text("MEME version 4\n\nMOTIF a\n")
        assert epicc._jaspar_db_problem(self._opts(tmp_path, str(meme)), "hg38") is None

    def test_repo_relative_file_is_found(self, tmp_path, monkeypatch):
        # the pipeline resolves a relative path under the repo too
        monkeypatch.chdir(tmp_path)
        assert epicc._jaspar_db_problem(self._opts(tmp_path, "config/epicc-options.yaml"),
                                        "hg38") is None

    def test_dead_url(self, tmp_path, monkeypatch):
        monkeypatch.setattr(epicc, "url_resolves", lambda url, timeout=10: (False, "HTTP 404"))
        problem = epicc._jaspar_db_problem(self._opts(tmp_path, "https://x.org/m.meme"), "hg38")
        assert problem == "genomes.hg38.jaspar_db: URL does not resolve (HTTP 404): https://x.org/m.meme"

    def test_output_stops_before_snakemake(self, tmp_path, monkeypatch):
        bed = tmp_path / "t.bed"
        bed.write_text("chr1\t1\t100\n")
        opts = self._opts(tmp_path, str(tmp_path / "gone.meme"))
        monkeypatch.chdir(tmp_path)  # cmd_output changes directory; put it back after
        ran = []
        monkeypatch.setattr(epicc.subprocess, "run", lambda *a, **k: ran.append(a))
        args = epicc.build_parser().parse_args(
            ["output", "--plot-type", "motifs", "--input-file", str(bed),
             "--plot-label", "tgt", "--ref-genome", "hg38", "--options", str(opts)])
        with pytest.raises(SystemExit, match="JASPAR database not found"):
            epicc.cmd_output(args, [])
        assert not ran
