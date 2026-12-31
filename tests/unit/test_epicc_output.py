"""Unit tests for the `epicc output` subcommand helpers.

The `epicc` script is a top-level executable (no .py extension), so we
load it as a module via importlib.
"""

import importlib.util
import os
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
_EPICC_SRC = _REPO_ROOT / "epicc"


def _load_epicc():
    # The `epicc` script has no .py extension, so spec_from_file_location
    # can't infer a loader on its own — pass SourceFileLoader explicitly.
    from importlib.machinery import SourceFileLoader
    loader = SourceFileLoader("epicc_cli", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


# ---------------------------------------------------------------------------
# derive_label_from_filename
# ---------------------------------------------------------------------------

class TestDeriveLabel:
    def test_simple_filename(self):
        assert epicc.derive_label_from_filename("/data/target_genes.txt") == "target_genes"

    def test_double_extension(self):
        assert epicc.derive_label_from_filename("/data/regions.bed.gz") == "regions"

    def test_no_extension(self):
        assert epicc.derive_label_from_filename("/data/notes") == "notes"

    @pytest.mark.parametrize("name,label", [
        ("2024.10.bed", "2024.10"), ("col-0.v2.bed.gz", "col-0.v2"), ("peaks.narrowPeak", "peaks"),
        ("selected.bedPeak", "selected"), ("miRNAs.gff3.GZ", "miRNAs"), ("foo.bar.baz", "foo.bar.baz"),
        (".bed", ".bed")])
    def test_only_the_extensions_go(self, name, label):
        assert epicc.derive_label_from_filename(name) == label


# ---------------------------------------------------------------------------
# Output type registry
# ---------------------------------------------------------------------------

class TestOutputRegistry:
    def test_all_documented_types_present(self):
        # The plot types `epicc output --plot-type` takes.
        expected = {
            "rnaseq-histogram", "go", "motifs", "srna-clusters",
            "heatmap", "metaplot", "browser",
        }
        assert set(epicc.OUTPUT_TYPES.keys()) == expected

    def test_target_templates_use_known_placeholders(self):
        allowed = {"output_dir", "analysis_name", "ref_genome",
                   "env", "label", "matrix"}
        import string
        for name, spec in epicc.OUTPUT_TYPES.items():
            keys = {fname for _, fname, _, _ in
                    string.Formatter().parse(spec["target"])
                    if fname}
            assert keys <= allowed, (
                f"OUTPUT_TYPES[{name!r}].target uses unknown "
                f"placeholders: {keys - allowed}"
            )


# ---------------------------------------------------------------------------
# validate_output_input
# ---------------------------------------------------------------------------

class TestValidateOutputInput:
    def test_missing_file_exits(self, tmp_path):
        missing = tmp_path / "nope.txt"
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(missing), "tsv_geneids")
        assert "not found" in str(exc.value)

    def test_empty_file_exits(self, tmp_path):
        f = tmp_path / "empty.txt"
        f.write_text("")
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(f), "tsv_geneids")
        assert "empty" in str(exc.value)

    def test_only_comments_exits(self, tmp_path):
        f = tmp_path / "comments.txt"
        f.write_text("# just a header\n# another comment\n")
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(f), "tsv_geneids")
        assert "no data rows" in str(exc.value)

    def test_tsv_geneids_passes(self, tmp_path):
        f = tmp_path / "genes.txt"
        f.write_text("GENE1\tlabelA\nGENE2\tlabelB\n")
        epicc.validate_output_input(str(f), "tsv_geneids")  # no raise

    def test_tsv_geneids_empty_first_col_exits(self, tmp_path):
        f = tmp_path / "genes.txt"
        f.write_text("\tlabelA\n")
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(f), "tsv_geneids")
        assert "first column" in str(exc.value)

    def test_bed_passes(self, tmp_path):
        f = tmp_path / "regions.bed"
        f.write_text("chrI\t100\t200\tname1\nchrI\t500\t800\tname2\n")
        epicc.validate_output_input(str(f), "bed")

    def test_bed_too_few_cols_exits(self, tmp_path):
        f = tmp_path / "bad.bed"
        f.write_text("chrI\t100\n")
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(f), "bed")
        assert "BED" in str(exc.value)

    def test_bed_with_header_line_tolerated(self, tmp_path):
        # Non-numeric coords on first line: probably a header, not an error.
        # Snakemake's has_header checkpoint handles this downstream.
        f = tmp_path / "with_header.bed"
        f.write_text("chrom\tstart\tend\tname\nchrI\t100\t200\tn1\n")
        epicc.validate_output_input(str(f), "bed")

    def test_bed_negative_start_exits(self, tmp_path):
        f = tmp_path / "neg.bed"
        f.write_text("chrI\t-1\t200\n")
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(f), "bed")
        assert "BED coordinates" in str(exc.value)

    def test_bed_end_before_start_exits(self, tmp_path):
        f = tmp_path / "rev.bed"
        f.write_text("chrI\t500\t100\n")
        with pytest.raises(SystemExit) as exc:
            epicc.validate_output_input(str(f), "bed")

    def test_loci_format_passes(self, tmp_path):
        f = tmp_path / "loci.gff3"
        f.write_text("chr1\tShortStack\tcluster\t1\t1000\t.\t+\t.\tID=c1\n")
        epicc.validate_output_input(str(f), "loci")

    def test_gzipped_input(self, tmp_path):
        import gzip
        f = tmp_path / "regions.bed.gz"
        with gzip.open(f, "wt") as fh:
            fh.write("chrI\t10\t100\tn1\n")
        epicc.validate_output_input(str(f), "bed")


# ---------------------------------------------------------------------------
# `epicc output --background` (optional GO enrichment background file)
# ---------------------------------------------------------------------------

class TestBackgroundArg:
    def test_background_parsed_for_go(self):
        parser = epicc.build_parser()
        args = parser.parse_args([
            "output", "--plot-type", "go",
            "--input-file", "genes.txt",
            "--background", "bg.txt",
        ])
        assert args.background == os.path.abspath("bg.txt")

    def test_background_defaults_to_none(self):
        parser = epicc.build_parser()
        args = parser.parse_args([
            "output", "--plot-type", "go",
            "--input-file", "genes.txt",
        ])
        assert args.background is None


# ---------------------------------------------------------------------------
# The settings of a run
# ---------------------------------------------------------------------------

def _options_of(command):
    """{destination: flags} of a subcommand."""
    parser = epicc.build_parser()
    sub = next(a for a in parser._actions if hasattr(a, "choices") and a.choices and command in a.choices)
    return {a.dest: a.option_strings for a in sub.choices[command]._actions if a.option_strings}


def test_output_takes_every_flag_that_changes_data():
    """`epicc output` reuses the files of a run only when it can be given the
    run's settings. What it leaves out picks what a run makes, or how it runs."""
    assert set(_options_of("run")) - set(_options_of("output")) == {
        "auto_unlock", "forcerun", "until", "target", "no_rerun_incomplete",
        "full_analysis", "te_analysis", "GO", "plot_heatmaps", "plot_profiles"}


def test_the_flags_reach_snakemake_once_each(tmp_path, monkeypatch):
    import types
    import yaml
    bed = tmp_path / "loci.bed"
    bed.write_text("I\t10000\t20000\tlocus1\t50\n")
    data = _REPO_ROOT / "tests" / "integration" / "data"
    args = epicc.build_parser().parse_args([
        "output", "--plot-type", "browser", "--input-file", str(bed), "--ref-genome", "Spombe", "--env", "all",
        "--samples", str(data / "test_samples_pombe.tsv"), "--options", str(data / "test_options_pombe.yaml"),
        "--cores", "1", "--output-dir", str(tmp_path / "out"), "--genome-dir", str(tmp_path / "g"),
        "--analysis-name", "leaf", "--chip-aligner", "chromap", "--chip-mapping-strategy", "all",
        "--rna-deduplicate", "all", "--methylation-contexts", "CG", "--dmr-caller", "dmrcaller",
        "--pseudorep-control", "full", "--registration", "off",
        "--dmr-q-value", "0.05", "--cut-broad-caller", "seacr", "--chip-callpeaks-params", "--keep-dup all"])
    seen = {}

    def fake_run(cmd, *a, **k):
        seen["cmd"] = cmd
        seen["options"] = yaml.safe_load(Path(cmd[cmd.index("--configfile") + 1]).read_text())
        return types.SimpleNamespace(returncode=0)

    monkeypatch.setattr(epicc.subprocess, "run", fake_run)
    monkeypatch.setattr(epicc, "_run_snakemake", lambda cmd, **kw: fake_run(cmd, **kw).returncode)
    monkeypatch.chdir(tmp_path)
    assert epicc.cmd_output(args, []) == 0
    cmd = seen["cmd"]
    pairs = [p.split("=", 1) for p in cmd[cmd.index("--config") + 1:cmd.index("--", cmd.index("--config"))]]
    keys = [k for k, _ in pairs]
    assert len(keys) == len(set(keys)), "no option twice"
    given = dict(pairs)
    assert {k: given[k] for k in ("output_dir", "chip_aligner",
                                  "chip_mapping_strategy", "rna_deduplicate", "methylation_contexts",
                                  "dmr_caller", "pseudorep_control", "sample_registration")} == {
        "output_dir": str(tmp_path / "out"),
        "chip_aligner": "chromap", "chip_mapping_strategy": "all", "rna_deduplicate": "all",
        "methylation_contexts": "[CG]", "dmr_caller": "dmrcaller", "pseudorep_control": "full",
        "sample_registration": "off"}
    # names and nested settings go through the merged options file
    assert [seen["options"][k] for k in ("analysis_name", "only_genome", "browser_target_file_label")] == [
        "leaf", "Spombe", "loci"]
    assert seen["options"]["dmr_thresholds"]["q_value"] == 0.05
    assert seen["options"]["cut_callpeaks"]["broad_caller"] == "seacr"
    assert seen["options"]["chip_callpeaks"]["params"] == "--keep-dup all"


# ---------------------------------------------------------------------------
# The label of a target, and an input file that isn't text
# ---------------------------------------------------------------------------

class TestLabelAndInput:
    def _run(self, tmp_path, monkeypatch, name, *extra, content=b"I\t10000\t20000\tlocus1\t50\n"):
        target = tmp_path / name
        target.write_bytes(content)
        data = _REPO_ROOT / "tests" / "integration" / "data"
        args = epicc.build_parser().parse_args([
            "output", "--plot-type", "browser", "--input-file", str(target), "--ref-genome", "Spombe",
            "--env", "all", "--samples", str(data / "test_samples_pombe.tsv"),
            "--options", str(data / "test_options_pombe.yaml"), "--cores", "1", *extra])
        calls = []

        class Done:
            returncode = 0

        monkeypatch.setattr(epicc.subprocess, "run", lambda cmd, *a, **k: calls.append(cmd) or Done())
        monkeypatch.setattr(epicc, "_run_snakemake", lambda cmd, **k: calls.append(cmd) or 0)
        monkeypatch.chdir(tmp_path)
        assert epicc.cmd_output(args, []) == 0
        return calls[-1][-1].rsplit("/", 1)[-1].split("__")[0]

    @pytest.mark.parametrize("name,label", [
        ("loci.bed", "loci"), ("my loci (2).bed", "my_loci_2"), ("a__b.bed", "a_b"), ("_x.bed", "x")])
    def test_default_label_fits_in_a_file_name(self, tmp_path, monkeypatch, name, label):
        assert self._run(tmp_path, monkeypatch, name) == f"Browser_{label}"

    @pytest.mark.parametrize("label", ["my loci", "a/b", "a__b", "-x", "all_genes"])
    def test_a_label_that_does_not_fit_is_refused(self, tmp_path, monkeypatch, label):
        with pytest.raises(SystemExit) as e:
            self._run(tmp_path, monkeypatch, "loci.bed", f"--plot-label={label}")
        assert str(e.value).startswith(f"Error: --plot-label {label!r} ")

    def test_a_file_named_as_an_epicc_target_needs_a_label(self, tmp_path, monkeypatch):
        with pytest.raises(SystemExit, match="'all_genes', from the input file's name.*with --plot-label"):
            self._run(tmp_path, monkeypatch, "all_genes.bed")
        assert self._run(tmp_path, monkeypatch, "all_genes.bed", "--plot-label", "mine") == "Browser_mine"

    def test_a_gene_list_named_as_the_go_files_of_the_degs(self, tmp_path, monkeypatch):
        """Refused for the plots of a gene list, whose GO files these are; a
        region file may be called so."""
        assert self._run(tmp_path, monkeypatch, "UP_in_WT.bed") == "Browser_UP_in_WT"
        for plot in ("go", "rnaseq-histogram"):
            with pytest.raises(SystemExit, match="'UP_in_WT', from the input file's name.*UP_in_.*with --plot-label"):
                self._run(tmp_path, monkeypatch, "UP_in_WT.txt", "--plot-type", plot, content=b"SPAC1\n")

    @pytest.mark.parametrize("name,content", [
        ("regions.xlsx", b"PK\x03\x04\xff\xfe\x00"), ("r.bed.gz", b"not gzip"), ("cut.bed.gz", b"\x1f\x8b\x08\x00")])
    def test_a_file_that_is_no_text_is_named(self, tmp_path, monkeypatch, name, content):
        with pytest.raises(SystemExit) as e:
            self._run(tmp_path, monkeypatch, name, content=content)
        assert str(e.value).startswith(f"Error: cannot read {tmp_path / name} as text: ")
