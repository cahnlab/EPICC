"""The Snakefile stops on options EPICC does not know, for runs started with
snakemake itself: each is named with the file, command line or profile that
gave it. (epicc checks the same first: tests/unit/test_known_options.py.)"""

import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")

REPO = Path(__file__).resolve().parents[2]
OPTIONS = REPO / "tests" / "integration" / "data" / "test_options_pombe.yaml"


def plan(tmp_path, options, *entries, flags=()):
    """snakemake -n with these --config entries."""
    return subprocess.run(
        ["snakemake", "-n", *flags, "--nolock", "--cores", "1", "--configfile", str(options),
         "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
         "sample_registration=off", *entries],
        cwd=REPO, capture_output=True, text=True, timeout=120)


def test_all_at_once_from_the_file_and_the_command_line(tmp_path):
    config = yaml.safe_load(OPTIONS.read_text())
    config["motif"] = True
    config["genomes"]["Spombe"]["te_fil"] = "a.bed"
    options = tmp_path / "mine.yaml"
    options.write_text(yaml.safe_dump(config))
    proc = plan(tmp_path, options, "plot_scales=type")
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0
    assert (f"Unknown options given in {options}: genomes.Spombe.te_fil, motif. "
            "Remove them and start a new run.") in said
    assert ("Unknown option given on the command line (--config): plot_scales. "
            "Remove it and start a new run.") in said


def test_the_config_entry_of_a_profile(tmp_path):
    """The option is the profile's, whatever its folder is called."""
    profile = tmp_path / "browser_scale.site"
    profile.mkdir()
    (profile / "config.yaml").write_text("config:\n  - browser_scale=type\n")
    proc = subprocess.run(
        ["snakemake", "-n", "--nolock", "--cores", "1", "--configfile", str(OPTIONS), "--profile", str(profile)],
        cwd=REPO, capture_output=True, text=True, timeout=120)
    assert proc.returncode != 0
    assert ("Unknown option given in the config: entry of the Snakemake profile: browser_scale. "
            "Remove it and start a new run.") in proc.stdout + proc.stderr


def test_the_short_form_of_config(tmp_path):
    for typed in (["-C", "browser_scale=type"], ["-Cbrowser_scale=type"], ["-C=browser_scale=type"]):
        proc = subprocess.run(
            ["snakemake", "-n", "--nolock", "--cores", "1", "--configfile", str(OPTIONS), *typed],
            cwd=REPO, capture_output=True, text=True, timeout=120)
        assert proc.returncode != 0
        assert ("Unknown option given on the command line (--config): browser_scale. "
                "Remove it and start a new run.") in proc.stdout + proc.stderr


def test_a_switch_turned_off_on_the_command_line_is_off(tmp_path):
    """Snakemake reads `full_analysis=false` as text; epicc writes it that way."""
    jobs = {}
    for value in ("true", "false"):
        proc = plan(tmp_path, OPTIONS, f"full_analysis={value}")
        assert proc.returncode == 0, proc.stdout + proc.stderr
        jobs[value] = proc.stdout + proc.stderr
    assert "plotting_heatmap_on_targetfile" in jobs["true"]
    assert "plotting_heatmap_on_targetfile" not in jobs["false"]
    proc = plan(tmp_path, OPTIONS, "full_analysis=maybe")
    assert proc.returncode != 0
    assert "full_analysis must be true or false; got 'maybe'" in proc.stdout + proc.stderr


@pytest.mark.parametrize("entry, message", [
    ("heatmaps_scales=types", "heatmaps_scales must be one of type, sample, default, shared, got 'types'"),
    ("plot_theme=dark", "plot_theme"),
    ("chip_mapping_strategy=Repeat",
     "chip_mapping_strategy must be one of default, repeat, repeatall, all, custom, got 'Repeat'"),
    ("dmr_thresholds={q_value: '0,01'}", "dmr_thresholds.q_value must be a number above 0 and below 1, got '0,01'"),
])
def test_values_are_checked_before_any_job_is_planned(tmp_path, entry, message):
    proc = plan(tmp_path, OPTIONS, entry)
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0 and message in said
    assert "Traceback" not in said and "Job stats" not in said


def test_every_wrong_value_is_named_at_once(tmp_path):
    config = yaml.safe_load(OPTIONS.read_text())
    config.update(chip_aligner="Chromap", keep_intermediates=["none"], pca_bs="ten")
    options = tmp_path / "mine.yaml"
    options.write_text(yaml.safe_dump(config))
    said = [line for line in plan(tmp_path, options).stderr.splitlines() if line.startswith("ERROR")]
    assert said == ["ERROR: keep_intermediates must be one value, got ['none']",
                    "ERROR: chip_aligner must be one of bowtie2, chromap, got 'Chromap'",
                    "ERROR: pca_bs must be a whole number of 1 or more, got 'ten'"]


def test_options_left_empty_and_blocks_without_their_lines(tmp_path):
    """An empty block has its shipped values; text in place of one stops the run."""
    config = yaml.safe_load(OPTIONS.read_text())
    config.update(dmr_thresholds=None, rna_tracks=None, bt2_mapping_strategy=None, full_analysis=None, output_dir=None)
    options = tmp_path / "mine.yaml"
    options.write_text(yaml.safe_dump(config))
    proc = plan(tmp_path, options)
    said = proc.stdout + proc.stderr
    assert proc.returncode == 0 and "plotting_heatmap_on_targetfile" in said, said
    config["genomes"]["other"] = None
    options.write_text(yaml.safe_dump(config))
    proc = plan(tmp_path, options, "adapter1=AGAT")
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0
    assert (f"Option without `option: value` lines in {options}: genomes.other. "
            "Add the lines or remove it, and start a new run.") in said
    assert "Option without `option: value` lines on the command line (--config): adapter1. " in said


@pytest.mark.parametrize("value", [None, "<auto>"])
def test_genome_settings_left_empty_or_auto_are_worked_out(tmp_path, value):
    """The jobs get no setting, neither the word None nor <auto>."""
    config = yaml.safe_load(OPTIONS.read_text())
    config["genomes"]["Spombe"].update(dict.fromkeys(
        ("gtf_file", "genomesize", "star_index", "structural_rna_fafile", "ncbi_taxid", "jaspar_db",
         "conversion_control_chroms"), value))
    options = tmp_path / "mine.yaml"
    options.write_text(yaml.safe_dump(config))
    proc = plan(tmp_path, options, flags=["-p"])
    said = proc.stdout + proc.stderr
    assert proc.returncode == 0, said
    for line in ('override=""', 'star_idx=""', 'gsize=""'):
        assert line in said
    assert '="None"' not in said and "<auto>" not in said


@pytest.mark.parametrize("value", [None, "<auto>"])
def test_a_genome_file_left_empty_stops_the_run(tmp_path, value):
    config = yaml.safe_load(OPTIONS.read_text())
    config["genomes"]["Spombe"].update(fasta_file=value, gff_file=value)
    options = tmp_path / "mine.yaml"
    options.write_text(yaml.safe_dump(config))
    proc = plan(tmp_path, options)
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0 and "Job stats" not in said
    for field in ("fasta_file", "gff_file"):
        assert f"Genome 'Spombe': missing required field '{field}'" in said


@pytest.mark.parametrize("text, message", [
    ("", "No header line in"), ("Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\n",
                                "No sample in")])
def test_a_sheet_without_samples(tmp_path, text, message):
    sheet = tmp_path / "s.tsv"
    sheet.write_text(text)
    proc = plan(tmp_path, OPTIONS, f"sample_file={sheet}")
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0 and f"Error: {message} {sheet}" in said and "Traceback" not in said
