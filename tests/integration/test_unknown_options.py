"""The Snakefile stops on options EPICC does not know, for runs started with
snakemake itself: each is named with the file, command line or profile that
gave it. (epicc checks the same first: tests/unit/test_known_options.py.)"""

import subprocess
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
OPTIONS = REPO / "tests" / "integration" / "data" / "test_options_pombe.yaml"


def plan(tmp_path, options, *entries):
    """snakemake -n with these --config entries."""
    return subprocess.run(
        ["snakemake", "-n", "--nolock", "--cores", "1", "--configfile", str(options),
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
])
def test_values_are_checked_before_any_job_is_planned(tmp_path, entry, message):
    proc = plan(tmp_path, OPTIONS, entry)
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0 and message in said
    assert "Traceback" not in said and "Job stats" not in said
