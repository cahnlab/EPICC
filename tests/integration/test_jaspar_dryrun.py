"""JASPAR databases in the plan: one per genome, downloads shared per group.

Plans the motif analysis of the ChIP test sheet with every row mapped to two
genomes, and reads back which database each tomtom job takes and which jobs
make it: a group is downloaded once into {genome_dir}/JASPAR/ however many
genomes ask for it, auto goes through the resolve_jaspar_group checkpoint of
its own genome only, and meme-chip never depends on the database.
"""

import os
import subprocess

import pytest

from tests.integration.test_per_sample_rules import (
    G1, G2, _by_rule, _jobs, _multi_genome_setup,
)

pytestmark = pytest.mark.integration

ANALYSIS = "ChIP_narrow__WT__H3K4me3__{g}"


def _plan(repo_root, options_file, *targets):
    """Planned jobs, checkpoints included (printed as 'checkpoint NAME:')."""
    cmd = ["snakemake", "--dry-run", "--printshellcmds", "--nolock",
           "--configfile", str(options_file), "--cores", "1", "--", *targets]
    result = subprocess.run(cmd, cwd=str(repo_root), capture_output=True,
                            text=True, timeout=300)
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
    return _jobs(result.stdout.replace("\ncheckpoint ", "\nrule "))


def _targets(results):
    return [f"{results}/ChIP/chkpts/motifs__selected_peaks__{ANALYSIS.format(g=g)}.done"
            for g in (G1, G2)]


def _setup(tmp_path, db1, db2, **options):
    opts, results = _multi_genome_setup(tmp_path, "ChIP", motifs=True, **options)
    import yaml
    cfg = yaml.safe_load(opts.read_text())
    for g, db in ((G1, db1), (G2, db2)):
        if db is not None:
            cfg["genomes"][g]["jaspar_db"] = db
    opts.write_text(yaml.safe_dump(cfg))
    return opts, results


def _tomtom_db(jobs):
    """{genome: database path} of the tomtom jobs."""
    out = {}
    for j in _by_rule(jobs, "compare_motifs_to_jaspar"):
        genome = next(g for g in (G2, G1) if j["output"][0].endswith(f"__{g}.done"))
        (db,) = [p for p in j["input"] if "meme_chip__" not in p]
        out[genome] = db
    return out


@pytest.fixture(autouse=True)
def _need_snakemake(snakemake_available):
    if not snakemake_available:
        pytest.skip("Snakemake not installed")


class TestPerGenomeDatabase:
    def test_one_download_for_two_genomes_of_one_group(self, repo_root, tmp_path):
        opts, results = _setup(tmp_path, "plants", "plants")
        jobs = _plan(repo_root, opts, *_targets(results))
        dbs = _tomtom_db(jobs)
        name = "JASPAR2026_CORE_plants_non-redundant_pfms_meme.txt"
        assert {os.path.basename(p) for p in dbs.values()} == {name}
        assert all(p.endswith(f"/genomes/JASPAR/{name}") for p in dbs.values())
        (dl,) = _by_rule(jobs, "download_jaspar_group")
        assert f"data/2026/CORE/{name}" in dl["shell"]

    def test_two_groups_two_downloads(self, repo_root, tmp_path):
        opts, results = _setup(tmp_path, "plants", "fungi")
        jobs = _plan(repo_root, opts, *_targets(results))
        dbs = _tomtom_db(jobs)
        assert "_plants_" in dbs[G1] and "_fungi_" in dbs[G2]
        assert len(_by_rule(jobs, "download_jaspar_group")) == 2

    def test_auto_runs_the_checkpoint_for_its_genome_only(self, repo_root, tmp_path):
        opts, results = _setup(tmp_path, None, "vertebrates")
        jobs = _plan(repo_root, opts, *_targets(results))
        (cp,) = _by_rule(jobs, "resolve_jaspar_group")
        assert cp["output"] == [f"{tmp_path}/genomes/{G1}/jaspar_group.json"]
        # Until the checkpoint has run, the database is unknown.
        db = _tomtom_db(jobs)[G1]
        assert db == "<TBD>" or db.endswith(f"/{G1}/jaspar_group.json")
        assert "_vertebrates_" in _tomtom_db(jobs)[G2]

    def test_url_and_path(self, repo_root, tmp_path):
        meme = tmp_path / "own.meme"
        meme.write_text("MEME version 4\n\nMOTIF M1\n")
        url = "https://example.org/motifs/m.meme"
        opts, results = _setup(tmp_path, url, str(meme))
        jobs = _plan(repo_root, opts, *_targets(results))
        dbs = _tomtom_db(jobs)
        assert os.path.basename(dbs[G1]).startswith("url_")
        assert dbs[G2] == str(meme)
        (dl,) = _by_rule(jobs, "download_jaspar_url")
        assert url in dl["shell"]
        assert not _by_rule(jobs, "download_jaspar_group")

    def test_meme_chip_does_not_read_the_database(self, repo_root, tmp_path):
        opts, results = _setup(tmp_path, "plants", "fungi")
        jobs = _plan(repo_root, opts, *_targets(results))
        for j in _by_rule(jobs, "find_motifs_in_file"):
            assert not any("JASPAR" in p for p in j["input"])
            assert "tomtom -oc" not in j["shell"]


class TestTopLevelKeyIsRefused:
    def test_run_stops_naming_the_genome_key(self, repo_root, tmp_path):
        opts, results = _setup(tmp_path, None, "fungi", jaspar_db="insects")
        cmd = ["snakemake", "--dry-run", "--nolock", "--configfile", str(opts),
               "--cores", "1", "--", *_targets(results)]
        result = subprocess.run(cmd, cwd=str(repo_root), capture_output=True,
                                text=True, timeout=300)
        assert result.returncode != 0
        out = result.stdout + result.stderr
        assert "The top-level jaspar_db is gone" in out
        assert 'jaspar_db: "insects"' in out
