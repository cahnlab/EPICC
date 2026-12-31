"""The memory asked for by the steps that grow with the genome
(genome_memory.py): enough for a large one, and Bismark runs no more instances
than its memory has room for."""

import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "scripts" / "genome_memory.py"
sys.path.insert(0, str(SCRIPT.parent))

import genome_memory as gm  # noqa: E402

RULES = {"make_STAR_indices": "RNAseq.smk", "align_rna": "sample_tree.smk", "align_bismark": "sample_tree.smk",
         "cache_mc_replicate_for_context": "mC.smk", "calibrate_dmr_min_diff": "mC.smk",
         "call_DMRs_for_pair_context": "mC.smk", "make_bt2_indices": "ChIPseq.smk", "make_chromap_index": "ChIPseq.smk",
         "make_bismark_indices": "mC.smk", "make_bowtie1_indices": "smallRNA.smk",
         "make_bowtie1_indices_large": "smallRNA.smk", "align_chip": "sample_tree.smk", "map_srna": "sample_tree.smk",
         "prepare_modbam": "sample_tree.smk"}


@pytest.fixture
def genome(tmp_path):
    def make(megabases):
        path = tmp_path / f"{megabases}.fa"
        with open(path, "wb") as fh:
            fh.truncate(int(megabases * 1e6))     # sparse: takes no disk
        return str(path)
    return make


def test_large_genomes_get_what_was_measured(genome):
    human, maize = genome(3100), genome(2200)
    assert gm.star_index_mem_mb(human) >= 38000 and gm.star_align_mem_mb(human) >= 38000
    # 16 bowtie2 processes with 1.4 bytes per base
    assert gm.bismark_mem_mb(maize, 8, "") > 16 * 1.4 * 2200
    # four replicates, ~0.7 billion CHH cytosines at 160 bytes
    assert gm.dmr_mem_mb(maize, "CHH", 4) > 112000
    assert gm.dmr_mem_mb(maize, "CHH", 6) > gm.dmr_mem_mb(maize, "CHH", 4) > gm.dmr_mem_mb(maize, "CG", 4)
    assert gm.cx_cache_mem_mb(maize, "CHH") > 80000


@pytest.mark.parametrize("step, bytes_per_base", [
    ("bowtie2-build", 6.2), ("bismark-build", 12.4), ("bowtie-build", 4.6), ("chromap-build", 12), ("mm2plus", 11),
    ("bowtie2", 2.3), ("shortstack", 1.7), ("chromap", 12)])
def test_index_steps_grow_with_the_genome(genome, step, bytes_per_base):
    assert gm.step_mem_mb(step, genome(14500)) > 14500 * bytes_per_base
    assert gm.step_mem_mb(step, genome(12)) == gm.STEPS[step][2]


def test_small_or_missing_genomes_ask_for_the_least(genome, tmp_path):
    for fasta in (genome(12), str(tmp_path / "none.fa")):
        assert gm.star_index_mem_mb(fasta) == 16000 and gm.star_align_mem_mb(fasta) == 32000
        assert gm.bismark_mem_mb(fasta, 8, "") == 32000
        assert gm.cx_cache_mem_mb(fasta, "CHH") == gm.dmr_mem_mb(fasta, "CHH", 4) == 8000
        assert gm.dmr_mem_mb(fasta, "CHH", 4, "dmrcaller") == 64000


def test_a_retry_asks_for_more(genome):
    assert gm.bismark_mem_mb(genome(2200), 8, "", 2) == 2 * gm.bismark_mem_mb(genome(2200), 8, "")


@pytest.mark.parametrize("options", ["", "--non_directional -N 1"])
@pytest.mark.parametrize("megabases", [132, 2200, 3100])
def test_bismark_instances_fit_the_memory(genome, options, megabases):
    fasta = genome(megabases)
    assert gm.bismark_instances(fasta, gm.bismark_mem_mb(fasta, 8, options), 8, options) == 8
    few = gm.bismark_instances(fasta, 32000, 8, options)
    assert 1 <= few <= 8 and (few == 1 or gm.BASE_MB + megabases + few * gm._instance_mb(megabases * 1e6, options) <= 32000)
    assert gm.bismark_instances(fasta, 1000, 8, options) == 1


def test_the_command_says_when_it_runs_fewer(genome):
    proc = subprocess.run([sys.executable, str(SCRIPT), "bismark-instances", genome(2200), "32000", "8", "-N", "1"],
                          capture_output=True, text=True)
    assert proc.returncode == 0 and proc.stdout == "4\n" and "Running 4 of 8" in proc.stderr


@pytest.mark.parametrize("rule", RULES)
def test_the_profile_leaves_the_memory_to_the_rule(rule):
    text = (REPO / "workflow" / "rules" / RULES[rule]).read_text()
    block = re.split(r"\n *rule \w+:", text[text.index(f"rule {rule}:") + 5:])[0]
    assert re.search(r"mem_mb = lambda wildcards.*_mem_mb\(", block)
    entry = yaml.safe_load((REPO / "profiles" / "default" / "config.yaml").read_text())["set-resources"][rule]
    assert set(entry) == {"runtime"}
