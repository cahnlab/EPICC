"""MAnorm differential peaks (#123): reads counted for paired-end and mixed
pairs, and a summary table per data type.

MAnorm skips every paired read unless --pe is given, and --pe covers both
read files. The shipped ATAC_pe params had no --pe, so paired-end ATAC pairs
counted no reads (every M and A value 0); a PE/SE pair (either env) lost its
PE sample's reads the same way.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflow" / "rules" / "ChIPseq.smk"
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from diffpeaks_summary import COLUMNS, pair_summary, write_summary  # noqa: E402


def _rule(name):
    text = SMK.read_text()
    block = text[text.index(f"rule {name}:"):]
    return block[:block.index("\nrule ", 1)]


# --- the summary --------------------------------------------------------------

def _pair_dir(tmp_path, s1, s2, n_up, n_down, n_unb, cutoff="1.0"):
    d = tmp_path / f"{s1}_vs_{s2}"
    (d / "output_filters").mkdir(parents=True)
    ma = d / f"{s1}_vs_{s2}_all_MAvalues.xls"
    ma.write_text("chr\tstart\tend\n" + "Chr1\t1\t2\n" * (n_up + n_down + n_unb))
    for name, n in ((f"M_above_{cutoff}_biased_peaks", n_up),
                    (f"M_below_-{cutoff}_biased_peaks", n_down), ("unbiased_peaks", n_unb)):
        (d / "output_filters" / f"{s1}_vs_{s2}_{name}.bed").write_text("Chr1\t1\t2\n" * n)
    return ma


class TestSummary:
    def test_counts(self, tmp_path):
        ma = _pair_dir(tmp_path, "A", "B", 3, 5, 40)
        row = pair_summary("A", "B", str(ma))
        assert (row["Higher_in_sample1"], row["Higher_in_sample2"], row["Unbiased"],
                row["Total_peaks"], row["Status"]) == (3, 5, 40, 48, "ok")

    def test_skipped_pair_keeps_its_reason(self, tmp_path):
        d = tmp_path / "A_vs_B"
        d.mkdir()
        ma = d / "A_vs_B_all_MAvalues.xls"
        ma.write_text("# MAnorm skipped: insufficient peaks (A=1, B=0)\n")
        row = pair_summary("A", "B", str(ma))
        assert row["Status"] == "MAnorm skipped: insufficient peaks (A=1, B=0)"
        assert row["Higher_in_sample1"] == "NA"

    def test_missing_filters(self, tmp_path):
        d = tmp_path / "A_vs_B"
        d.mkdir()
        (d / "A_vs_B_all_MAvalues.xls").write_text("chr\tstart\n")
        row = pair_summary("A", "B", str(d / "A_vs_B_all_MAvalues.xls"))
        assert row["Status"].startswith("no MAnorm output_filters")

    def test_newest_cutoff_files_win(self, tmp_path):
        ma = _pair_dir(tmp_path, "A", "B", 9, 9, 9, cutoff="0.5")
        old = list((tmp_path / "A_vs_B" / "output_filters").glob("*"))
        past = time.time() - 3600
        for f in old:
            os.utime(f, (past, past))
        filters = tmp_path / "A_vs_B" / "output_filters"
        (filters / "A_vs_B_M_above_1.0_biased_peaks.bed").write_text("x\n")
        (filters / "A_vs_B_M_below_-1.0_biased_peaks.bed").write_text("x\nx\n")
        row = pair_summary("A", "B", str(ma))
        assert (row["Higher_in_sample1"], row["Higher_in_sample2"], row["Unbiased"]) == (1, 2, 9)

    def test_table(self, tmp_path):
        a = _pair_dir(tmp_path, "A", "B", 1, 2, 3)
        c = _pair_dir(tmp_path, "A", "C", 0, 0, 7)
        out = tmp_path / "summary.txt"
        write_summary([("A", "B", str(a)), ("A", "C", str(c))], str(out))
        lines = out.read_text().splitlines()
        assert lines[0].split("\t") == list(COLUMNS)
        assert lines[1].split("\t")[:6] == ["A", "B", "1", "2", "3", "6"]
        assert lines[2].split("\t")[:6] == ["A", "C", "0", "0", "7", "7"]


# --- wiring -------------------------------------------------------------------

def test_summary_is_a_target_for_chip_and_atac():
    chip = SMK.read_text()
    atac = (REPO / "workflow" / "rules" / "ATACseq.smk").read_text()
    assert 'peak_files += diffpeak_targets("ChIP", ref_genome)' in chip
    assert 'peak_files += diffpeak_targets("ATAC", ref_genome)' in atac
    block = _rule("summarize_diff_peaks")
    assert "reports/summary_diffpeaks__{{analysis_name}}__{{ref_genome}}.txt" in block
    assert "write_summary(" in block


def test_shipped_atac_pe_params_count_paired_reads():
    cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
    assert "--pe" in cfg["diffpeaks_params"]["ATAC_pe"].split()
    assert "--pe" in cfg["diffpeaks_params"]["chip_pe"].split()


def _layout_snippet():
    """The rule's argument handling, as bash, with the Snakemake braces undone."""
    block = _rule("perform_pairwise_diff_peaks")
    start = block.index('            diffargs="{params.diffpeaks}"')
    end = block.index('            if [[ "{params.layout}" == "mixed" ]]; then')
    return block[start:end].replace("{{", "{").replace("}}", "}")


@pytest.mark.parametrize("layout,params,want", [
    ("pe", "-w 1000 --s1 75 --s2 75", "-w 1000 --s1 75 --s2 75 --pe"),   # old ATAC_pe value
    ("pe", "-w 2000 --pe", "-w 2000 --pe"),
    ("pe", "-w 2000 --paired-end", "-w 2000 --paired-end"),
    ("se", "-w 1000 --s1 75 --s2 75", "-w 1000 --s1 75 --s2 75"),
    ("mixed", "-w 1000 --pe", "-w 1000"),
])
def test_layout_args(layout, params, want):
    script = (_layout_snippet()
              .replace("{params.diffpeaks}", params)
              .replace("{params.layout}", layout)
              .replace("{input.read_file1}", "r1.bam").replace("{input.read_file2}", "r2.bam")
              + '\nprintf "%s" "$diffargs"\n')
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=True).stdout
    assert out.split() == want.split()


def test_mixed_pairs_read_first_mates_as_bed():
    block = _rule("perform_pairwise_diff_peaks")
    assert 'mate=""; [[ "$lay" == "PE" ]] && mate="-f 64"' in block
    assert "samtools view -u -F 0x904 $mate" in block and "bedtools bamtobed" in block
    assert '--rf "$rf"' in block and '--r1 "$r1"' in block


def test_resolver_reports_layouts():
    text = SMK.read_text()
    fn = text[text.index("def define_input_manorm"):]
    fn = fn[:fn.index("\ndef ", 1)]
    assert re.search(r'string == "layout"', fn)
    assert 'return "pe"' in fn and '"mixed"' in fn


# --- MAnorm itself, where its env exists ---------------------------------------

def _manorm_env():
    conda = REPO / ".snakemake" / "conda"
    if not conda.is_dir():
        return None
    for p in sorted(conda.iterdir()):
        if (p / "bin" / "manorm").exists() and (p / "bin" / "python").exists():
            return p
    return None


ENV = _manorm_env()


@pytest.mark.skipif(ENV is None, reason="no conda env with MAnorm")
def test_manorm_counts_paired_reads_only_with_pe(tmp_path):
    sim = tmp_path / "sim.py"
    sim.write_text(r'''
import pysam, random, sys
out = sys.argv[1]; rnd = random.Random(3)
peaks = [(10000 + i * 12000, 10400 + i * 12000) for i in range(20)]
def bam(name, boost):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "Chr1", "LN": 300000}]}
    recs = []
    for pi, (s, e) in enumerate(peaks):
        for k in range([40, 90, 150, 220][pi % 4] * (4 if boost and pi % 10 == 3 else 1)):
            frag = rnd.randint(80, 300); st = rnd.randint(s - 100, e - 50)
            for m, pos, rev in ((1, st, False), (2, st + frag - 50, True)):
                a = pysam.AlignedSegment(); a.query_name = f"{name}{pi}_{k}"; a.query_sequence = "A" * 50
                a.reference_id = 0; a.reference_start = pos; a.cigarstring = "50M"; a.mapping_quality = 40
                a.query_qualities = pysam.qualitystring_to_array("I" * 50)
                a.flag = 1 | 2 | (64 if m == 1 else 128) | (16 if rev else 32)
                a.next_reference_id = 0; a.next_reference_start = st + frag - 50 if m == 1 else st
                a.template_length = frag if m == 1 else -frag
                recs.append(a)
    recs.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(f"{out}/{name}.bam", "wb", header=hdr) as f:
        for r in recs: f.write(r)
bam("A", False); bam("B", True)
for n, extra in (("A", 250000), ("B", 260000)):
    with open(f"{out}/{n}.narrowPeak", "w") as f:
        for i, (s, e) in enumerate(peaks + [(extra, extra + 400)]):
            f.write(f"Chr1\t{s}\t{e}\tp{i}\t100\t.\t10\t5\t3\t200\n")
''')
    subprocess.run([str(ENV / "bin" / "python"), str(sim), str(tmp_path)], check=True)

    def run(args, out):
        proc = subprocess.run([str(ENV / "bin" / "manorm"), "--p1", "A.narrowPeak", "--p2", "B.narrowPeak",
                               "--r1", "A.bam", "--r2", "B.bam", "--n1", "A", "--n2", "B", "-o", out,
                               "--rf", "bam", "--pf", "narrowpeak", *args.split()],
                              cwd=tmp_path, capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr[-2000:]
        rows = [l.split("\t") for l in (tmp_path / out / "A_vs_B_all_MAvalues.xls").read_text().splitlines()[1:]]
        # common peaks only: the simulation puts reads at the shared peaks
        return [(float(r[4]), float(r[5])) for r in rows if r[7] != "A_unique" and r[7] != "B_unique"]

    old = run("-w 1000 --s1 75 --s2 75", "old")
    assert all(m == 0 and a == 0 for m, a in old)               # #123: no read counted
    new = run("-w 1000 --pe", "new")
    assert all(a > 0 for _, a in new)
    assert sum(1 for m, _ in new if m < -0.8) == 2              # the two peaks 4x higher in B
