"""The mC stats files and their conversion-control chromosomes.

`workflow/scripts/mc_stats.awk` writes the per-sample stats of
`make_mc_stats_pe/_se` (bisulfite) and `make_mc_stats_dmc`. Its
False_positive_rate is the methylation of the chromosomes
`genomes.<G>.conversion_control_chroms` lists (`config_validation.
conversion_controls`), which were hard-coded to Pt/ChrC/chrC before. The
script runs here on synthetic CX reports with every awk on PATH, and its
other columns are compared with the inline awk the rules ran before.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from config_validation import (  # noqa: E402
    CONVERSION_CONTROL_DEFAULT, conversion_controls, false_positive_method)

AWK_SCRIPT = REPO / "workflow" / "scripts" / "mc_stats.awk"
MC_RULES = REPO / "workflow" / "rules" / "mC.smk"

AWKS = [a for a in ("awk", "mawk", "gawk") if shutil.which(a)]

# The bisulfite stats awk of MC_STATS_SHELL before the key, frozen
# (shell-unescaped), to check the other columns did not change.
OLD_BISULFITE = (
    '{a+=1; b=$4+$5; i+=b; if ($1 == "Pt" || $1 == "ChrC" || $1 == "chrC") {m+=$4; n+=b;}; '
    'if (b>0) {c+=1; d+=b;}; if (b>2) e+=1} END {if (n>0) {o=m/n*100;} else o="NA"; '
    'print l,t,s,r,g,x,y" ("y/x*100"%)",z" ("z/x*100"%)",u" ("u/x*100"%)",'
    'c/a*100,e/a*100,i/a,d/c,o}')

# The dmC coverage awk of make_mc_stats_dmc before the key, frozen.
OLD_DMC_COVERAGE = (
    'BEGIN {total_cov=0; n_sites=0; n_sites_3x=0} '
    '$6 == "CG" {cov = $4 + $5; total_cov += cov; n_sites += 1; if (cov >= 3) n_sites_3x += 1;} '
    'END {if (n_sites > 0) {pct_cov = n_sites / gs * 100; pct_cov_3x = n_sites_3x / gs * 100; '
    'avg_cov_all = total_cov / gs; avg_cov_covered = total_cov / n_sites;} '
    'else {pct_cov = 0; pct_cov_3x = 0; avg_cov_all = 0; avg_cov_covered = 0;} '
    'printf "%.4f\\t%.4f\\t%.4f\\t%.4f", pct_cov, pct_cov_3x, avg_cov_all, avg_cov_covered;}')

HEADER = ["Group", "Levels", "Sample", "Rep", "Reference_genome", "Total_reads",
          "Passing_filtering", "All_mapped_reads", "Uniquely_mapped_reads",
          "Percentage_covered", "Percentage_covered_min3reads", "Average_coverage_all",
          "Average_coverage_covered", "False_positive_rate", "False_positive_source"]

LABELS = ["-v", "l=WT", "-v", "t=WT", "-v", "s=WGBS", "-v", "r=rep1", "-v", "g=ColCEN"]


def cx(rows):
    """A CX report: chrom, pos, strand, methylated, unmethylated, context, trinuc."""
    return "".join(f"{c}\t{p}\t+\t{m}\t{u}\t{ctx}\tCGA\n" for c, p, m, u, ctx in rows)


REPORT = cx([
    ("Chr1", 1, 8, 2, "CG"), ("Chr1", 2, 0, 0, "CHG"), ("Chr1", 3, 1, 3, "CHH"),
    ("Chr1", 4, 2, 0, "CG"),
    ("ChrC", 1, 1, 99, "CG"), ("ChrC", 2, 0, 0, "CHH"),
    ("ChrC2", 1, 50, 50, "CG"),       # a name that starts with ChrC
    ("xChrC", 1, 50, 50, "CG"),       # one that ends with it
    ("Lambda", 1, 2, 48, "CHH"),
    ("Ptx1", 1, 50, 50, "CG"),        # what the regex Pt.1 would match
])


def run(awk, report, controls, mode="bisulfite", extra=(), method="bisulfite non-conversion rate from"):
    env = dict(os.environ, MC_CONTROLS=controls)
    args = [awk, "-v", f"mode={mode}", *LABELS, "-v", "name=WT_WGBS_rep1__ColCEN",
            "-v", f"method={method}", *extra, "-f", str(AWK_SCRIPT)]
    proc = subprocess.run(args, input=report, capture_output=True, text=True, env=env)
    assert proc.returncode == 0, proc.stderr
    header, row = proc.stdout.rstrip("\n").split("\n")
    header, row = header.split("\t"), row.split("\t")
    # One header for every sample, so prepping_mapping_stats can gather rows
    assert header == HEADER and len(row) == len(HEADER)
    return header, row, proc.stderr


BISULFITE_READS = ["-v", "x=100", "-v", "y=90", "-v", "z=80", "-v", "u=70"]


# --- the awk ---------------------------------------------------------------------

@pytest.mark.parametrize("awk", AWKS)
class TestBisulfite:
    def test_default_names_give_the_old_row(self, awk):
        header, row, err = run(awk, REPORT, " ".join(CONVERSION_CONTROL_DEFAULT),
                               extra=BISULFITE_READS)
        old = subprocess.run([awk, "-v", "OFS=\t", *LABELS, "-v", "x=100", "-v", "y=90",
                              "-v", "z=80", "-v", "u=70", OLD_BISULFITE],
                             input=REPORT, capture_output=True, text=True, check=True)
        assert row[:14] == old.stdout.rstrip("\n").split("\t")
        assert row[13:] == ["1", "bisulfite non-conversion rate from ChrC"]
        assert err == ""

    def test_exact_names_only(self, awk):
        # ChrC2, xChrC and Ptx1 are not controls; Lambda and ChrC are.
        header, row, _ = run(awk, REPORT, "Lambda Pt.1 ChrC", extra=BISULFITE_READS)
        assert float(row[13]) == pytest.approx((2 + 1) / (50 + 100) * 100)
        assert row[14] == "bisulfite non-conversion rate from Lambda,ChrC"

    def test_a_name_with_regex_or_escape_characters_matches_itself(self, awk):
        report = cx([("Chr1", 1, 5, 5, "CG"), ("lam.b\\da", 1, 3, 1, "CG"),
                     ("lamxbda", 1, 0, 4, "CG")])
        header, row, _ = run(awk, report, "lam.b\\da", extra=BISULFITE_READS)
        assert row[13] == "75"
        assert row[14].endswith("from lam.b\\da")

    def test_no_control_in_the_report_is_na_with_a_warning(self, awk):
        header, row, err = run(awk, REPORT, "Pt chrC", extra=BISULFITE_READS)
        assert row[13:] == ["NA", "not applicable"]
        assert "no conversion control found for WT_WGBS_rep1__ColCEN" in err
        assert "genomes.ColCEN.conversion_control_chroms (Pt, chrC)" in err
        assert "set it to [] to silence this" in err

    def test_an_uncovered_control_is_na(self, awk):
        report = cx([("Chr1", 1, 5, 5, "CG"), ("ChrC", 1, 0, 0, "CG")])
        header, row, err = run(awk, report, "ChrC", extra=BISULFITE_READS)
        assert row[13:] == ["NA", "not applicable"]
        assert "WARNING: no conversion control found" in err

    def test_an_empty_list_is_na_without_a_warning(self, awk):
        # [] is a choice: NA without a warning
        header, row, err = run(awk, REPORT, "", extra=BISULFITE_READS)
        assert row[13:] == ["NA", "not applicable"]
        assert err == ""

    def test_no_reads_and_no_coverage_give_zeros_not_a_division_error(self, awk):
        report = cx([("Chr1", 1, 0, 0, "CG"), ("ChrC", 1, 0, 0, "CG")])
        _, row, _ = run(awk, report, "ChrC",
                        extra=["-v", "x=0", "-v", "y=0", "-v", "z=0", "-v", "u=0"])
        assert row[5:] == ["0", "0 (0%)", "0 (0%)", "0 (0%)", "0", "0", "0", "0", "NA",
                           "not applicable"]

    def test_empty_report(self, awk):
        env = dict(os.environ, MC_CONTROLS="ChrC")
        proc = subprocess.run([awk, "-v", "mode=bisulfite", *LABELS, *BISULFITE_READS,
                               "-v", "name=n", "-v", "method=m", "-f", str(AWK_SCRIPT)],
                              input="", capture_output=True, text=True, env=env)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.splitlines()[0].split("\t") == HEADER
        assert proc.stdout.splitlines()[1].split("\t")[9:] == ["0", "0", "0", "0", "NA",
                                                                "not applicable"]

    def test_emseq_wording(self, awk):
        _, row, _ = run(awk, REPORT, "ChrC", extra=BISULFITE_READS,
                        method=false_positive_method("EMseq"))
        assert row[14] == "enzymatic non-conversion rate from ChrC"


def old_dmc_row(awk, report, gs, reads):
    cov = subprocess.run([awk, "-v", f"gs={gs}", OLD_DMC_COVERAGE], input=report,
                         capture_output=True, text=True, check=True).stdout
    return ["WT", "WT", "WGBS", "rep1", "ColCEN", *reads, *cov.split("\t")]


@pytest.mark.parametrize("awk", AWKS)
class TestDmc:
    def test_with_read_counts(self, awk):
        header, row, err = run(awk, REPORT, "Lambda", mode="dmc",
                               method=false_positive_method("dmC"),
                               extra=["-v", "x=200", "-v", "z=150", "-v", "u=99", "-v", "gs=1000"])
        assert row[:13] == old_dmc_row(awk, REPORT, 1000, [
            "200", "200 (100.00%)", "150 (75.00%)", "99 (49.50%)"])
        assert row[13:] == ["4", "estimated from Lambda"]
        assert err == ""

    def test_bedmethyl_has_no_read_counts(self, awk):
        header, row, _ = run(awk, REPORT, "ChrC", mode="dmc", method="estimated from",
                             extra=["-v", "x=", "-v", "gs=1000"])
        assert row[:13] == old_dmc_row(awk, REPORT, 1000, ["NA"] * 4)
        assert row[13] == "1"

    def test_zero_reads_and_no_cg(self, awk):
        report = cx([("Chr1", 1, 1, 1, "CHH")])
        _, row, _ = run(awk, report, "", mode="dmc", method="estimated from",
                        extra=["-v", "x=0", "-v", "z=0", "-v", "u=0", "-v", "gs=1000"])
        assert row[5:] == ["0", "0 (100.00%)", "0 (0.00%)", "0 (0.00%)",
                           "0.0000", "0.0000", "0.0000", "0.0000", "NA", "not applicable"]

    def test_empty_genome_size_gives_zeros(self, awk):
        _, row, _ = run(awk, REPORT, "ChrC", mode="dmc", method="estimated from",
                        extra=["-v", "x=", "-v", "gs="])
        assert row[9:12] == ["0.0000", "0.0000", "0.0000"]

    def test_unset_key_is_not_applicable_without_a_warning(self, awk):
        header, row, err = run(awk, REPORT, "", mode="dmc", method="estimated from",
                               extra=["-v", "x=", "-v", "gs=1000"])
        assert row[13:] == ["NA", "not applicable"]
        assert err == ""

    def test_listed_but_absent_still_warns(self, awk):
        _, row, err = run(awk, REPORT, "pUC19", mode="dmc", method="estimated from",
                          extra=["-v", "x=", "-v", "gs=1000"])
        assert row[13:] == ["NA", "not applicable"]
        assert "WARNING: no conversion control found" in err and "(pUC19)" in err


# --- the key ---------------------------------------------------------------------

def test_absent_key_is_the_default_and_not_set():
    out = conversion_controls({"genomes": {"A": {"fasta_file": "a.fa"}, "B": None}})
    assert out == {"A": (CONVERSION_CONTROL_DEFAULT, False),
                   "B": (CONVERSION_CONTROL_DEFAULT, False)}
    assert CONVERSION_CONTROL_DEFAULT == ("Pt", "ChrC", "chrC")


@pytest.mark.parametrize("value, names", [
    (["Lambda", "pUC19"], ("Lambda", "pUC19")),
    ("Lambda", ("Lambda",)),
    ([], ()),
    ([1, "MT"], ("1", "MT")),
    (["ChrC", "ChrC", "Lambda"], ("ChrC", "Lambda")),
])
def test_given_key(value, names):
    out = conversion_controls({"genomes": {"G": {"conversion_control_chroms": value}}})
    assert out["G"] == (names, True)


def test_null_key_is_the_default():
    out = conversion_controls({"genomes": {"G": {"conversion_control_chroms": None}}})
    assert out["G"] == (CONVERSION_CONTROL_DEFAULT, False)


@pytest.mark.parametrize("value", [[""], ["Chr C"], ["Lambda\t"], [True], [1.5], [{"a": 1}],
                                   ['lam"bda'], ["it's"]])
def test_bad_names_are_refused(value):
    with pytest.raises(ValueError, match=r"genomes\.G\.conversion_control_chroms"):
        conversion_controls({"genomes": {"G": {"conversion_control_chroms": value}}})


def test_only_the_given_genomes_are_checked():
    config = {"genomes": {"Used": {"conversion_control_chroms": ["Lambda"]},
                          "Unused": {"conversion_control_chroms": "Chr C"}}}
    assert conversion_controls(config, {"Used"}) == {"Used": (("Lambda",), True)}
    with pytest.raises(ValueError, match="Unused"):
        conversion_controls(config)


def test_empty_string_points_to_the_empty_list():
    with pytest.raises(ValueError, match=r"\[\] for none"):
        conversion_controls({"genomes": {"G": {"conversion_control_chroms": ""}}})


@pytest.mark.parametrize("assay, words", [
    ("WGBS", "bisulfite non-conversion rate from"),
    ("WGBS_nd", "bisulfite non-conversion rate from"),
    ("PBAT", "bisulfite non-conversion rate from"),
    ("EMseq", "enzymatic non-conversion rate from"),
    ("dmC", "estimated from"),
])
def test_method_words(assay, words):
    assert false_positive_method(assay) == words


# --- the rules -------------------------------------------------------------------

def test_rules_call_the_script_with_the_names_in_the_environment():
    text = MC_RULES.read_text()
    assert not re.search(r'"Pt"|"ChrC"|"chrC"|Non_conversion', text)
    calls = re.findall(r'MC_CONTROLS=\{params\.controls:q\} awk -v mode=(\w+)[^\n]*'
                       r'-v method=\{params\.fp_method:q\} -f "\{MC_STATS_AWK\}"', text)
    # MC_STATS_SHELL (make_mc_stats_pe/se), make_mc_stats_imported (a
    # Bismark BAM under aligned_bams) and make_mc_stats_dmc
    assert sorted(calls) == ["bisulfite", "bisulfite", "dmc"]
    # Every stats rule has both params (the shell names them).
    for rule in ("make_mc_stats_pe", "make_mc_stats_se", "make_mc_stats_dmc",
                 "make_mc_stats_imported"):
        body = text[text.index(f"rule {rule}:"):]
        body = body[:body.index("\nrule ", 1)] if "\nrule " in body[1:] else body
        assert "controls = " in body and "fp_method = " in body, rule
    assert "conversion_control_names(wildcards.sample_name, direct=True)" in text


def _conversion_control_names(controls, genome="G"):
    """conversion_control_names as mC.smk defines it, run against stubs."""
    text = MC_RULES.read_text()
    start = text.index("def conversion_control_names(")
    source = text[start:text.index("\ndef ", start + 1)]
    ns = {"CONVERSION_CONTROLS": controls,
          "CONVERSION_CONTROL_DEFAULT": CONVERSION_CONTROL_DEFAULT,
          "parse_sample_name": lambda name: {"ref_genome": genome}}
    exec(source, ns)
    return ns["conversion_control_names"]


@pytest.mark.parametrize("controls, bisulfite, direct", [
    ({"G": (CONVERSION_CONTROL_DEFAULT, False)}, "Pt ChrC chrC", ""),
    ({"G": (("ChrC", "Lambda"), True)}, "ChrC Lambda", "ChrC Lambda"),
    ({"G": ((), True)}, "", ""),
    ({}, "Pt ChrC chrC", ""),   # a genome the check skipped
])
def test_which_names_a_sample_gets(controls, bisulfite, direct):
    names = _conversion_control_names(controls)
    assert names("S__G") == bisulfite
    assert names("S__G", direct=True) == direct


def test_mc_genomes_are_the_ones_checked():
    text = MC_RULES.read_text()
    assert 'conversion_controls(\n        config, set(samples.loc[samples["env"] == "mC", "ref_genome"]))' in text


def test_stats_logs_are_kept():
    text = MC_RULES.read_text()
    for lay in ("PE", "SE", "dmC"):
        assert f'"mapping_stats_{lay}__{{sample_name}}.log")' in text
    assert 'return_log_mc("{sample_name}", "making_stats"' not in text


def test_combined_mc_table_gathers_the_rate():
    """prepping_mapping_stats keeps columns 14-15 for mC only, under the
    fixed header mc_stats.awk writes, then the Input column (how each sample
    came) for every env."""
    text = (REPO / "workflow" / "rules" / "combined_analysis.smk").read_text()
    rule = text[text.index("rule prepping_mapping_stats:"):text.index("rule plotting_mapping_stats:")]
    assert ('extra_header = lambda wildcards: "\\\\tFalse_positive_rate\\\\tFalse_positive_source" '
            'if wildcards.env == "mC" else ""') in rule
    assert 'extra_columns = lambda wildcards: ",$14,$15" if wildcards.env == "mC" else ""' in rule
    assert "$9{params.extra_columns},how}}' $f" in rule
    assert "Uniquely_mapped_reads{params.extra_header}\\tInput" in rule
    assert HEADER[13:] == ["False_positive_rate", "False_positive_source"]
