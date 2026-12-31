"""The shell code runs in bash 3.2, which macOS ships: Snakemake runs the rules
in the first `bash` of the PATH, whatever the user's own shell is, and no rule
environment has one. Nothing of a later bash, therefore, in a rule or a script."""

import os
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = sorted((REPO / "workflow" / "scripts").glob("*.sh"))
RULES = [REPO / "workflow" / "Snakefile", *sorted((REPO / "workflow" / "rules").glob("*.smk"))]

NEWER = {
    "mapfile, readarray (4.0)": r"\b(mapfile|readarray)\b",
    "associative array (4.0)": r"\b(declare|local|typeset) -\w*A",
    "nameref (4.3)": r"\b(declare|local|typeset) -\w*n\b",
    "declare -g (4.2)": r"\b(declare|typeset) -\w*g",
    "case of ${x^^}, ${x,,} (4.0)": r"\$\{\w+(\[[^\]]*\])?(\^|,)[^\n{}]*\}",
    "${x@Q} (4.4)": r"\$\{\w+(\[[^\]]*\])?@[A-Za-z]\}",
    "wait -n (4.3)": r"\bwait -n\b",
    "&>>, |& (4.0)": r"&>>|\|&",
    "coproc (4.0)": r"\bcoproc\b",
    "[[ -v (4.2)": r"\[\[ (! )?-v ",
    "BASHPID, EPOCHSECONDS (4.0, 5.0)": r"\$\{?(BASHPID|EPOCHSECONDS|EPOCHREALTIME)",
    "{fd}> (4.1)": r"\bexec \{\w+\}[<>]",
    "printf %(date)T (4.2)": r"%\([^)]*\)T",
    "shopt of a later bash (4.0 on)": r"shopt -s \w*(globstar|lastpipe|inherit_errexit)",
    ";& in a case (4.0)": r";;?&",
}


def newer_bash(text):
    """[(line number, what it needs)] in a script; comment lines aside."""
    lines = enumerate(text.replace("{{", "{").replace("}}", "}").splitlines(), 1)
    return [(n, what) for n, line in lines if not line.lstrip().startswith("#")
            for what, pattern in NEWER.items() if re.search(pattern, line)]


def empty_arrays(text):
    """The arrays that start empty and are written "${x[@]}" with nothing to
    guard them, an error under set -u before bash 4.4 when they stay so."""
    text = re.sub(r"(?m)(^|\s)#.*$", "", text.replace("{{", "{").replace("}}", "}"))
    started = set(re.findall(r"\b(\w+)=\(\)", text))
    guarded = re.sub(r'\$\{(\w+)\[@\]\+"\$\{\1\[@\]\}"\}', "", text)
    return started & set(re.findall(r"\$\{(\w+)\[[@*]\]\}", guarded))


@pytest.mark.parametrize("path", [*SCRIPTS, *RULES], ids=lambda p: p.name)
def test_nothing_of_a_later_bash(path):
    assert not newer_bash(path.read_text())


# Arrays that start empty and always get an element before they are read
FILLED = {
    "combined_analysis.smk": {"filelist2", "regions", "labels"},
    "fetch_reads.sh": {"p1", "p2", "r0", "r1", "r2"},
    "merge_cx_reports.sh": {"pids"},
    "trim_reads.sh": {"args"},
}


@pytest.mark.parametrize("path", [*SCRIPTS, *RULES], ids=lambda p: p.name)
def test_an_array_that_can_be_empty_is_guarded(path):
    assert empty_arrays(path.read_text()) == FILLED.get(path.name, set())


@pytest.mark.parametrize("path", RULES, ids=lambda p: p.name)
def test_a_block_that_cleans_up_is_in_parentheses(path):
    """`{ trap '...' EXIT; ...; } | tee`: bash 3.2 never runs the trap, so the
    scratch folder stays. `( trap ...; ... ) | tee` does the same in any bash."""
    lines = path.read_text().splitlines()
    for n, line in enumerate(lines):
        if re.match(r"\s*trap .* EXIT$", line):
            opening = next(x.strip() for x in reversed(lines[:n]) if re.match(r" {8}(\{\{|\()$", x))
            assert opening == "(", f"{path.name}:{n + 1}"


@pytest.mark.parametrize("path", [*SCRIPTS, *RULES], ids=lambda p: p.name)
def test_no_failure_goes_unseen(path):
    """Under set -e, bash 3.2 goes on after a `( ... )`, `[[ ... ]]` or
    `(( ... ))` that failed, unless it is piped or the last command."""
    lines = [line.strip() for line in path.read_text().splitlines()] + [""]
    for n, line in enumerate(lines[:-1]):
        last = lines[n + 1] in ("}", "}}")
        assert last or not re.fullmatch(r"(\[\[ .* \]\]|\(\( .* \)\))", line), f"{path.name}:{n + 1}"
        if path.suffix == ".smk" and line == "(":
            end = next(x for x in lines[n:] if re.match(r"\)( |$)", x))
            assert "| tee" in end, f"{path.name}:{n + 1}"


@pytest.mark.parametrize("line", [
    'x="${name,,}"', '"${first^^}"', "mapfile -t a < f", "declare -A m", "local -n r=x", "wait -n",
    "cmd &>> log", "cmd |& tee log", "[[ -v x ]]", 'x="${{name,,}}"'])
def test_the_search_finds_each(line):
    assert newer_bash(line)


@pytest.mark.parametrize("line", [
    'n=${ids//,/ }', '"${part%%,*}"', '"${part#*,}"', "a && b", "cmd > f 2>&1 | tee log", "# mapfile", "a ;; b"])
def test_the_search_leaves_the_rest(line):
    assert not newer_bash(line)


def test_counts_of_a_single_end_bam_have_no_first_mate_filter(tmp_path):
    """The array of the filter is empty there; samtools gets no empty argument."""
    (tmp_path / "samtools").write_text('#!/bin/bash\nprintf "[%s]" "$@" >> "$CALLS"; echo >> "$CALLS"; echo 5\n')
    (tmp_path / "samtools").chmod(0o755)
    calls = tmp_path / "calls"
    for layout, start in (("SE", "[view][-c][-F]"), ("PE", "[view][-c][-f][0x40][-F]")):
        calls.write_text("")
        subprocess.run(["bash", str(REPO / "workflow/scripts/bam_read_counts.sh"), "x.bam", layout], check=True,
                       env={"PATH": f"{tmp_path}:/usr/bin:/bin", "CALLS": str(calls), "TMPDIR": str(tmp_path)})
        assert [line.startswith(start) for line in calls.read_text().splitlines()][:2] == [True, True]


def test_each_region_group_of_a_matrix_keeps_its_file_and_label(tmp_path):
    """The loop that reads target_regions.py's table into computeMatrix's -R and
    the names given to its groups, on a folder with a space in its name."""
    rules = (REPO / "workflow/rules/combined_analysis.smk").read_text()
    rule = rules[rules.index("rule making_stranded_matrix_on_targetfile:"):rules.index("rule merging_matrix:")]
    shell = eval(re.search(r'shell:\s+(""".*?""")', rule, re.S).group(1))
    tools, scratch = tmp_path / "bin", tmp_path / "my tmp"
    tools.mkdir()
    scratch.mkdir()
    record = 'printf "%s|" "${0##*/}" "$@" >> "$CALLS"; echo >> "$CALLS"\n'
    (tools / "computeMatrix").write_text("#!/usr/bin/env bash\n" + record)
    (tools / "computeMatrix").chmod(0o755)
    (tools / "python3").write_text('#!/usr/bin/env bash\nif [[ "$2" == --name ]]; then ' + record.strip() + "; exit; fi\n"
                                   'printf "%s/r1.bed\\tg1\\n%s/r2.bed\\tg2_nostrand\\n" "$4" "$4"\n')
    (tools / "python3").chmod(0o755)
    params = SimpleNamespace(strand="plus", groups="", matrix="tss", env="ChIP", target_name="T", ref_genome="G",
                             base="reference-point", base_mc="", sample_keys="s1", bs=10, bs_mc=10, before=100,
                             after=100, middle="")
    cmd = shell.format(params=params, input=SimpleNamespace(bigwigs="a.bw"), threads=1, log=tmp_path / "log",
                       output=SimpleNamespace(matrix="m.gz"), TARGET_REGIONS_SCRIPT="target_regions.py",
                       MATRIX_GROUP_ORDER_SCRIPT="matrix_group_order.py")
    calls = tmp_path / "calls"
    subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], check=True, cwd=tmp_path,
                   env={**os.environ, "PATH": f"{tools}:{os.environ['PATH']}", "TMPDIR": str(scratch), "CALLS": str(calls)})
    matrix, relabel = calls.read_text().splitlines()
    assert f"|-R|{scratch}/regions/r1.bed|{scratch}/regions/r2.bed|-S|" in matrix
    assert relabel.endswith("|m.gz|g1|g2_nostrand|")
