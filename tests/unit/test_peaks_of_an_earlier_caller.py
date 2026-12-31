"""When the caller of the peaks changes, the files MACS2 writes beside its peaks
(.xls, summits, gapped peaks, ...) don't stay from the earlier run: they would
read as belonging to the new peaks (calling_peaks_pe, calling_peaks_se)."""

import ast
import json
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace as NS

import pytest

REPO = Path(__file__).resolve().parents[2]
RULES = (REPO / "workflow" / "rules" / "ChIPseq.smk").read_text()
BESIDE = ["peaks.xls", "summits.bed", "peaks.gappedPeak", "model.r", "treat_pileup.bdg", "control_lambda.bdg",
          "cutoff_analysis.txt"]
TOOLS = {
    # what MACS2 writes, whatever the options asked for
    "macs2": '[[ "$1" == --version ]] && exit\nwhile (($#)); do case "$1" in -n) n=$2;; --outdir) o=$2;; esac; shift; done\n'
             + "".join(f'echo new > "$o/${{n}}_{s}"\n' for s in ("peaks.broadPeak", "peaks.xls", "peaks.gappedPeak")),
    "epic2": '[[ "$1" == --version ]] && exit\necho "$@" > epic2.args\nwhile (($#)); do [[ "$1" == --output ]] && o=$2; shift; done\n'
             'printf "chr1\\t10\\t20\\t0.01\\t5\\t.\\t100\\t10\\t0.01\\t1\\n" > "$o"\n',
    "SEACR_1.3.sh": 'printf "chr1\\t10\\t20\\t100\\t10\\tchr1:12-15\\n" > "$5.$4.bed"\n',
    "samtools": "true\n", "bedtools": "cat > /dev/null\n",
}


def shell_of(rule):
    body = RULES[RULES.index(f"rule {rule}:"):]
    start = body.index('shell:\n        """') + len("shell:\n        ")
    return ast.literal_eval(body[start:body.index('"""', start + 3) + 3])


@pytest.mark.parametrize("caller,args", [("macs2", "-q 0.01"), ("epic2", ""), ("seacr", "norm stringent")])
@pytest.mark.parametrize("layout", ["pe", "se"])
def test_no_file_of_macs2_stays(tmp_path, layout, caller, args):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name, body in TOOLS.items():
        (bindir / name).write_text("#!/bin/bash\n" + body)
        (bindir / name).chmod(0o755)
    peaks = tmp_path / "results" / "ChIP" / "peaks"
    peaks.mkdir(parents=True)
    prefix = f"peaks_{layout}__final__WT_CT_H3_rep1__G"
    other = peaks / f"{prefix}_v2_peaks.xls"     # of the genome G_v2
    for path in [*(peaks / f"{prefix}_{s}" for s in BESIDE), other]:
        path.write_text("old\n")
    stats = tmp_path / "stats.json"
    stats.write_text(json.dumps({"effective_size": 900, "total_bases": 1000}))
    out = peaks / f"{prefix}_peaks.broadPeak"
    text = shell_of(f"calling_peaks_{layout}").format(
        input=NS(ipfile="ip.bam", inputfile="ctrl.bam", genome_stats=stats, chrom_sizes="sizes"),
        SCRIPTS_FOLDER=REPO / "workflow" / "scripts",
        output=NS(peakfile=out), log=tmp_path / "log", threads=1, config={"output_dir": "results"},
        params=NS(genomesize_override="", env="ChIP", file_type="final", sample_name="WT_CT_H3_rep1__G",
                  inputname="ctrl", peaktype="broad", caller=caller, caller_args=args))
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + text], capture_output=True, text=True, cwd=tmp_path,
                          env={**os.environ, "PATH": f"{bindir}:{os.environ['PATH']}"})
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    assert out.exists() and other.read_text() == "old\n"
    left = {p.name[len(prefix) + 1:]: p.read_text() for p in peaks.iterdir() if p not in (out, other)}
    if caller == "epic2":
        # a pair counts once, and the BAM isn't filtered by MAPQ again
        said = (tmp_path / "epic2.args").read_text()
        assert "--mapq 0" in said and ("--guess-bampe" if layout == "pe" else "--filter-flag 1668") in said
    assert left == ({"peaks.xls": "new\n", "peaks.gappedPeak": "new\n"} if caller == "macs2" else {})
