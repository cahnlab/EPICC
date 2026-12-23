"""ShortStack 4.1.2 sets its cluster cutoff to round(mincov x reads / 1e6) and
never raises it to 1 (MikeAxtell/ShortStack#179): under 500,000 reads (at the
default mincov 1) the cutoff is 0 and whole chromosomes come out as clusters
(pombe sRNA after depletion: 6 loci for 273,575 reads, 8,174 clusters at a
cutoff of 1).

map_srna aligns with --align_only, then clusters from the condensed BAM with
the --mincov shortstack_mincov.py gives: the options' one, or the lowest that
makes the cutoff 1. The joint de novo run passes it too. On pombe, clustering
a BAM gave the same Results.txt and Results.gff3 as the single run that made
the BAM; two single runs of one read file differ by about as much as a single
run and the split one, as ShortStack's alignment is not deterministic.

The rule shells run here with a stub ShortStack (alignment needs bowtie and a
genome); the read count runs on a real BAM where samtools is on PATH.
"""

import gzip
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "scripts" / "shortstack_mincov.py"
SAMPLE_TREE = REPO / "workflow" / "rules" / "sample_tree.smk"
SMALLRNA = REPO / "workflow" / "rules" / "smallRNA.smk"
sys.path.insert(0, str(SCRIPT.parent))

import shortstack_mincov as sm  # noqa: E402


@pytest.mark.parametrize("options,want", [
    ("--mmap u --dicermin 21", 1.0), ("--mincov 0.5 --mmap u", 0.5),
    ("--mincov=2", 2.0), ("", 1.0)])
def test_option_mincov(options, want):
    assert sm.option_mincov(options) == want


@pytest.mark.parametrize("mincov,reads", [
    (1, 273575), (1, 488326), (1, 499999), (0.1, 2_000_000), (1, 1)])
def test_cluster_mincov_gives_a_cutoff_of_one(mincov, reads):
    got = sm.cluster_mincov(mincov, reads)
    # ShortStack's own cutoff with that mincov
    assert round(got * (reads / 1e6)) == 1
    assert got > 0


@pytest.mark.parametrize("mincov,reads", [(1, 737848), (1, 500001), (0.5, 3_000_000), (1, 0)])
def test_cluster_mincov_keeps_the_options_value(mincov, reads):
    assert sm.cluster_mincov(mincov, reads) == mincov


def test_half_a_read_rounds_to_zero_as_in_shortstack():
    # Python's round, as ShortStack uses it: 0.5 -> 0
    assert sm.cluster_mincov(1, 500000) == 2.0


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not on PATH")
def test_count_reads_as_shortstack(tmp_path):
    sam = tmp_path / "c.sam"
    sam.write_text(
        "@SQ\tSN:chr1\tLN:1000\n"
        "r1\t0\tchr1\t1\t255\t21M\t*\t0\t0\t" + "A" * 21 + "\t*\tXW:i:5\n"
        "r1\t256\tchr1\t100\t255\t21M\t*\t0\t0\t" + "A" * 21 + "\t*\tXW:i:5\n"
        "r2\t16\tchr1\t50\t255\t22M\t*\t0\t0\t" + "C" * 22 + "\t*\tXW:i:3\n"
        "r3\t4\t*\t0\t0\t*\t*\t0\t0\t" + "G" * 24 + "\t*\tXW:i:2\n")
    bam = tmp_path / "c.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
    # primary alignments only (r1's secondary is left out), unmapped included
    assert sm.count_reads(bam) == 10
    verbose = tmp_path / "v.sam"
    verbose.write_text(re.sub(r"\tXW:i:\d+", "", sam.read_text()))
    vbam = tmp_path / "v.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(vbam), str(verbose)], check=True)
    assert sm.count_reads(vbam) == 3
    with pytest.raises(subprocess.CalledProcessError):
        sm.count_reads(tmp_path / "missing.bam")


STUB = r"""#!/usr/bin/env bash
# Stub ShortStack: records its arguments; --align_only aligns, a --bamfile
# run clusters.
echo "$@" >> "$STUB_CALLS"
[[ "$1" == "--version" ]] && { echo "ShortStack 4.1.2"; exit 0; }
out=""; prev=""; mode=""; align_only=no
for a in "$@"; do
  [[ "$prev" == "--outdir" ]] && out="$a"
  [[ "$a" == "--readfile" || "$a" == "--bamfile" ]] && mode="$a"
  [[ "$a" == "--align_only" ]] && align_only=yes
  prev="$a"
done
mkdir -p "$out"
if [[ "$mode" == "--readfile" ]]; then
  touch "$out/U1_condensed.bam" "$out/U1_condensed.bam.csi" "$out/alignment_details.tsv"
  [[ $align_only == yes ]] && exit 0
fi
echo "clusters" > "$out/Results.txt"
touch "$out/Results.gff3"
mkdir -p "$out/MIRNAs"
"""

STUB_MINCOV = "import sys\nprint('3.655304761034451')\nprint(sys.argv[1:], file=open(sys.argv[0] + '.args', 'w'))\n"


def _shell(rule, path):
    text = path.read_text()
    block = text[text.index(f"rule {rule}:"):]
    return re.search(r'shell:\s*"""(.*?)"""', block, re.DOTALL).group(1)


def _render(body, values):
    for k, v in values.items():
        body = body.replace("{" + k + "}", v)
    return body.replace("{{", "{").replace("}}", "}").replace("\\\\", "\\")


def test_map_srna_aligns_then_clusters_with_the_mincov(tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    stub = bindir / "ShortStack"
    stub.write_text(STUB)
    stub.chmod(stub.stat().st_mode | stat.S_IEXEC)
    mincov = tmp_path / "mincov.py"
    mincov.write_text(STUB_MINCOV)
    cache = tmp_path / "cache"
    cache.mkdir()
    reads = tmp_path / "reads.fastq.gz"
    reads.write_text("")
    options = "--mmap u --dicermin 21 --dicermax 24"
    body = _render(_shell("map_srna", SAMPLE_TREE), {
        "output.bam": str(cache / "condensed.bam"), "output.csi": str(cache / "condensed.bam.csi"),
        "output.results": str(cache / "Results.txt"), "input.reads": str(reads),
        "input.fasta": str(tmp_path / "g.fa"), "wildcards.uid": "U1", "wildcards.genome": "G",
        "threads": "1", "params.options:q": shlex.quote(options), "params.options": options,
        "params.dn_mirna": "--dn_mirna", "SHORTSTACK_MINCOV": str(mincov),
        "log": str(tmp_path / "log"),
    })
    calls = tmp_path / "calls"
    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}", STUB_CALLS=str(calls))
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + body],
                          capture_output=True, text=True, env=env)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    runs = [ln for ln in calls.read_text().splitlines() if ln != "--version"]
    assert len(runs) == 2
    assert runs[0].startswith("--readfile ") and "--align_only" in runs[0]
    assert "--dn_mirna" not in runs[0]
    assert runs[1].startswith("--bamfile ") and runs[1].split()[1].endswith("/out/U1_condensed.bam")
    # the options' --mincov is overridden by the one passed last
    assert runs[1].endswith(f"--mincov 3.655304761034451 --outdir {runs[1].split()[-1]}")
    assert "--dn_mirna" in runs[1]
    # the counter got the options as one argument, then the BAM
    args = Path(str(mincov) + ".args").read_text()
    assert repr(options) in args and "U1_condensed.bam" in args
    assert (cache / "Results.txt").read_text() == "clusters\n"
    kept = sorted(p.name for p in (cache / "shortstack").iterdir())
    assert kept == ["MIRNAs", "Results.gff3", "alignment_details.tsv"]
    assert (cache / "condensed.bam").exists() and (cache / "condensed.bam.csi").exists()


def test_joint_de_novo_run_passes_the_mincov():
    body = _shell("analyze_all_srna_samples_on_target_file", SMALLRNA)
    de_novo, loci = body.split("        else", 1)
    assert 'python3 "{SHORTSTACK_MINCOV}" "" {input.bamfiles}' in de_novo
    assert '--mincov "$mincov"' in de_novo
    # a loci file means no de novo search, so no cutoff
    assert "--mincov" not in loci.split("fi", 1)[0]
    assert "$TMPDIR" not in de_novo


@pytest.mark.parametrize("name", ["loci.gff3", "loci.gff3.gz", "my loci.bed.gz"])
def test_joint_run_reads_a_gzipped_loci_file(tmp_path, name):
    """ShortStack reads plain files, and their format from the end of the name."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    stub = bindir / "ShortStack"
    stub.write_text("""#!/usr/bin/env bash
[[ "$1" == --version ]] && exit 0
while [[ $# -gt 0 ]]; do case "$1" in --locifile) loci="$2";; --outdir) out="$2";; esac; shift; done
mkdir "$out"; printf "%s\n" "${loci##*/}" | cat - "$loci" > "$out/Counts.txt"
""")
    stub.chmod(stub.stat().st_mode | stat.S_IEXEC)
    loci = tmp_path / name
    (gzip.open if name.endswith(".gz") else open)(loci, "wt").write("Chr1\t1\t20\n")
    (tmp_path / "scratch").mkdir()
    out = tmp_path / "out"
    body = _render(_shell("analyze_all_srna_samples_on_target_file", SMALLRNA), {
        "params.outdir": str(out), "params.target_name": "mine", "params.ref_genome": "G",
        "params.libraries": "a b", "params.dicer_min": "21", "params.dicer_max": "24",
        "input.bamfiles": "a.bam b.bam", "input.fasta": "g.fa", "input.target_file": str(loci),
        "output.count_file": str(out / "Counts.txt"), "threads": "1", "log": str(tmp_path / "log")})
    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}", TMPDIR=str(tmp_path / "scratch"))
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + body], capture_output=True, text=True, env=env)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert (out / "Counts.txt").read_text() == name.removesuffix(".gz") + "\nChr1\t1\t20\n"
