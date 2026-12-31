"""sRNA cache rules (sample_tree.smk) and the size stats (smallRNA.smk), run
from the shipped shell text.

map_srna runs a stub ShortStack: it must hand ShortStack a read file named
by the UID (ShortStack names its files and condensed reads after it) and
land the BAM, index and Results.txt under fixed names. make_srna_size_stats
runs on synthetic length tables and a BAM of condensed reads.
deduplicate_srna runs seqkit (epibutton.yaml); that test runs when seqkit is
on PATH.
"""

import ast
import gzip
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
TREE = (REPO / "workflow" / "rules" / "sample_tree.smk").read_text()
SRNA = (REPO / "workflow" / "rules" / "smallRNA.smk").read_text()
SAMTOOLS = shutil.which("samtools")
UID = "s7k2m9qhx"


def _rule(text, name):
    start = text.index(f"rule {name}:")
    nxt = re.search(r"^(?:rule|checkpoint|def|# ---) ", text[start + 1:], re.M)
    return text[start:start + 1 + nxt.start()] if nxt else text[start:]


def _shell(text, name):
    """The shell text as Snakemake sees it: the Python string literal,
    decoded (\\ line continuations, \\n)."""
    body = _rule(text, name)
    start = body.index('shell:\n        """') + len('shell:\n        ')
    return ast.literal_eval(body[start:body.index('"""', start + 3) + 3])


def _srna_lengths():
    return re.search(r'^SRNA_LENGTHS = r"""(.*?)"""', TREE, re.M | re.S).group(1)


def _run(cmd, tmp_path, path_dirs=()):
    path = ":".join([*map(str, path_dirs), str(Path(sys.executable).parent), "/usr/bin", "/bin"])
    return subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                          text=True, cwd=tmp_path, env={"PATH": path, "TMPDIR": str(tmp_path)})


STUB_SHORTSTACK = """#!/usr/bin/env bash
# Stub: writes what ShortStack names after the read file. --align_only stops
# after the alignment; a --bamfile run writes the clustering.
[[ "$1" == --version ]] && { echo "ShortStack 4.1.2 (stub)"; exit 0; }
align_only=no
while [[ $# -gt 0 ]]; do
  case "$1" in --readfile) rf=$2; shift 2;; --bamfile) bf=$2; shift 2;;
    --outdir) out=$2; shift 2;; --align_only) align_only=yes; shift;; *) shift;; esac
done
[[ -e "$out" ]] && { echo "outdir exists" >&2; exit 1; }
mkdir -p "$out"
if [[ -n "${rf:-}" ]]; then
  base=$(basename "$rf"); base=${base%.gz}; base=${base%.*}
  zcat "$rf" > /dev/null
  echo bam > "$out/${base}_condensed.bam"
  echo csi > "$out/${base}_condensed.bam.csi"
  echo "$base" > "$out/readfile_base.txt"
  [[ $align_only == yes ]] && exit 0
fi
mkdir -p "$out/strucVis"
printf 'Locus\\tName\\n' > "$out/Results.txt"
echo gff > "$out/Results.gff3"
"""

class _Q(str):
    """A str that formats {x:q} as Snakemake does (shell-quoted)."""
    def __format__(self, spec):
        import shlex
        return shlex.quote(str(self)) if spec == "q" else format(str(self), spec)


# shortstack_mincov.py needs samtools and a real BAM; the stub BAM is text.
STUB_MINCOV = "import sys\nprint('1.0')\n"


def test_map_srna_names_the_read_file_by_uid(tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    stub = bindir / "ShortStack"
    stub.write_text(STUB_SHORTSTACK)
    stub.chmod(0o755)
    reads = tmp_path / "filtered.fastq.gz"
    with gzip.open(reads, "wt") as fh:
        fh.write("@r\nACGT\n+\nIIII\n")
    kdir = tmp_path / "k"
    kdir.mkdir()
    (kdir / "shortstack").mkdir()           # left over from an earlier run
    ns = dict(input=SimpleNamespace(reads=reads, fasta=tmp_path / "g.fa"),
              output=SimpleNamespace(bam=kdir / "condensed.bam", csi=kdir / "condensed.bam.csi",
                                     results=kdir / "Results.txt"),
              params=SimpleNamespace(options=_Q("--mmap u"), dn_mirna="--dn_mirna"),
              wildcards=SimpleNamespace(uid=UID, genome="g"), threads=1,
              log=tmp_path / "map.log",
              SHORTSTACK_MINCOV=tmp_path / "mincov.py")
    (tmp_path / "mincov.py").write_text(STUB_MINCOV)
    res = _run(_shell(TREE, "map_srna").format(**ns), tmp_path, [bindir])
    assert res.returncode == 0, res.stdout + res.stderr
    assert (kdir / "condensed.bam").read_text() == "bam\n"
    assert (kdir / "condensed.bam.csi").read_text() == "csi\n"
    assert (kdir / "Results.txt").exists()
    assert (kdir / "shortstack" / "readfile_base.txt").read_text() == f"{UID}\n"
    assert (kdir / "shortstack" / "Results.gff3").exists()
    assert not list(kdir.glob("work.*"))


def _stats_ns(tmp_path, bam, tables, nextflex, min_length=15):
    out = tmp_path / "sizes_stats.txt"
    return out, dict(
        input=SimpleNamespace(bamfile=bam, trimmed=tables["trimmed"]),
        output=SimpleNamespace(report=out),
        params=SimpleNamespace(sample_name="WT_sRNA_rep1__G",
                               nextflex="true" if nextflex else "false",
                               min_length=min_length,
                               deduplicated=tables.get("deduplicated", ""),
                               filtered=tables.get("filtered", "")),
        log=tmp_path / "stats.log")


def _condensed_bam(tmp_path):
    # Condensed reads: <readfile base>_Cd<n>_<count>; two alignments of one
    # read count once (sort -u on length and name).
    sam = tmp_path / "c.sam"
    sam.write_text(
        "@SQ\tSN:chr1\tLN:1000\n"
        f"{UID}_Cd1_5\t0\tchr1\t10\t255\t21M\t*\t0\t0\t{'A' * 21}\t{'I' * 21}\n"
        f"{UID}_Cd1_5\t16\tchr1\t50\t255\t21M\t*\t0\t0\t{'A' * 21}\t{'I' * 21}\n"
        f"{UID}_Cd2_3\t0\tchr1\t90\t255\t24M\t*\t0\t0\t{'C' * 24}\t{'I' * 24}\n"
        f"{UID}_Cd3_2\t16\tchr1\t200\t255\t21M\t*\t0\t0\t{'G' * 21}\t{'I' * 21}\n")
    bam = tmp_path / "c.bam"
    subprocess.run([SAMTOOLS, "view", "-b", "-o", str(bam), str(sam)], check=True)
    return bam


@pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")
@pytest.mark.parametrize("nextflex", [False, True])
def test_size_stats_label_the_cached_tables(tmp_path, nextflex):
    tables = {"trimmed": tmp_path / "trim_lengths.txt", "filtered": tmp_path / "f_lengths.txt"}
    tables["trimmed"].write_text("20\t4\n29\t7\n32\t9\n")
    tables["filtered"].write_text("21\t6\n24\t3\n")
    if nextflex:
        tables["deduplicated"] = tmp_path / "d_lengths.txt"
        tables["deduplicated"].write_text("21\t8\n")
    out, ns = _stats_ns(tmp_path, _condensed_bam(tmp_path), tables, nextflex)
    res = _run(_shell(SRNA, "make_srna_size_stats").format(**ns), tmp_path,
               [Path(SAMTOOLS).parent])
    assert res.returncode == 0, res.stdout + res.stderr
    rows = [r.split("\t") for r in out.read_text().splitlines()]
    assert rows[0] == ["Sample", "Type", "Size", "Count"]
    by_type = {}
    for sample, kind, size, count in rows[1:]:
        assert sample == "WT_sRNA_rep1__G"
        by_type.setdefault(kind, {})[int(size)] = int(count)
    # NEXTflex reads still carry 8 nt of random adapters: counted at their
    # insert length, 15 nt or more (20 nt -> 12, dropped)
    assert by_type["trimmed"] == ({21: 7, 24: 9} if nextflex else {20: 4, 29: 7, 32: 9})
    assert by_type.get("deduplicated") == ({21: 8} if nextflex else None)
    assert by_type["filtered"] == {21: 6, 24: 3}
    assert by_type["mapped"] == {21: 7, 24: 3}


def test_read_length_table(tmp_path):
    fq = tmp_path / "r.fastq"
    fq.write_text("@a\nACGT\n+\nIIII\n@b\nACG\n+\nIII\n@c\nTTTT\n+\nIIII\n")
    res = _run(f'cat "{fq}" | {_srna_lengths()}', tmp_path)
    assert res.returncode == 0, res.stderr
    assert res.stdout == "3\t1\n4\t2\n"


@pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")
def test_size_stats_nextflex_cutoff_is_the_min_read_length(tmp_path):
    tables = {"trimmed": tmp_path / "trim_lengths.txt"}
    tables["trimmed"].write_text("20\t4\n29\t7\n32\t9\n")
    out, ns = _stats_ns(tmp_path, _condensed_bam(tmp_path), tables, True, min_length=22)
    res = _run(_shell(SRNA, "make_srna_size_stats").format(**ns), tmp_path,
               [Path(SAMTOOLS).parent])
    assert res.returncode == 0, res.stdout + res.stderr
    trimmed = {int(r.split("\t")[2]) for r in out.read_text().splitlines()[1:]
               if r.split("\t")[1] == "trimmed"}
    assert trimmed == {24}   # 21 nt inserts are under 22


def test_seqkit_is_pinned_to_a_release_with_rmdup_P():
    """deduplicate_srna runs seqkit rmdup -P, which came in seqkit 2.0.0;
    an older build conda might resolve would fail on the flag."""
    env = (REPO / "workflow" / "envs" / "epibutton.yaml").read_text()
    pins = re.findall(r"^\s*-\s*seqkit\s*(\S*)", env, flags=re.M)
    assert len(pins) == 1 and int(re.fullmatch(r"=(\d+)[\d.]*", pins[0]).group(1)) >= 2, pins


SEQKIT = shutil.which("seqkit")


@pytest.mark.skipif(SEQKIT is None, reason="seqkit not on PATH (workflow/envs/epibutton.yaml)")
@pytest.mark.parametrize("min_length", [15, 20, 21])
def test_deduplicate_srna_with_seqkit(tmp_path, min_length):
    """Duplicates collapse on the full read, random ends included, before the
    ends are cut: two molecules of one insert with different random ends
    both stay, and so does a read's reverse complement (seqkit's default
    would drop it)."""
    trim = tmp_path / "trim__R0.fastq.gz"
    reads = ["AAAAACCCCCGGGGGTTTTTACGTAAAA", "AAAAACCCCCGGGGGTTTTTACGTAAAA",
             "TTTTACGTACGTACGTACGTACGTCCCC", "GGGGACGTACGTCCCC",
             "CCCCACCCCCGGGGGTTTTTACGTGGGG",   # same insert as the first, other ends
             "TTTTACGTAAAAACCCCCGGGGGTTTTT"]   # the first read's reverse complement
    with gzip.open(trim, "wt") as fh:
        for i, r in enumerate(reads):
            fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
    nf = tmp_path / "nextflex"
    nf.mkdir()
    ns = dict(SRNA_LENGTHS=_srna_lengths(), input=trim, threads=1, log=tmp_path / "d.log",
              params=SimpleNamespace(min_length=min_length),
              output=SimpleNamespace(reads=nf / "deduplicated.fastq.gz",
                                     lengths=nf / "lengths.txt"))
    res = _run(_shell(TREE, "deduplicate_srna").format(**ns), tmp_path,
               [Path(SEQKIT).resolve().parent])
    assert res.returncode == 0, res.stdout + res.stderr
    with gzip.open(nf / "deduplicated.fastq.gz", "rt") as fh:
        seqs = fh.read().splitlines()[1::4]
    # PCR copies collapsed, 4 nt off each end, inserts under the sRNA min
    # read length dropped (all are 20 nt, but for one of 8 nt)
    kept = ["ACCCCCGGGGGTTTTTACGT", "ACCCCCGGGGGTTTTTACGT",
            "ACGTAAAAACCCCCGGGGGT", "ACGTACGTACGTACGTACGT"] if min_length <= 20 else []
    assert sorted(seqs) == kept
    assert (nf / "lengths.txt").read_text() == ("20\t4\n" if kept else "")
    assert not list(nf.glob("work.*"))


def test_nextflex_cutoff_is_at_least_one():
    """With min_read_length 0 (fastp's filter off) the cutoff stays 1:
    seqkit seq -m 0 keeps the empty record a read of 8 nt or fewer leaves
    after the cut, and the size stats would count 0-nt inserts."""
    assert ('min_length = lambda wildcards: max(1, int(_settings(wildcards.tdig, "min_read_length")))'
            in _rule(TREE, "deduplicate_srna"))
    assert ('min_length = lambda wildcards: max(1, int(trimming_setting(config, "min_read_length", '
            '"sRNA", "sRNA"))) if NEXTFLEX_DEDUP else 1' in _rule(SRNA, "make_srna_size_stats"))


@pytest.mark.skipif(SEQKIT is None, reason="seqkit not on PATH (workflow/envs/epibutton.yaml)")
def test_deduplicate_srna_drops_empty_inserts(tmp_path):
    trim = tmp_path / "trim__R0.fastq.gz"
    with gzip.open(trim, "wt") as fh:
        for i, r in enumerate(["AAAATTTT", "AAAACGGTTT", "GGGGACGTACGTCCCC"]):
            fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
    nf = tmp_path / "nextflex"
    nf.mkdir()
    ns = dict(SRNA_LENGTHS=_srna_lengths(), input=trim, threads=1, log=tmp_path / "d.log",
              params=SimpleNamespace(min_length=1),
              output=SimpleNamespace(reads=nf / "deduplicated.fastq.gz",
                                     lengths=nf / "lengths.txt"))
    res = _run(_shell(TREE, "deduplicate_srna").format(**ns), tmp_path,
               [Path(SEQKIT).resolve().parent])
    assert res.returncode == 0, res.stdout + res.stderr
    with gzip.open(nf / "deduplicated.fastq.gz", "rt") as fh:
        seqs = fh.read().splitlines()[1::4]
    assert sorted(seqs) == ["ACGTACGT", "CG"]


# A genome with no structural RNA sequence: no Rfam hit, a class selection
# that keeps none, or an empty structural_rna_fafile. bowtie2-build fails on an
# empty FASTA, so the index rule leaves a marker and depletion passes the reads
# through, each with a warning; with sequences, both still run bowtie2.
NO_STRUCTURAL_RNAS = re.search(r'^NO_STRUCTURAL_RNAS = "(.*?)"$', (
    REPO / "workflow" / "rules" / "environment_setup.smk").read_text(), re.M).group(1)
PIGZ = shutil.which("pigz")

STUB_BT2_BUILD = """#!/usr/bin/env bash
echo "$@" > "$BT2_CALLED"
touch "${@: -1}.1.bt2"
"""
# Unaligned reads come out of the stub bowtie2 as SAM with flag 4, aligned
# ones (any read named "rrna*") on a reference (htslib takes a read with none
# for unmapped, whatever its flag).
STUB_BT2 = """#!/usr/bin/env bash
echo "$@" > "$BT2_CALLED"
while [[ $# -gt 0 ]]; do case "$1" in -U) reads=$2; shift 2;; *) shift;; esac; done
printf '@HD\\tVN:1.6\\n@SQ\\tSN:5S_rRNA\\tLN:100\\n'
zcat "$reads" | paste - - - - | awk -F'\\t' '{
  name = substr($1, 2); n = length($2)
  if (name ~ /^rrna/)
    printf "%s\\t0\\t5S_rRNA\\t1\\t42\\t%dM\\t*\\t0\\t0\\t%s\\t%s\\n", name, n, $2, $4
  else
    printf "%s\\t4\\t*\\t0\\t0\\t*\\t*\\t0\\t0\\t%s\\t%s\\n", name, $2, $4 }'
"""


def _stub_bin(tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    for name, text in (("bowtie2-build", STUB_BT2_BUILD), ("bowtie2", STUB_BT2)):
        (bindir / name).write_text(text)
        (bindir / name).chmod(0o755)
    for tool in ("pigz", "samtools"):
        if not (bindir / tool).exists():
            (bindir / tool).symlink_to(shutil.which(tool))
    return bindir


def _bt2_index(tmp_path, fasta_text):
    fasta = tmp_path / "structural_rnas_selected.fa"
    fasta.write_text(fasta_text)
    index = tmp_path / "idx" / "structural_rnas_bt2_index"
    index.parent.mkdir()
    cmd = _shell(SRNA, "make_bt2_indices_for_structural_RNAs").format(
        input=SimpleNamespace(fasta=fasta),
        output=SimpleNamespace(temp_fasta=tmp_path / "idx" / "temp.fa", indices=index),
        wildcards=SimpleNamespace(ref_genome="g"), threads=1, log=tmp_path / "index.log",
        NO_STRUCTURAL_RNAS=NO_STRUCTURAL_RNAS)
    called = tmp_path / "bt2_build_called"
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True, text=True,
                         cwd=tmp_path, env={"PATH": f"{_stub_bin(tmp_path)}:/usr/bin:/bin",
                                            "BT2_CALLED": str(called), "TMPDIR": str(tmp_path)})
    assert res.returncode == 0, res.stdout + res.stderr
    return index, called, (tmp_path / "index.log").read_text()


def _deplete(tmp_path, index):
    reads = tmp_path / "trim.fastq.gz"
    with gzip.open(reads, "wt") as fh:
        fh.write("@mir1\nTCGGACCAGGCTTCATTCCCC\n+\nIIIIIIIIIIIIIIIIIIIII\n"
                 "@rrna1\nACGTACGTACGTACGTACGTAC\n+\nIIIIIIIIIIIIIIIIIIIIII\n")
    ddir = tmp_path / "d"
    ddir.mkdir()
    cmd = _shell(TREE, "deplete_structural_rnas").format(
        input=SimpleNamespace(reads=reads, index=index),
        output=SimpleNamespace(reads=ddir / "filtered.fastq.gz", lengths=ddir / "lengths.txt"),
        wildcards=SimpleNamespace(uid=UID, genome="g"), threads=1, log=tmp_path / "deplete.log",
        SRNA_LENGTHS=_srna_lengths(), NO_STRUCTURAL_RNAS=NO_STRUCTURAL_RNAS)
    called = tmp_path / "bt2_called"
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True, text=True,
                         cwd=tmp_path, env={"PATH": f"{_stub_bin(tmp_path)}:/usr/bin:/bin",
                                            "BT2_CALLED": str(called), "TMPDIR": str(tmp_path)})
    assert res.returncode == 0, res.stdout + res.stderr
    with gzip.open(ddir / "filtered.fastq.gz", "rt") as fh:
        names = [line[1:].strip() for i, line in enumerate(fh) if i % 4 == 0]
    return (names, (ddir / "lengths.txt").read_text(), called,
            (tmp_path / "deplete.log").read_text())


@pytest.mark.skipif(SAMTOOLS is None or PIGZ is None, reason="samtools and pigz needed")
@pytest.mark.parametrize("fasta_text", ["", "\n", ">5S_rRNA\n"])
def test_no_structural_rna_passes_depletion_with_a_warning(tmp_path, fasta_text):
    index, called, log = _bt2_index(tmp_path, fasta_text)
    assert not called.exists()                     # bowtie2-build fails on it
    assert (index / NO_STRUCTURAL_RNAS).exists()
    assert "WARNING: no structural RNA sequence for g" in log
    names, lengths, called, log = _deplete(tmp_path, index)
    assert not called.exists()
    assert names == ["mir1", "rrna1"]               # every read kept
    assert lengths == "21\t1\n22\t1\n"
    assert f"WARNING: no structural RNA sequence for g: reads of {UID} not depleted" in log


@pytest.mark.skipif(SAMTOOLS is None or PIGZ is None, reason="samtools and pigz needed")
def test_structural_rnas_are_still_depleted(tmp_path):
    index, called, log = _bt2_index(tmp_path, ">5S_rRNA\nACGTACGTACGTACGTACGTACGT\n")
    assert called.exists()
    assert not (index / NO_STRUCTURAL_RNAS).exists()
    assert "WARNING" not in log
    names, lengths, called, log = _deplete(tmp_path, index)
    assert called.exists()
    assert names == ["mir1"]
    assert lengths == "21\t1\n"
    assert "WARNING" not in log
