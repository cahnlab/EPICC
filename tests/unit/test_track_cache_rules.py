"""Per-replicate track rules in the sample cache (sample_tracks.smk), run from
the shipped shell text against the results-side rules that make the merged
samples' tracks (track_merged_mc; filter_size_srna_sample and
track_merged_srna; track_merged_rna_*; for ATAC, atac_shift_bam then
track_merged_atac; for ChIP, a plain bamCoverage call): on the same input,
the same tracks.

The tools come from the pipeline's conda envs; each test runs when they
are on PATH (bedGraphToBigWig and bigWigToBedGraph for mC, ShortTracks,
samtools and bedSort as well for sRNA, STAR for RNA, deeptools for coverage).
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
RULES = REPO / "workflow" / "rules"
SCRIPTS = REPO / "workflow" / "scripts"
sys.path.insert(0, str(REPO / "workflow"))
from scripts.config_validation import coverage_options  # noqa: E402

TRACKS = (RULES / "sample_tracks.smk").read_text()
MC = (RULES / "mC.smk").read_text()
SRNA = (RULES / "smallRNA.smk").read_text()
SCRIPTS_FOLDER = str(REPO / "workflow" / "scripts")
BG2BW = f"{SCRIPTS_FOLDER}/bedgraph_to_bigwig.sh"
MC_FILES = [f"{c}{s}" for c in ("CG", "CHG", "CHH") for s in ("", "__plus", "__minus")]

need_ucsc = pytest.mark.skipif(not (shutil.which("bedGraphToBigWig") and shutil.which("bigWigToBedGraph")),
                               reason="bedGraphToBigWig / bigWigToBedGraph not on PATH")
need_srna = pytest.mark.skipif(not all(shutil.which(t) for t in
                                       ("ShortTracks", "samtools", "bedSort", "bigWigToBedGraph")),
                               reason="ShortTracks, samtools, bedSort or bigWigToBedGraph not on PATH")


def _rule(text, name):
    start = text.index(f"rule {name}:")
    nxt = re.search(r"^(?:rule|checkpoint|def|ruleorder|[A-Z_]+ = |# ---) ", text[start + 1:], re.M)
    return text[start:start + 1 + nxt.start()] if nxt else text[start:]


def _shell(text, name):
    body = _rule(text, name)
    start = body.index('shell:\n        """') + len('shell:\n        ')
    return ast.literal_eval(body[start:body.index('"""', start + 3) + 3])


def _run(cmd, cwd):
    path = ":".join(str(Path(shutil.which(t)).parent) for t in
                    ("bedGraphToBigWig", "samtools", "ShortTracks", "bedSort", "bamCoverage")
                    if shutil.which(t))
    path += f":{Path(sys.executable).parent}:/usr/bin:/bin"
    return subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                          text=True, cwd=cwd, env={"PATH": path, "TMPDIR": str(cwd)})


def _bedgraph(bw):
    out = subprocess.run([shutil.which("bigWigToBedGraph"), str(bw), "/dev/stdout"],
                         capture_output=True, text=True, check=True)
    return out.stdout


def _sizes(tmp_path):
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("chr1\t1000\nchr2\t500\n")
    return sizes


def _cx(tmp_path, rows):
    cx = tmp_path / "cx.txt.gz"
    with gzip.open(cx, "wt") as fh:
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return cx


CX_ROWS = [("chr1", 10, "+", 3, 1, "CG", "CGA"), ("chr1", 11, "-", 2, 2, "CG", "CGT"),
           ("chr1", 40, "+", 1, 3, "CHG", "CAG"), ("chr1", 90, "-", 0, 5, "CHH", "CAA"),
           ("chr1", 95, "+", 0, 0, "CHH", "CTT")]   # uncovered: no row in any track


def _track_mc(tmp_path, cx, sizes, contexts):
    wdir = tmp_path / "w"
    (wdir / "logs").mkdir(parents=True)
    ns = dict(input=SimpleNamespace(cx=cx, chrom_sizes=sizes),
              output=[wdir / f"{f}.bw" for f in MC_FILES],
              params=SimpleNamespace(contexts=contexts, label="s7k2m9qhx (epicc cache status names its samples)"),
              config={"output_dir": "out"}, log=wdir / "logs" / "tracks.log", BG2BW=BG2BW,
              MC_TRACK_FILES_SH=" ".join(MC_FILES))
    return wdir, _run(_shell(TRACKS, "track_mc").format(**ns), tmp_path)


@need_ucsc
@pytest.mark.parametrize("contexts", ["CG CHG CHH", "CG"])
def test_mc_tracks_match_the_results_rule(tmp_path, contexts):
    cx, sizes = _cx(tmp_path, CX_ROWS), _sizes(tmp_path)
    wdir, res = _track_mc(tmp_path, cx, sizes, contexts)
    assert res.returncode == 0, res.stdout + res.stderr
    assert not list(wdir.glob("work.*"))

    out = tmp_path / "results"
    (out / "mC" / "tracks").mkdir(parents=True)
    tracks = out / "mC" / "tracks"
    ns = dict(input=SimpleNamespace(cx_report=cx, chrom_sizes=sizes),
              output=SimpleNamespace(**{f"bigwig{c.lower()}": tracks / f"S__{c}.bw" for c in ("CG", "CHG", "CHH")},
                                     touch=tmp_path / "done"),
              params=SimpleNamespace(sample_name="S", contexts=contexts),
              config={"output_dir": str(out)}, log=tmp_path / "old.log", SCRIPTS_FOLDER=SCRIPTS_FOLDER)
    res = _run(_shell(MC, "track_merged_mc").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    for f in MC_FILES:
        assert _bedgraph(wdir / f"{f}.bw") == _bedgraph(tracks / f"S__{f}.bw"), f
    # a context outside methylation_contexts is an all-zero track
    if contexts == "CG":
        assert all(line.endswith("\t0") for line in _bedgraph(wdir / "CHG.bw").splitlines())


@need_ucsc
def test_mc_tracks_stop_on_a_report_with_no_coverage(tmp_path):
    cx = _cx(tmp_path, [("chr1", 10, "+", 0, 0, "CG", "CGA")])
    wdir, res = _track_mc(tmp_path, cx, _sizes(tmp_path), "CG CHG CHH")
    assert res.returncode != 0
    assert "s7k2m9qhx (epicc cache status names its samples) has no covered cytosine" in res.stdout
    assert "Check out/mC/reports for this sample" in res.stdout
    assert not list(wdir.glob("*.bw"))


def _condensed_bam(tmp_path):
    reads = [("r1_Cd1_5", 0, 10, "A" * 21), ("r1_Cd2_3", 16, 50, "C" * 21),
             ("r1_Cd3_2", 0, 80, "G" * 24), ("r1_Cd4_1", 16, 200, "T" * 21),
             ("r1_Cd5_4", 16, 300, "A" * 23)]   # 24 nt: plus only; 23 nt: minus only
    sam = tmp_path / "c.sam"
    sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n" + "".join(
        f"{n}\t{flag}\tchr1\t{pos}\t255\t{len(s)}M\t*\t0\t0\t{s}\t{'I' * len(s)}\n"
        for n, flag, pos, s in reads))
    bam = tmp_path / "condensed.bam"
    subprocess.run([shutil.which("samtools"), "view", "-b", "-o", str(bam), str(sam)], check=True)
    subprocess.run([shutil.which("samtools"), "index", "-c", str(bam)], check=True)
    return bam


def _srna_shell(text, name):
    """An sRNA track rule's shell with SRNA_STRAND_TRACKS put in."""
    body = _rule(text, name)
    expr = body[body.index("shell:\n") + len("shell:\n"):body.rindex('"""') + 3]
    strands = re.search(r'^SRNA_STRAND_TRACKS = (""".*?""")', SRNA, re.M | re.S).group(1)
    return eval(expr.strip(), {"SRNA_STRAND_TRACKS": ast.literal_eval(strands)})


def _srna_job(bam, sizes, plus, minus, size, log, **more):
    return dict(input=SimpleNamespace(bam=bam, bai=f"{bam}.bai", chrom_sizes=sizes),
                output=SimpleNamespace(plus=plus, minus=minus),
                wildcards=SimpleNamespace(size=size, **more), log=log, BG2BW=BG2BW)


def _merged_srna(tmp_path, bam, sizes, size, out):
    """The tracks of the results-side rules: one size's reads, then their
    strands."""
    out.mkdir()
    sized = out / f"sized__{size}nt__S.bam"
    ns = dict(input=SimpleNamespace(bamfile=bam),
              output=SimpleNamespace(filtered_file=sized, index_file=f"{sized}.bai"),
              params=SimpleNamespace(sample_name="S", size=size), threads=1, log=out / "f.log")
    res = _run(_shell(SRNA, "filter_size_srna_sample").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    (out / "tmp").mkdir()
    ns = _srna_job(sized, sizes, out / "plus.bw", out / "minus.bw", size, out / "t.log", sample_name="S")
    res = _run(_srna_shell(SRNA, "track_merged_srna").format(**ns), out / "tmp")
    assert res.returncode == 0, res.stdout + res.stderr


@need_srna
@pytest.mark.parametrize("size", [21, 22])   # 22: no reads, all-zero tracks
def test_srna_tracks_match_the_results_rules(tmp_path, size):
    bam, sizes = _condensed_bam(tmp_path), _sizes(tmp_path)
    wdir = tmp_path / "w"
    (wdir / "logs").mkdir(parents=True)
    ns = _srna_job(bam, sizes, wdir / f"{size}nt__plus.bw", wdir / f"{size}nt__minus.bw", size,
                   wdir / "logs" / f"{size}nt.log")
    res = _run(_srna_shell(TRACKS, "track_srna").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    assert sorted(p.name for p in wdir.iterdir()) == sorted(["logs", f"{size}nt__plus.bw", f"{size}nt__minus.bw"])

    merged = tmp_path / "merged"
    _merged_srna(tmp_path, bam, sizes, size, merged)
    for s in ("plus", "minus"):
        assert _bedgraph(wdir / f"{size}nt__{s}.bw") == _bedgraph(merged / f"{s}.bw"), s
    if size == 21:
        assert "chr1\t49\t70\t3" in _bedgraph(wdir / "21nt__minus.bw")


@need_srna
@pytest.mark.parametrize("rule", ["track_srna", "track_merged_srna"])
@pytest.mark.parametrize("size, strand, other, region", [
    (24, "plus", "minus", "chr1\t79\t103\t"),
    (23, "minus", "plus", "chr1\t299\t322\t")])
def test_srna_tracks_keep_a_size_with_reads_on_one_strand(tmp_path, rule, size, strand, other, region):
    """ShortTracks writes no bigwig for a strand with no reads at a size: the
    strand that has reads keeps them, and the other is an all-zero track."""
    bam, sizes = _condensed_bam(tmp_path), _sizes(tmp_path)
    out = tmp_path / "w"
    if rule == "track_srna":
        (out / "logs").mkdir(parents=True)
        ns = _srna_job(bam, sizes, out / "plus.bw", out / "minus.bw", size, out / "logs" / "t.log")
        res = _run(_srna_shell(TRACKS, rule).format(**ns), tmp_path)
        assert res.returncode == 0, res.stdout + res.stderr
    else:
        _merged_srna(tmp_path, bam, sizes, size, out)
    # the read's span carries signal (ShortTracks scales to reads per million)
    hit = [line for line in _bedgraph(out / f"{strand}.bw").splitlines()
           if line.startswith(region)]
    assert hit and float(hit[0].split("\t")[3]) > 0
    assert all(line.endswith("\t0") for line in _bedgraph(out / f"{other}.bw").splitlines())


need_star = pytest.mark.skipif(not all(shutil.which(t) for t in
                                       ("STAR", "samtools", "bedSort", "bedGraphToBigWig", "bigWigToBedGraph")),
                               reason="STAR, samtools, bedSort or the UCSC tools not on PATH")


def _composed_shell(name):
    """A shell built from parts (track_rna_*: + STAR_SIGNAL +), evaluated as
    Snakemake sees it."""
    body = _rule(TRACKS, name)
    expr = body[body.index("shell:\n") + len("shell:\n"):]
    signal = re.search(r'^STAR_SIGNAL = (""".*?""")', TRACKS, re.M | re.S).group(1)
    return eval(expr, {"STAR_SIGNAL": ast.literal_eval(signal)})


def _star_bam(tmp_path):
    # Single-end reads, unique (NH:1) and a multi-mapper (NH:2) on both strands
    reads = [("a", 0, 10, 1), ("b", 16, 30, 1), ("c", 0, 100, 2), ("c", 256, 300, 2),
             ("d", 16, 400, 1)]
    sam = tmp_path / "r.sam"
    sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n" + "".join(
        f"{n}\t{flag}\tchr1\t{pos}\t255\t30M\t*\t0\t0\t{'A' * 30}\t{'I' * 30}\tNH:i:{nh}\n"
        for n, flag, pos, nh in sorted(reads, key=lambda r: r[2])))
    bam = tmp_path / "final.bam"
    subprocess.run([shutil.which("samtools"), "view", "-b", "-o", str(bam), str(sam)], check=True)
    return bam


@need_star
@pytest.mark.parametrize("multimap,strandedness", [("multiple", "reverse"), ("unique", "forward")])
def test_rna_tracks_match_the_results_rules(tmp_path, multimap, strandedness):
    bam, sizes = _star_bam(tmp_path), _sizes(tmp_path)
    params = SimpleNamespace(param_bg="--outWigType bedGraph", strandedness=strandedness,
                             multimap=multimap, sample_name="S")
    wdir = tmp_path / "w"
    (wdir / "logs").mkdir(parents=True)
    ns = dict(input=SimpleNamespace(bam=bam, chrom_sizes=sizes), threads=1, params=params, BG2BW=BG2BW,
              output=SimpleNamespace(plus=wdir / "plus.bw", minus=wdir / "minus.bw"),
              log=wdir / "logs" / "stranded.log")
    res = _run(_composed_shell("track_rna_stranded").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    ns.update(output=wdir / "unstranded.bw", log=wdir / "logs" / "unstranded.log")
    res = _run(_composed_shell("track_rna_unstranded").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    assert sorted(p.name for p in wdir.iterdir()) == ["logs", "minus.bw", "plus.bw", "unstranded.bw"]

    out = tmp_path / "results"
    tracks = out / "RNA" / "tracks"
    tracks.mkdir(parents=True)
    old = dict(input=SimpleNamespace(bamfile=bam, chrom_sizes=sizes), threads=1, params=params,
               config={"output_dir": str(out)}, log=tmp_path / "old.log", SCRIPTS_FOLDER=SCRIPTS_FOLDER,
               output=SimpleNamespace(bw_plus=tracks / "S__plus.bw", bw_minus=tracks / "S__minus.bw",
                                      bw_unstranded=tracks / "S__unstranded.bw"))
    for rule in ("track_merged_rna_stranded", "track_merged_rna_unstranded"):
        res = _run(_shell((RULES / "RNAseq.smk").read_text(), rule).format(**old), tmp_path)
        assert res.returncode == 0, res.stdout + res.stderr
    for s in ("plus", "minus", "unstranded"):
        assert _bedgraph(wdir / f"{s}.bw") == _bedgraph(tracks / f"S__{s}.bw"), s
    assert _bedgraph(wdir / "plus.bw") != _bedgraph(wdir / "minus.bw")


@pytest.mark.parametrize("params,want", [
    ("--scaleFactorsMethod None --normalizeUsing CPM --extendReads 150", "--normalizeUsing CPM --extendReads 150"),
    ("--operation=log2 --pseudocount 1 1 --normalizeUsing RPKM --scaleFactorsMethod None --smoothLength 5",
     "--normalizeUsing RPKM --smoothLength 5"),
    ("--extendReads", "--extendReads --normalizeUsing CPM"), ("", "--normalizeUsing CPM"),
    ("--scaleFactorsMethod SES --normalizeUsing None", "--normalizeUsing CPM")])
def test_coverage_options_of_a_chip_replicate(params, want):
    """chip_tracks.params are bamCompare's: a replicate's own track takes those
    bamCoverage has, and is always normalised for depth, but by choice."""
    assert coverage_options(params) == want


need_deeptools = pytest.mark.skipif(not all(shutil.which(t) for t in
                                            ("bamCoverage", "alignmentSieve", "samtools", "bigWigToBedGraph")),
                                    reason="deeptools, samtools or bigWigToBedGraph not on PATH")
ATAC = (RULES / "ATACseq.smk").read_text()


def _coverage_bam(tmp_path):
    reads = [(0, 10), (16, 40), (0, 100), (16, 300), (0, 310)]
    sam = tmp_path / "a.sam"
    sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n" + "".join(
        f"r{i}\t{flag}\tchr1\t{pos}\t42\t50M\t*\t0\t0\t{'A' * 50}\t{'I' * 50}\n"
        for i, (flag, pos) in enumerate(reads)))
    bam = tmp_path / "final.bam"
    subprocess.run([shutil.which("samtools"), "view", "-b", "-o", str(bam), str(sam)], check=True)
    subprocess.run([shutil.which("samtools"), "index", str(bam)], check=True)
    return bam


@need_deeptools
@pytest.mark.parametrize("env", ["ChIP", "ATAC"])
def test_coverage_track_matches_the_results_rules(tmp_path, env):
    """track_coverage: a plain bamCoverage call for ChIP; for ATAC, after the
    Tn5 shift, as atac_shift_bam then track_merged_atac. The reads are
    single-end: none is lost."""
    bam = _coverage_bam(tmp_path)
    extra = "--normalizeUsing RPKM" if env == "ATAC" else ""
    wdir = tmp_path / "w"
    (wdir / "logs").mkdir(parents=True)
    ns = dict(input=SimpleNamespace(bam=bam, bai=f"{bam}.bai"), output=wdir / "coverage.bw", threads=1,
              params=SimpleNamespace(shift="true" if env == "ATAC" else "false", binsize=10, extra=extra),
              ATAC_SHIFT_SCRIPT=SCRIPTS / "atac_shift.sh",
              log=wdir / "logs" / "coverage.log")
    res = _run(_shell(TRACKS, "track_coverage").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    assert sorted(p.name for p in wdir.iterdir()) == ["coverage.bw", "logs"]

    old = tmp_path / "old"
    old.mkdir()
    if env == "ChIP":
        res = _run(f'bamCoverage -b "{bam}" -o "{old / "c.bw"}" -bs 10 -p 1', tmp_path)
    else:
        shifted = old / "shifted.bam"
        ns = dict(input=SimpleNamespace(bamfile=bam), output=SimpleNamespace(shifted_bam=shifted),
                  ATAC_SHIFT_SCRIPT=SCRIPTS / "atac_shift.sh",
                  params=SimpleNamespace(sample_name="S", file_type="final"), threads=1, log=old / "s.log")
        res = _run(_shell(ATAC, "atac_shift_bam").format(**ns), tmp_path)
        assert res.returncode == 0, res.stdout + res.stderr
        ns = dict(input=SimpleNamespace(bamfile=shifted), output=SimpleNamespace(bigwig=old / "c.bw"),
                  params=SimpleNamespace(binsize=10, params=extra), threads=1, log=old / "c.log")
        res = _run(_shell(ATAC, "track_merged_atac").format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    assert _bedgraph(wdir / "coverage.bw") == _bedgraph(old / "c.bw")
    assert any(float(line.split("\t")[3]) > 0 for line in _bedgraph(old / "c.bw").splitlines())
