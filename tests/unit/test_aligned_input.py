"""Aligned BAM input (aligned_bams): workflow/scripts/aligned_input.py, and
the shell text of fetch_aligned_input, import_bam and import_bismark_bam
(sample_tree.smk) run on small BAM files: a local file and one served over
HTTP, sorted and unsorted inputs, sRNA tagging for ShortStack,
Bismark BAMs, and every refusal (an unaligned file, another reference, a
layout that disagrees, a non-Bismark BAM for mC).
"""

import ast
import gzip
import functools
import http.server
import re
import shlex
import shutil
import subprocess
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow"))
from scripts import aligned_input as ai  # noqa: E402

TREE = (REPO / "workflow" / "rules" / "sample_tree.smk").read_text()
ENV_SETUP = (REPO / "workflow" / "rules" / "environment_setup.smk").read_text()
SCRIPT = REPO / "workflow" / "scripts" / "aligned_input.py"
MINCOV = REPO / "workflow" / "scripts" / "shortstack_mincov.py"
SAMTOOLS = shutil.which("samtools")
need_samtools = pytest.mark.skipif(SAMTOOLS is None, reason="samtools not on PATH")

REF = [("chr1", 1000), ("chr2", 500)]
SEQ = "ACGTACGTACGTACGTACGT"
QUAL = "I" * 20
BISMARK = "\tXM:Z:" + "." * 20 + "\tXR:Z:CT\tXG:Z:CT"


# --- the module ----------------------------------------------------------------

def test_is_bam():
    assert ai.is_bam("/data/x.bam")
    assert ai.is_bam("https://h/x.BAM?sig=1")
    assert ai.is_bam("s3://b/run.bam.1")
    assert not ai.is_bam("x.sam")
    assert not ai.is_bam("a_R1.fq.gz,a_R2.fq.gz")
    assert not ai.is_bam("SRR123")
    assert not ai.is_bam("x.bed.gz")


def _row(assay, files, sid="S"):
    return {"Sample_ID": sid, "Assay": assay, "Read_files": files}


def test_sheet_errors():
    rows = [_row("ChIP", "a.bam"), _row("RNAseq", "b.bam"), _row("dmC", "m.bam"),
            _row("dmC", "c.bedmethyl.gz")]
    assert ai.sheet_errors(rows, True, ("dmC",)) == []
    # reads under aligned_bams, alignments without it
    assert "must be one aligned BAM file" in ai.sheet_errors([_row("ATAC", "r.fq.gz")], True, ("dmC",))[0]
    err = ai.sheet_errors([_row("sRNA", "a.bam")], False, ("dmC",))
    assert len(err) == 1 and "aligned_bams: true" in err[0] and "samtools fastq" in err[0]
    # dmC: its modBAM either way
    assert ai.sheet_errors([_row("dmC", "m.bam")], False, ("dmC",)) == []
    # one file
    assert "single BAM file" in ai.sheet_errors([_row("ChIP", "a.bam+b.bam")], True, ("dmC",))[0]


def test_one_bam_names_one_genome():
    """A BAM is aligned to one reference: a sheet row naming several genomes
    (one row per genome here) is refused; one row per genome, each with its
    own BAM, is not."""
    rows = [dict(_row("ChIP", "a.bam"), Genome="B73"), dict(_row("ChIP", "a.bam"), Genome="W22")]
    err = ai.sheet_errors(rows, True, ("dmC",))
    assert len(err) == 1 and "must name one Genome, not B73, W22" in err[0]
    rows[1]["Read_files"] = "b.bam"
    assert ai.sheet_errors(rows, True, ("dmC",)) == []


def test_uppercase_bam_is_parsed_as_checked():
    """is_bam reads the extension in any case; so does the sheet parser."""
    from scripts.sample_sheet import get_seq_id_and_path
    assert ai.is_bam("/d/S1.BAM")
    assert get_seq_id_and_path("/d/S1.BAM", "SE") == ("S1", "/d/S1.BAM")
    assert get_seq_id_and_path("https://h/m.BedMethyl.gz", "SE") == ("m", "https://h/m.BedMethyl.gz")


def _sam(refs=REF, sort="coordinate", records=(), sq=True):
    head = f"@HD\tVN:1.6\tSO:{sort}\n"
    if sq:
        head += "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in refs)
    return head + "".join(r + "\n" for r in records)


def _rec(name, flag, chrom, pos, tags="", mate="*", mpos=0):
    cig = "*" if flag & 4 else "20M"
    return f"{name}\t{flag}\t{chrom}\t{pos}\t60\t{cig}\t{mate}\t{mpos}\t0\t{SEQ}\t{QUAL}{tags}"


SE_RECS = [_rec("a", 0, "chr2", 300), _rec("b", 16, "chr1", 50), _rec("c", 0, "chr1", 10)]
PE_RECS = [_rec("p", 99, "chr1", 10, mate="=", mpos=200), _rec("q", 99, "chr1", 30, mate="=", mpos=230),
           _rec("p", 147, "chr1", 200, mate="=", mpos=10), _rec("q", 147, "chr1", 230, mate="=", mpos=30)]


@need_samtools
def test_read_local_header(tmp_path):
    sam = tmp_path / "x.sam"
    sam.write_text(_sam(records=SE_RECS))
    bam = tmp_path / "x.bam"
    subprocess.run([SAMTOOLS, "view", "-b", "-o", str(bam), str(sam)], check=True)
    assert ai.header_references(ai.read_local_header(bam)) == dict(REF)
    gz = tmp_path / "x.fq.gz"
    subprocess.run(["bash", "-c", f"echo hi | gzip > {gz}"], check=True)
    # a SAM named .bam, a gzip file that is no BAM, an empty file
    empty = tmp_path / "e.bam"
    empty.write_bytes(b"")
    for path in (sam, gz, empty):
        with pytest.raises(ValueError, match="not a BAM"):
            ai.read_local_header(path)


def test_header_errors(tmp_path):
    fai = tmp_path / "g.fa.fai"
    fai.write_text("".join(f"{n}\t{ln}\t0\t60\t61\n" for n, ln in REF))
    assert ai.header_errors(_sam(), "S", str(fai)) == []
    assert ai.header_errors(_sam(), "S") == []
    assert "no @SQ line" in ai.header_errors(_sam(sq=False), "S", str(fai))[0]
    # another reference: a name it lacks, one more, another length
    err = ai.header_errors(_sam(refs=[("chr1", 999), ("chrM", 10)]), "S", str(fai))[0]
    assert "not aligned to this genome's reference" in err
    assert "chrM" in err and "chr2" in err and "chr1 (999 vs 1000)" in err


def test_record_errors():
    assert ai.record_errors(SE_RECS, "SE", "coverage", "S") == []
    assert ai.record_errors(PE_RECS, "PE", "coverage", "S") == []
    assert "no mapped read" in ai.record_errors([_rec("u", 4, "*", 0)], "SE", "coverage", "S")[0]
    assert "Read_layout is PE" in ai.record_errors(SE_RECS, "PE", "coverage", "S")[0]
    assert "Read_layout is SE" in ai.record_errors(PE_RECS, "SE", "coverage", "S")[0]
    err = ai.record_errors(SE_RECS, "SE", "bismark", "S")
    assert len(err) == 1 and "XM, XR, XG" in err[0]
    tagged = [r + BISMARK for r in SE_RECS]
    assert ai.record_errors(tagged, "SE", "bismark", "S") == []


# --- the rules' shell text ----------------------------------------------------

def _rule(name):
    start = TREE.index(f"rule {name}:")
    nxt = re.search(r"^(?:rule|checkpoint|def|[A-Z_]+ = |# ---) ", TREE[start + 1:], re.M)
    return TREE[start:start + 1 + nxt.start()] if nxt else TREE[start:]


def _constant(name):
    return ast.literal_eval(re.search(rf'^{name} = ("""(?:.*?)""")', TREE, re.M | re.S).group(1))


CURL_RETRY = " ".join(re.findall(r'"([^"]*)"', re.search(
    r'^CURL_RETRY = \((.*?)\)$', ENV_SETUP, re.M | re.S).group(1)))


def _shell(name):
    """The shell text as Snakemake sees it (the string expression after
    shell:, its indented lines, IMPORT_CHECKS joined in)."""
    body = _rule(name)
    lines = []
    for line in body[body.index("shell:\n") + len("shell:\n"):].splitlines():
        if line and not line.startswith(" "):
            break
        lines.append(line)
    return eval("\n".join(lines).strip(), {"IMPORT_CHECKS": _constant("IMPORT_CHECKS")})


class Q(str):
    """A value formatted as Snakemake's {x:q} formats it."""
    def __format__(self, spec):
        return shlex.quote(str(self)) if spec == "q" else format(str(self), spec)


def _run(cmd, cwd):
    path = f"{Path(SAMTOOLS).parent}:{Path(sys.executable).parent}:/usr/bin:/bin"
    return subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                          text=True, cwd=cwd, env={"PATH": path, "TMPDIR": str(cwd)})


def _write(tmp_path, name, text):
    sam = tmp_path / f"{name}.sam"
    sam.write_text(text)
    out = tmp_path / f"{name}.bam"
    subprocess.run([SAMTOOLS, "view", "-b", "-o", str(out), str(sam)], check=True)
    sam.unlink()
    return out


def _fai(tmp_path):
    fai = tmp_path / "g.fa.fai"
    fai.write_text("".join(f"{n}\t{ln}\t0\t60\t61\n" for n, ln in REF))
    return fai


def _fetch(tmp_path, source):
    out = tmp_path / "cache" / "aligned_input.bam"
    out.parent.mkdir(exist_ok=True)
    ns = dict(output=out, params=SimpleNamespace(source=Q(source)),
              log=tmp_path / "fetch.log", CURL_RETRY=CURL_RETRY)
    return _run(_shell("fetch_aligned_input").format(**ns), tmp_path), out


def _import(tmp_path, rule, inp, kind, layout):
    out = tmp_path / "imp"
    out.mkdir(exist_ok=True)
    output = SimpleNamespace(bam=out / "final.bam", bai=out / "final.bam.bai",
                             metrics_flag=out / "flagstat.txt")
    ns = dict(input=SimpleNamespace(bam=inp, fai=_fai(tmp_path)), output=output,
              params=SimpleNamespace(kind=kind, layout=layout), wildcards=SimpleNamespace(uid="s0000", genome="g"),
              threads=1, log=tmp_path / "import.log", ALIGNED_INPUT=SCRIPT,
              DMC_PLACE=_constant("DMC_PLACE"))
    return _run(_shell(rule).format(**ns), tmp_path), output


def _view(bam, *args):
    return subprocess.run([SAMTOOLS, "view", *args, str(bam)], capture_output=True,
                          text=True, check=True).stdout


@need_samtools
def test_fetch_links_a_local_file(tmp_path):
    bam = _write(tmp_path, "in", _sam(records=SE_RECS))
    res, out = _fetch(tmp_path, str(bam))
    assert res.returncode == 0, res.stdout + res.stderr
    assert out.is_symlink() and out.resolve() == bam.resolve()
    res, _ = _fetch(tmp_path, str(tmp_path / "missing.bam"))
    assert res.returncode != 0 and "aligned input not found" in res.stdout


class _Server:
    def __init__(self, root):
        handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(root))
        handler.log_message = lambda *a: None
        self.httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        self.port = self.httpd.server_address[1]
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()

    def stop(self):
        self.httpd.shutdown()


@need_samtools
@pytest.mark.skipif(shutil.which("curl") is None, reason="curl not on PATH")
def test_fetch_downloads_a_url_into_a_file(tmp_path):
    served = tmp_path / "srv"
    served.mkdir()
    bam = _write(served, "in", _sam(records=SE_RECS))
    srv = _Server(served)
    try:
        res, out = _fetch(tmp_path, f"http://127.0.0.1:{srv.port}/in.bam")
        assert res.returncode == 0, res.stdout + res.stderr
        assert not out.is_symlink() and out.read_bytes() == bam.read_bytes()
        # a truncated file fails samtools quickcheck
        (served / "cut.bam").write_bytes(bam.read_bytes()[:40])
        res, _ = _fetch(tmp_path, f"http://127.0.0.1:{srv.port}/cut.bam")
        assert res.returncode != 0
    finally:
        srv.stop()


@need_samtools
def test_import_places_a_sorted_bam(tmp_path):
    bam = _write(tmp_path, "in", _sam(records=sorted(SE_RECS, key=lambda r: (r.split("\t")[2], int(r.split("\t")[3])))))
    link = tmp_path / "aligned_input.bam"
    link.symlink_to(bam)
    res, out = _import(tmp_path, "import_bam", link, "coverage", "SE")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "used as it is" in res.stdout
    assert out.bam.is_symlink() and out.bam.resolve() == bam.resolve()
    assert out.bai.exists() and "3 + 0 mapped" in out.metrics_flag.read_text()


@need_samtools
@pytest.mark.parametrize("sort", ["unsorted", "queryname"])
def test_import_sorts_an_unsorted_bam(tmp_path, sort):
    inp = _write(tmp_path, "in", _sam(sort=sort, records=SE_RECS))
    res, out = _import(tmp_path, "import_bam", inp, "rna", "SE")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "Sorting by coordinate" in res.stdout and not out.bam.is_symlink()
    assert "SO:coordinate" in _view(out.bam, "-H")
    assert [l.split("\t")[0] for l in _view(out.bam).splitlines()] == ["c", "b", "a"]


@need_samtools
def test_import_tags_srna_for_shortstack(tmp_path):
    shortstack = _rec("lib_Cd1_5", 0, "chr1", 5, tags="\tXW:i:5")
    inp = _write(tmp_path, "in", _sam(sort="unsorted", records=SE_RECS + [shortstack]))
    res, out = _import(tmp_path, "import_bam", inp, "srna", "SE")
    assert res.returncode == 0, res.stdout + res.stderr
    recs = [l.split("\t") for l in _view(out.bam).splitlines()]
    assert all(any(f.startswith("XW:i:") for f in r[11:]) for r in recs)
    names = {r[0] for r in recs}
    assert "lib_Cd1_5" in names                                   # left as it was
    assert all(re.fullmatch(r"[abc]_Cd\d+_1", n) for n in names - {"lib_Cd1_5"})
    # ShortStack's read count (shortstack_mincov.py counts it as ShortStack
    # does): one per tagged alignment, plus the condensed record's 5
    # gives 1e6 / reads at the default mincov of 1 on so few reads
    mincov = subprocess.run([sys.executable, str(MINCOV), "", str(out.bam)],
                            capture_output=True, text=True, check=True,
                            env={"PATH": f"{Path(SAMTOOLS).parent}:/usr/bin:/bin"})
    assert float(mincov.stdout) == 1e6 / 8


@need_samtools
@pytest.mark.parametrize("records, layout, message", [
    ([_rec("u", 4, "*", 0)], "SE", "has no mapped read"),
    (SE_RECS, "PE", "Read_layout is PE"),
    (PE_RECS, "SE", "Read_layout is SE"),
])
def test_import_refuses_reads_that_disagree(tmp_path, records, layout, message):
    inp = _write(tmp_path, "in", _sam(sort="unsorted", records=records))
    res, out = _import(tmp_path, "import_bam", inp, "coverage", layout)
    assert res.returncode != 0 and message in res.stdout + res.stderr
    assert not out.bam.exists()


@need_samtools
@pytest.mark.parametrize("refs, sq, message", [
    ([("chr1", 999), ("chr2", 500)], True, "chr1 (999 vs 1000)"),
    ([("chr1", 1000)], True, "reference sequence(s) missing (chr2)"),
    (REF, False, "has no @SQ line"),
])
def test_import_refuses_another_reference(tmp_path, refs, sq, message):
    records = [_rec("u", 4, "*", 0)] if not sq else [_rec("a", 0, "chr1", 10)]
    inp = _write(tmp_path, "in", _sam(refs=refs, sort="unsorted", records=records, sq=sq))
    res, out = _import(tmp_path, "import_bam", inp, "coverage", "SE")
    assert res.returncode != 0 and message in res.stdout + res.stderr
    assert not out.bam.exists()


@need_samtools
def test_import_bismark_name_sorts_a_coordinate_sorted_pair(tmp_path):
    inp = _write(tmp_path, "in", _sam(records=[r + BISMARK for r in PE_RECS]))
    res, out = _import(tmp_path, "import_bismark_bam", inp, "bismark", "PE")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "sorting by name" in res.stdout
    names = [l.split("\t")[0] for l in _view(out.bam).splitlines()]
    assert names == ["p", "p", "q", "q"]           # mates next to each other


@need_samtools
def test_import_bismark_keeps_a_single_end_bam(tmp_path):
    inp = _write(tmp_path, "in", _sam(records=[r + BISMARK for r in SE_RECS]))
    res, out = _import(tmp_path, "import_bismark_bam", inp, "bismark", "SE")
    assert res.returncode == 0, res.stdout + res.stderr
    # a downloaded input is hard-linked (DMC_PLACE), never copied
    assert "used as it is" in res.stdout and out.bam.samefile(inp)
    assert [l.split("\t")[0] for l in _view(out.bam).splitlines()] == ["a", "b", "c"]


@need_samtools
def test_import_bismark_refuses_another_aligner(tmp_path):
    inp = _write(tmp_path, "in", _sam(records=SE_RECS))
    res, out = _import(tmp_path, "import_bismark_bam", inp, "bismark", "SE")
    assert res.returncode != 0 and "mC alignments must come from Bismark" in res.stdout + res.stderr
    assert not out.bam.exists()


# --- SAM files: refused for every assay --------------------------------------

HEADER = "Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\tPeak_type"


@pytest.mark.parametrize("assay, files", [("ChIP", "/d/x.sam"), ("dmC", "https://h/x.SAM?s=1"),
                                          ("RNAseq", "/d/x.sam")])
def test_check_table_refuses_sam(tmp_path, assay, files):
    from scripts.sample_sheet import read_sample_sheet
    from scripts.samplefile_validation import check_table
    ip = "H3" if assay == "ChIP" else ""
    sheet = tmp_path / "s.tsv"
    sheet.write_text(f"{HEADER}\n{assay}\tg\tgenotype:WT\trep1\t{files}\tSE\t{ip}\t\t\n")
    with pytest.raises(ValueError, match=r"SAM files are not accepted; convert to BAM"):
        check_table(read_sample_sheet(str(sheet)), check_paths=False)


def test_builder_checks_rows_against_aligned_bams():
    """The builder warns where the pipeline's sheet_errors would stop the run,
    and checks again when the toggle changes."""
    builder = (REPO / "tools" / "epicc-builder.html").read_text()
    assert "is on (Input Options), so Read_files must be one aligned BAM" in builder
    assert "which the pipeline reads only with 'Aligned BAMs already available?' on" in builder
    assert 'alignedRow.querySelector("input").addEventListener("change", function() { scheduleValidation(); });' in builder


def test_builder_imports_aligned_bams_as_a_switch():
    """The pipeline reads aligned_bams as a switch (a quoted "false" is off):
    so does the builder's options import, which then checks the sheet again."""
    builder = (REPO / "tools" / "epicc-builder.html").read_text()
    assert "!!cfg.aligned_bams" not in builder
    assert '"motifs", "motifs_allreps", "use_node_tmpdir", "aligned_bams"].forEach' in builder
    assert "buildConfigForm();\n  scheduleValidation();" in builder


def test_builder_refuses_sam_as_the_pipeline_does():
    builder = (REPO / "tools" / "epicc-builder.html").read_text()
    assert "': SAM files are not accepted; convert to BAM (samtools view -b -o file.bam file.sam)" in builder
    src = (REPO / "workflow" / "scripts" / "samplefile_validation.py").read_text()
    assert ("SAM files are not accepted; convert \"\n                    f\"to BAM "
            "(samtools view -b -o file.bam file.sam)") in src


# --- the record check reads from samtools itself ------------------------------

@need_samtools
def test_first_records_stops_samtools_with_sigpipe_ignored(tmp_path):
    """A BAM with more mapped reads than the check reads: samtools is
    stopped, not left to die of SIGPIPE, so an ignored SIGPIPE (samtools then
    exits 1 on EPIPE) is no failure; a corrupt BAM still is."""
    recs = [_rec(f"r{i}", 0, "chr1", 1 + i % 900) for i in range(ai.RECORD_SAMPLE * 3)]
    bam = _write(tmp_path, "big", _sam(sort="unsorted", records=recs))
    script = ("import signal, sys; signal.signal(signal.SIGPIPE, signal.SIG_IGN); "
              f"sys.path.insert(0, {str(REPO / 'workflow')!r}); "
              "from scripts import aligned_input as ai; "
              f"print(len(ai.first_records({str(bam)!r})))")
    res = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True,
                         env={"PATH": f"{Path(SAMTOOLS).parent}:/usr/bin:/bin"})
    assert res.returncode == 0 and res.stdout.strip() == str(ai.RECORD_SAMPLE), res.stderr
    # cut inside the records the check reads (past them, it never reads the cut)
    cut = tmp_path / "cut.bam"
    cut.write_bytes(bam.read_bytes()[:len(bam.read_bytes()) // 3])
    res = subprocess.run([sys.executable, str(SCRIPT), "records", "SE", "coverage", "S", str(cut)],
                         capture_output=True, text=True,
                         env={"PATH": f"{Path(SAMTOOLS).parent}:/usr/bin:/bin"})
    assert res.returncode == 1 and "samtools view failed" in res.stderr


def test_first_records_with_a_chatty_samtools(tmp_path):
    """samtools writing far more than a pipe holds to stderr before its
    records, and a byte that is no UTF-8 in one: read all the same (stderr
    goes to a file; the text is decoded leniently). A failure still shows
    samtools' message."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    fake = bindir / "samtools"
    fake.write_text("#!/bin/bash\n"
                    "head -c 300000 /dev/zero | tr '\\0' w >&2\n"
                    "printf 'r1\\t0\\tchr1\\t1\\t60\\t2M\\t*\\t0\\t0\\tAC\\tII\\tCO:Z:\\xff\\n'\n"
                    "[[ -n \"${FAIL:-}\" ]] && { echo 'broken file' >&2; exit 1; }\n"
                    "exit 0\n")
    fake.chmod(0o755)
    script = (f"import sys; sys.path.insert(0, {str(REPO / 'workflow')!r}); "
              "from scripts import aligned_input as ai; "
              "print(ai.record_errors(ai.first_records('x.bam'), 'SE', 'coverage', 'S'))")
    env = {"PATH": f"{bindir}:/usr/bin:/bin"}
    res = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True,
                         env=env, timeout=30)
    assert res.returncode == 0 and res.stdout.strip() == "[]", res.stderr[-500:]
    res = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True,
                         env=dict(env, FAIL="1"), timeout=30)
    assert res.returncode != 0 and "broken file" in res.stderr


# --- cluster_srna_bam's shell, ShortStack stood in for ---------------------------

# What the rule needs of ShortStack: --version, and a --bamfile run that
# indexes the BAM beside it and writes Results.txt into --outdir. The real
# one was checked on this route by hand (same clusters as an untagged BAM).
SHORTSTACK_STUB = """#!/bin/bash
[[ "$1" == --version ]] && {{ echo "ShortStack 4.1.2"; exit 0; }}
args=" $* "
bam=$(sed -E 's/.* --bamfile ([^ ]+) .*/\\1/' <<< "$args")
out=$(sed -E 's/.* --outdir ([^ ]+) .*/\\1/' <<< "$args")
mincov=$(sed -E 's/.* --mincov ([^ ]+) .*/\\1/' <<< "$args")
mkdir -p "$out"
samtools index -c "$bam"
printf 'Locus\\tName\\n# mincov %s bam %s\\n' "$mincov" "$(basename "$bam")" > "$out/Results.txt"
echo log > "$out/Log.txt"
"""


@need_samtools
def test_cluster_srna_bam_shell(tmp_path):
    imp = tmp_path / "imp"
    imp.mkdir()
    inp = _write(tmp_path, "in", _sam(sort="unsorted", records=SE_RECS))
    res, out = _import(tmp_path, "import_bam", inp, "srna", "SE")
    assert res.returncode == 0, res.stdout + res.stderr
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "ShortStack").write_text(SHORTSTACK_STUB.format())
    (bindir / "ShortStack").chmod(0o755)
    kdir = out.bam.parent / "k0000"
    kdir.mkdir()
    ns = dict(input=SimpleNamespace(bam=out.bam, fasta=tmp_path / "g.fa", indices=[]),
              output=SimpleNamespace(bam=kdir / "condensed.bam", csi=kdir / "condensed.bam.csi",
                                     results=kdir / "Results.txt"),
              params=SimpleNamespace(options=Q("--dicermin 20"), dn_mirna="--dn_mirna"),
              wildcards=SimpleNamespace(uid="s0000", genome="g"), threads=1,
              log=tmp_path / "cluster.log", SHORTSTACK_MINCOV=MINCOV)
    path = f"{bindir}:{Path(SAMTOOLS).parent}:{Path(sys.executable).parent}:/usr/bin:/bin"
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + _shell("cluster_srna_bam").format(**ns)],
                         capture_output=True, text=True, cwd=tmp_path, env={"PATH": path, "TMPDIR": str(tmp_path)})
    assert res.returncode == 0, res.stdout + res.stderr
    # ShortStack ran on the import, under the UID, with the cutoff of
    # shortstack_mincov.py (3 reads: 1e6 / 3)
    results = (kdir / "Results.txt").read_text()
    assert "bam s0000.bam" in results and f"mincov {1e6 / 3}" in results
    # the import is the condensed BAM, indexed; the rest of ShortStack's output
    # sits in shortstack/, and no scratch is left
    assert (kdir / "condensed.bam").samefile(out.bam) and (kdir / "condensed.bam.csi").exists()
    assert (kdir / "shortstack" / "Log.txt").exists()
    assert not list(kdir.glob("work.*"))


# --- Bismark extraction from an imported BAM ----------------------------------

def _bismark_env():
    """The pipeline's mC env (bismark, bowtie2, samtools), built for the unit
    tests under .snakemake/conda (see test_diffpeaks.py for MAnorm). Only
    Bismark 3.x, which epibutton_mc.yaml pins: a checkout that ran older code
    may also hold a 0.x env, whose tools word their errors differently."""
    conda = REPO / ".snakemake" / "conda"
    if conda.is_dir():
        for p in sorted(conda.iterdir()):
            b = p / "bin"
            if not all((b / t).exists() for t in ("bismark", "bismark_methylation_extractor",
                                                  "bowtie2", "samtools")):
                continue
            try:
                version = subprocess.run([str(b / "bismark"), "--version"], capture_output=True,
                                         text=True, timeout=60).stdout
            except (OSError, subprocess.SubprocessError):
                continue
            if re.search(r"\bv?3\.\d+\.\d+", version):
                return b
    return None


BISMARK_BIN = _bismark_env()


@pytest.mark.skipif(BISMARK_BIN is None, reason="no conda env with Bismark under .snakemake/conda")
def test_extract_bismark_reads_an_imported_coordinate_sorted_pair(tmp_path):
    """A paired Bismark BAM, coordinate-sorted, imported (sorted by name) and
    extracted by extract_bismark's shell: the same CX report as from the BAM
    as Bismark wrote it. Without the name sort, the extractor refuses it."""
    import random
    env = {"PATH": f"{BISMARK_BIN}:{Path(sys.executable).parent}:/usr/bin:/bin", "TMPDIR": str(tmp_path)}
    run = lambda cmd: subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                                     text=True, cwd=tmp_path, env=env)
    random.seed(3)
    genome = "".join(random.choice("ACGT") for _ in range(8000))
    gdir = tmp_path / "g"
    gdir.mkdir()
    (gdir / "g.fa").write_text(f">chr1\n{genome}\n")
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    conv = lambda x: "".join("T" if c == "C" and (i + 1 == len(x) or x[i + 1] != "G") else c
                            for i, c in enumerate(x))
    with open(tmp_path / "r1.fq", "w") as f1, open(tmp_path / "r2.fq", "w") as f2:
        for i in range(800):
            st = random.randint(0, len(genome) - 300)
            top = conv(genome[st:st + 300])
            f1.write(f"@p{i}/1\n{top[:80]}\n+\n{'I' * 80}\n")
            f2.write(f"@p{i}/2\n{''.join(comp[c] for c in reversed(top))[:80]}\n+\n{'I' * 80}\n")
    # bismark 3.x writes into -o but does not create it; its output stays in
    # the setup's own output, for the message if a step fails
    res = run("bismark_genome_preparation g && samtools faidx g/g.fa && mkdir -p al && "
              "bismark --genome g -o al -1 r1.fq -2 r2.fq && "
              "samtools sort -o coord.bam al/r1_bismark_bt2_pe.bam")
    assert res.returncode == 0, (res.stdout + res.stderr)[-3000:]

    def extract(bam, name):
        xdir = tmp_path / name
        (xdir / "logs").mkdir(parents=True)
        ns = dict(input=SimpleNamespace(bam=bam, index=gdir / "Bisulfite_Genome"),
                  output=SimpleNamespace(cx_report=xdir / "CX_report.txt.gz",
                                         splitting_report=xdir / "splitting.txt",
                                         mbias_report=xdir / "mbias.txt"),
                  params=SimpleNamespace(layout="PE", options="", genome_folder=gdir, limthreads=1),
                  resources=SimpleNamespace(extract_buffer="none"), log=xdir / "logs" / "extract.log")
        return run(_shell("extract_bismark").format(**ns)), xdir

    # the import: final.bam in an import directory, as the rule names it
    edir = tmp_path / "e"
    edir.mkdir()
    ns = dict(input=SimpleNamespace(bam=tmp_path / "coord.bam", fai=gdir / "g.fa.fai"),
              output=SimpleNamespace(bam=edir / "final.bam", metrics_flag=edir / "flagstat.txt"),
              params=SimpleNamespace(kind="bismark", layout="PE"),
              wildcards=SimpleNamespace(uid="s0000", genome="g"), threads=1,
              log=tmp_path / "import.log", ALIGNED_INPUT=SCRIPT, DMC_PLACE=_constant("DMC_PLACE"))
    res = run(_shell("import_bismark_bam").format(**ns))
    assert res.returncode == 0, res.stdout + res.stderr
    assert "sorting by name" in res.stdout

    # as Bismark wrote it, and imported: one CX report
    final = tmp_path / "final.bam"
    final.symlink_to(tmp_path / "al" / "r1_bismark_bt2_pe.bam")
    res, ref = extract(final, "x_ref")
    assert res.returncode == 0, res.stdout + res.stderr
    res, imported = extract(edir / "final.bam", "x_imp")
    assert res.returncode == 0, res.stdout + res.stderr
    covered = lambda d: sorted(l for l in gzip.open(d / "CX_report.txt.gz", "rt")
                               if int(l.split("\t")[3]) + int(l.split("\t")[4]) > 0)
    assert covered(imported) and covered(imported) == covered(ref)
    # coordinate-sorted pairs as they were: refused
    coord = tmp_path / "c" / "final.bam"
    coord.parent.mkdir()
    coord.symlink_to(tmp_path / "coord.bam")
    res, _ = extract(coord, "x_coord")
    assert res.returncode != 0 and "coordinate-sorted" in res.stdout + res.stderr


# --- the stats row of an imported Bismark BAM ---------------------------------

MC_RULES = (REPO / "workflow" / "rules" / "mC.smk").read_text()

FLAGSTAT = """2000 + 0 in total (QC-passed reads + QC-failed reads)
2000 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
2000 + 0 mapped (100.00% : N/A)
2000 + 0 primary mapped (100.00% : N/A)
2000 + 0 paired in sequencing
"""


# samtools < 1.13 writes no "primary mapped" line
OLD_FLAGSTAT = "\n".join(l for l in FLAGSTAT.splitlines() if "primary" not in l) + "\n"


@pytest.mark.parametrize("flagstat_text", [FLAGSTAT, OLD_FLAGSTAT], ids=["samtools", "samtools<1.13"])
@pytest.mark.parametrize("layout, mapped", [("PE", "1000"), ("SE", "2000")])
def test_make_mc_stats_imported_shell(tmp_path, layout, mapped, flagstat_text):
    """No total or filtered read count (NA, which the plot leaves out),
    mapped reads from the import's flagstat (fragments for a pair, all of
    them unique), and the False_positive_rate from the CX report."""
    body = MC_RULES[MC_RULES.index("rule make_mc_stats_imported:"):]
    body = body[:body.index("\ndef ")]
    start = body.index('shell:\n        """') + len('shell:\n        ')
    shell = ast.literal_eval(body[start:body.rindex('"""') + 3])
    cx = tmp_path / "cx.txt.gz"
    with gzip.open(cx, "wt") as fh:
        fh.write("chr1\t10\t+\t3\t1\tCG\tCGA\nchr1\t11\t-\t0\t0\tCG\tCGT\n"
                 "ChrC\t5\t+\t1\t9\tCHH\tCAA\n")
    flagstat = tmp_path / "flagstat.txt"
    flagstat.write_text(flagstat_text)
    out = tmp_path / "stats.txt"
    ns = dict(input=SimpleNamespace(cx_report=cx, flagstat=flagstat), output=SimpleNamespace(stat_file=out),
              params=SimpleNamespace(sample_name="S__g", group="WT", levels="WT", sample_type="WGBS",
                                     replicate="rep1", ref_genome="g", controls=Q("Pt ChrC"),
                                     fp_method=Q("bisulfite non-conversion rate from"),
                                     per_fragment=2 if layout == "PE" else 1),
              log=tmp_path / "stats.log", MC_STATS_AWK=REPO / "workflow" / "scripts" / "mc_stats.awk")
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + shell.format(**ns)],
                         capture_output=True, text=True, env={"PATH": "/usr/bin:/bin"})
    assert res.returncode == 0, res.stdout + res.stderr
    header, row = [l.split("\t") for l in out.read_text().splitlines()]
    assert len(header) == len(row) == 15
    fields = dict(zip(header, row))
    assert fields["Total_reads"] == "NA" and fields["Passing_filtering"] == "NA"
    assert fields["All_mapped_reads"] == mapped and fields["Uniquely_mapped_reads"] == mapped
    assert float(fields["False_positive_rate"]) == 10.0
    assert fields["False_positive_source"] == "bisulfite non-conversion rate from ChrC"


def test_mc_stats_rules_split_imported_samples():
    """make_mc_stats_pe/se read Bismark's reports, which an imported BAM
    lacks: they leave imported samples (and dmC) to their own rules."""
    for rule in ("make_mc_stats_pe", "make_mc_stats_se"):
        body = MC_RULES[MC_RULES.index(f"rule {rule}:"):]
        body = body[:body.index("\nrule ")]
        assert "sample_name = _ALIGNED_MC_WC" in body, rule
    body = MC_RULES[MC_RULES.index("rule make_mc_stats_imported:"):]
    assert "sample_name = _IMPORTED_MC_WC" in body[:body.index("shell:")]
