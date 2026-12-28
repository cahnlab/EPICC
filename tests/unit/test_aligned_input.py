"""BAM inputs: workflow/scripts/aligned_input.py, and the shell text of
fetch_aligned_input, import_bam and import_bismark_bam (sample_tree.smk) run
on small BAM files: a local file and one served over HTTP, sorted and unsorted
inputs, sRNA tagging for ShortStack, Bismark BAMs, and every refusal (an
unaligned file, another reference, a layout that disagrees, a non-Bismark BAM
for mC).
"""

import ast
import os
import gzip
import functools
import http.server
import json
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
    """A BAM row names one file; BAMs and reads mix freely, for any assay."""
    rows = [_row("ChIP", "a.bam"), _row("RNAseq", "r.fq.gz"), _row("dmC", "m.bam"),
            _row("sRNA", "SRR1"), _row("dmC", "c.bedmethyl.gz")]
    assert ai.sheet_errors(rows, ("dmC",)) == []
    for files in ("a.bam+b.bam", "a.bam,b.bam"):
        err = ai.sheet_errors([_row("ChIP", files)], ("dmC",))
        assert len(err) == 1 and "single BAM file" in err[0]


def test_bam_route():
    """A sample already run keeps its route; a new one starts from its reads
    when its BAM is unaligned or force_bam_realign is on, else is imported
    (an unread header counts as aligned: the import checks it)."""
    for previous in ("import", "reads"):
        for aligned in (True, False, None):
            for force in (True, False):
                assert ai.bam_route(previous, aligned, force) == previous
    assert ai.bam_route(None, True, False) == "import"
    assert ai.bam_route(None, None, False) == "import"
    assert ai.bam_route(None, True, True) == "reads"
    assert ai.bam_route(None, False, False) == "reads"


def test_cache_route(tmp_path):
    """The route an earlier run took, from what it left in the cache: an
    import's flagstat (kept when keep_final_bams: false releases the BAM), or
    a trimming report; nothing for a run that failed before either."""
    assert ai.cache_route(tmp_path, "s1") is None
    imp = tmp_path / "s1" / "G" / "gabc12345"
    imp.mkdir(parents=True)
    (imp / "logs").mkdir()
    assert ai.cache_route(tmp_path, "s1") is None            # a failed import
    (imp / "flagstat.txt").write_text("x")
    assert ai.cache_route(tmp_path, "s1") == "import"
    bis = tmp_path / "s2" / "G" / "eabc12345"
    bis.mkdir(parents=True)
    (bis / "flagstat.txt").write_text("x")
    assert ai.cache_route(tmp_path, "s2") == "import"
    trim = tmp_path / "s3" / "tabc12345"
    trim.mkdir(parents=True)
    assert ai.cache_route(tmp_path, "s3") is None
    (trim / "trim_se.json").write_text("{}")
    assert ai.cache_route(tmp_path, "s3") == "reads"


def test_genome_errors():
    """An imported BAM names one genome: refused at startup otherwise, with
    the way out (--force-bam-realign for a new sample; for one imported
    before, its cache folder). On the reads route, several genomes are fine."""
    rows = [dict(_row("ChIP", "a.bam"), Genome="B73", uid="s1"),
            dict(_row("ChIP", "a.bam"), Genome="W22", uid="s1")]
    err = ai.genome_errors(rows, {"s1": ("import", None)}, ("dmC",))
    assert len(err) == 1 and "must name one Genome, not B73, W22" in err[0]
    assert "--force-bam-realign" in err[0]
    err = ai.genome_errors(rows, {"s1": ("import", "import")}, ("dmC",))
    assert "earlier run" in err[0] and "delete its sample cache folder (s1)" in err[0]
    assert ai.genome_errors(rows, {"s1": ("reads", None)}, ("dmC",)) == []
    # one row per genome, each with its own BAM
    rows[1].update(Read_files="b.bam", uid="s2")
    assert ai.genome_errors(rows, {"s1": ("import", None), "s2": ("import", None)}, ("dmC",)) == []


def test_kinds_record(tmp_path):
    path = tmp_path / ".epicc" / "bam_inputs.json"
    assert ai.load_kinds(path) == {}
    ai.save_kinds(str(path), {"s1": True, "s2": False})
    assert ai.load_kinds(path) == {"s1": True, "s2": False}
    path.write_text("not json")
    assert ai.load_kinds(path) == {}


BAM_NAMES = ["/d/x.bam", "/d/x.BAM", "https://h/x.Bam?sig=1", "https://h/x.bam#v2", "s3://b/x.bam.1",
             "https://h/x.BAM.12?sig=1", "s3://b/x.bam?versionId=1", "/d/12345_1#10.bam", "/run#1/what?/x.bam",
             "/d/x.fq.gz", "/x.bam#1/x.fq.gz", "https://h/x.bam.gz", "/d/x.bam.old", "/d/bam", "/d/x.1"]


def test_every_reader_of_a_bam_name_agrees(tmp_path):
    """The sheet check, the dmC route, the fetch script and the builder take the
    same names for a BAM as is_bam: a paired-end row may then name one file (one
    FASTQ is no pair, and a name of no known type is refused)."""
    from scripts.samplefile_validation import check_table
    from scripts.sample_sheet import read_sample_sheet, s3_uri_to_https
    want = {f: ai.is_bam(f) for f in BAM_NAMES}
    assert [f for f, bam in want.items() if bam] == BAM_NAMES[:9]

    def refused(name):
        sheet = tmp_path / "s.tsv"
        sheet.write_text(f"{HEADER}\nATAC\tg\tgenotype:WT\trep1\t{name}\tPE\t\t\t\n")
        try:
            check_table(read_sample_sheet(str(sheet)), check_paths=False)
        except ValueError as e:
            return "has only one path" in str(e) or f"Read_files '{name}' must be" in str(e)
        return False
    assert {f: not refused(f) for f in BAM_NAMES} == want

    snakefile = (REPO / "workflow" / "Snakefile").read_text()
    code = re.search(r"^def dmc_input_kind.*?\n    return [^\n]*\n", snakefile, re.S | re.M).group(0)
    scope = {"is_bam": ai.is_bam}
    exec(code, scope)
    assert {f: scope["dmc_input_kind"](f) == "modBAM" for f in BAM_NAMES} == want

    fetch = re.search(r"^is_bam\(\) \{.*?^\}", FETCH.read_text(), re.S | re.M).group(0)
    said = subprocess.run(["bash", "-c", fetch + '\nfor f in "$@"; do is_bam "$f" && echo yes || echo no; done',
                           "_", *map(s3_uri_to_https, BAM_NAMES)], capture_output=True, text=True, check=True).stdout.split()
    assert {f: s == "yes" for f, s in zip(BAM_NAMES, said)} == want


@pytest.mark.skipif(shutil.which("node") is None, reason="node not available")
def test_the_builder_reads_bam_names_as_the_pipeline_does():
    rows = [{"Sample_ID": f"s{i}", "Assay": "ATAC", "Genome": "g", "Levels": "genotype:WT", "Replicate_ID": f"r{i}",
             "Read_files": f, "Read_layout": "PE"} for i, f in enumerate(BAM_NAMES)]
    proc = subprocess.run(["node", str(REPO / "tests" / "unit" / "js" / "all_options_run.js")], text=True,
                          input=json.dumps({"builder": str(REPO / "tools" / "epicc-builder.html"),
                                            "cases": [{"sheet": rows}]}), capture_output=True)
    assert proc.returncode == 0, proc.stderr
    errors = json.loads(proc.stdout)["results"][0]["errors"]
    refused = {int(re.match(r"\[X\] Row #(\d+) ", e).group(1)) - 1 for e in errors
               if "has only one path" in e or "' must be an SRA run" in e}
    assert {f: i not in refused for i, f in enumerate(BAM_NAMES)} == {f: ai.is_bam(f) for f in BAM_NAMES}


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
    ns = dict(output=out, resources=SimpleNamespace(source=Q(source)),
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


def test_builder_force_bam_realign():
    """force_bam_realign is a toggle, read as a switch."""
    builder = (REPO / "tools" / "epicc-builder.html").read_text()
    assert 'buildToggleRow("Re-align BAM inputs from scratch?", "force_bam_realign"' in builder
    assert "cfg.force_bam_realign = configState.force_bam_realign;" in builder
    switches = builder[builder.index("function switchOptions()"):]
    assert '"force_bam_realign"' in switches[:switches.index("\n}\n")]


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
    Bismark 3.x, which epibutton_mc.yaml pins."""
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


def _rule_shell(text, name):
    body = text[text.index(f"rule {name}:"):]
    nxt = re.search(r"^(?:rule|def) ", body[1:], re.M)
    body = body[:1 + nxt.start()] if nxt else body
    start = body.index('shell:\n        """') + len('shell:\n        ')
    return ast.literal_eval(body[start:body.rindex('"""') + 3])


def _counts_bam(tmp_path, layout):
    """A BAM of 4 reads (fragments for PE): one unmapped, one multi-mapped by
    a secondary alignment, one by its NH tag, one placed once."""
    if layout == "PE":
        recs = [_rec("a", 99, "chr1", 10, mate="=", mpos=50), _rec("a", 147, "chr1", 50, mate="=", mpos=10),
                _rec("b", 99, "chr1", 60, mate="=", mpos=90), _rec("b", 147, "chr1", 90, mate="=", mpos=60),
                _rec("b", 355, "chr2", 20, mate="=", mpos=90),
                _rec("c", 99, "chr1", 110, "\tNH:i:3", mate="=", mpos=130),
                _rec("c", 147, "chr1", 130, "\tNH:i:3", mate="=", mpos=110),
                _rec("d", 77, "*", 0), _rec("d", 141, "*", 0)]
    else:
        recs = [_rec("a", 0, "chr1", 10), _rec("b", 0, "chr1", 60), _rec("b", 256, "chr2", 20),
                _rec("c", 16, "chr1", 110, "\tNH:i:2"), _rec("d", 4, "*", 0)]
    return _write(tmp_path, "counts", _sam(sort="unsorted", records=recs))


COUNTS = REPO / "workflow" / "scripts" / "bam_read_counts.sh"


@need_samtools
@pytest.mark.parametrize("layout", ["PE", "SE"])
def test_bam_read_counts(tmp_path, layout):
    bam = _counts_bam(tmp_path, layout)
    res = subprocess.run(["bash", str(COUNTS), str(bam), layout], capture_output=True, text=True,
                         env={"PATH": f"{Path(SAMTOOLS).parent}:/usr/bin:/bin", "TMPDIR": str(tmp_path)})
    assert res.returncode == 0, res.stderr
    assert res.stdout.split() == ["4", "3", "2"]


@need_samtools
@pytest.mark.parametrize("layout", ["PE", "SE"])
def test_make_imported_mapping_stats_shell(tmp_path, layout):
    """Every read passes filtering, mapped as the BAM says, multi-mapped by
    its flags: 4 reads, 3 mapped, 1 placed once."""
    shell = _rule_shell((REPO / "workflow" / "rules" / "ChIPseq.smk").read_text(),
                        "make_imported_mapping_stats")
    out = tmp_path / "stats.txt"
    ns = dict(input=SimpleNamespace(bam=_counts_bam(tmp_path, layout)), output=SimpleNamespace(stat_file=out),
              params=SimpleNamespace(group="WT", levels="WT", sample_type="H3K9me2", replicate="rep1",
                                     ref_genome="g"),
              wildcards=SimpleNamespace(layout=layout), log=tmp_path / "stats.log",
              BAM_READ_COUNTS=COUNTS)
    res = _run(shell.format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    header, row = [l.split("\t") for l in out.read_text().splitlines()]
    assert dict(zip(header, row)) == {
        "Group": "WT", "Levels": "WT", "Sample": "H3K9me2", "Rep": "rep1", "Reference_genome": "g",
        "Total_reads": "4", "Passing_filtering": "4 (100%)", "All_mapped_reads": "3 (75%)",
        "Uniquely_mapped_reads": "1 (25%)"}


@need_samtools
@pytest.mark.parametrize("layout", ["PE", "SE"])
def test_make_mc_stats_imported_shell(tmp_path, layout):
    """Read counts from the BAM, as for the other envs, and the
    False_positive_rate from the CX report."""
    shell = _rule_shell(MC_RULES, "make_mc_stats_imported")
    cx = tmp_path / "cx.txt.gz"
    with gzip.open(cx, "wt") as fh:
        fh.write("chr1\t10\t+\t3\t1\tCG\tCGA\nchr1\t11\t-\t0\t0\tCG\tCGT\n"
                 "ChrC\t5\t+\t1\t9\tCHH\tCAA\n")
    out = tmp_path / "stats.txt"
    ns = dict(input=SimpleNamespace(cx_report=cx, bam=_counts_bam(tmp_path, layout)),
              output=SimpleNamespace(stat_file=out),
              params=SimpleNamespace(sample_name="S__g", group="WT", levels="WT", sample_type="WGBS",
                                     replicate="rep1", ref_genome="g", controls=Q("Pt ChrC"),
                                     fp_method=Q("bisulfite non-conversion rate from")),
              wildcards=SimpleNamespace(layout=layout), log=tmp_path / "stats.log",
              MC_STATS_AWK=REPO / "workflow" / "scripts" / "mc_stats.awk", BAM_READ_COUNTS=COUNTS)
    res = _run(shell.format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    header, row = [l.split("\t") for l in out.read_text().splitlines()]
    assert len(header) == len(row) == 15
    fields = dict(zip(header, row))
    assert fields["Total_reads"] == "4" and fields["Passing_filtering"] == "4 (100%)"
    assert fields["All_mapped_reads"] == "3 (75%)" and fields["Uniquely_mapped_reads"] == "1 (25%)"
    assert float(fields["False_positive_rate"]) == 10.0
    assert fields["False_positive_source"] == "bisulfite non-conversion rate from ChrC"


@need_samtools
def test_make_srna_size_stats_imported_shell(tmp_path):
    """An imported sRNA BAM's reads by size, all of them and the mapped ones:
    one per tagged record, or a ShortStack BAM's counts through its names."""
    shell = _rule_shell((REPO / "workflow" / "rules" / "smallRNA.smk").read_text(),
                        "make_srna_size_stats_imported")
    recs = [_rec("a_Cd1_1", 0, "chr1", 10), _rec("b_Cd2_1", 16, "chr1", 30),
            _rec("x_Cd9_4", 0, "chr1", 50), _rec("u_Cd3_1", 4, "*", 0)]
    bam = _write(tmp_path, "srna", _sam(sort="unsorted", records=recs))
    out = tmp_path / "sizes.txt"
    ns = dict(input=SimpleNamespace(bamfile=bam), output=SimpleNamespace(report=out),
              params=SimpleNamespace(sample_name="S__g"), log=tmp_path / "sizes.log")
    res = _run(shell.format(**ns), tmp_path)
    assert res.returncode == 0, res.stdout + res.stderr
    # every read by size as trimmed (the unmapped one included), the mapped
    # ones as mapped: the plot shows 1 unmapped read
    assert out.read_text() == ("Sample\tType\tSize\tCount\n"
                               "S__g\tmapped\t20\t6\nS__g\ttrimmed\t20\t7\n")


def test_stats_rules_split_imported_samples():
    """The stats rules that read trimming and alignment reports, which a BAM
    used as it is lacks, leave such samples to their own rules."""
    for rule in ("make_mc_stats_pe", "make_mc_stats_se"):
        body = MC_RULES[MC_RULES.index(f"rule {rule}:"):]
        body = body[:body.index("\nrule ")]
        assert "sample_name = _ALIGNED_MC_WC" in body, rule
    body = MC_RULES[MC_RULES.index("rule make_mc_stats_imported:"):]
    assert "sample_name = _IMPORTED_MC_WC" in body[:body.index("shell:")]
    for f, rules, own in (("ChIPseq.smk", ("make_mapping_stats_pe", "make_mapping_stats_se"),
                           "make_imported_mapping_stats"),
                          ("RNAseq.smk", ("make_rna_stats_pe", "make_rna_stats_se"), None),
                          ("smallRNA.smk", ("make_srna_size_stats",), "make_srna_size_stats_imported")):
        text = (REPO / "workflow" / "rules" / f).read_text()
        for rule in rules:
            body = text[text.index(f"rule {rule}:"):]
            assert "sample_name = NOT_IMPORTED_NAME_WC" in body[:body.index("shell:")], rule
        if own:
            body = text[text.index(f"rule {own}:"):]
            assert "sample_name = IMPORTED_NAME_WC" in body[:body.index("shell:")], own


# --- the "reads" route: fetch_reads.sh takes the reads out of a BAM ----------

FETCH = REPO / "workflow" / "scripts" / "fetch_reads.sh"
PIGZ = shutil.which("pigz")
need_fetch = pytest.mark.skipif(SAMTOOLS is None or PIGZ is None, reason="samtools or pigz not on PATH")


def _fetch_reads(tmp_path, layout, source, *outs):
    env = {"PATH": f"{Path(SAMTOOLS).parent}:{Path(PIGZ).parent}:/usr/bin:/bin"}
    return subprocess.run(["bash", str(FETCH), layout, "x", str(source), "1", str(tmp_path / "scratch"),
                           "unused", "S", *map(str, outs)], capture_output=True, text=True, env=env,
                          cwd=tmp_path)


def _fastq(path):
    return subprocess.run(["bash", "-c", f'gzip -dc "{path}"'], capture_output=True, text=True,
                          check=True).stdout.splitlines()


@need_fetch
def test_fetch_takes_single_end_reads_out_of_a_bam(tmp_path):
    """Primary records only (a secondary one is a copy), unmapped reads kept,
    reverse-strand reads back to their read orientation, and a
    ShortStack-condensed record written as many times as its XW count. The file
    has a name a sequencing centre gives (run_lane#tag)."""
    recs = [_rec("x_Cd1_3", 16, "chr1", 10, "\tXW:i:3"), _rec("y", 0, "chr1", 50),
            _rec("y", 256, "chr2", 20), _rec("u", 4, "*", 0)]
    bam = _write(tmp_path, "12345_1#10", _sam(sort="unsorted", records=recs))
    out = tmp_path / "raw__R0.fastq.gz"
    res = _fetch_reads(tmp_path, "SE", bam, out)
    assert res.returncode == 0, res.stdout + res.stderr
    names = _fastq(out)[0::4]
    seqs = _fastq(out)[1::4]
    assert names == ["@x_Cd1_3"] * 3 + ["@y", "@u"]
    revcomp = SEQ[::-1].translate(str.maketrans("ACGT", "TGCA"))
    assert seqs == [revcomp] * 3 + [SEQ, SEQ]


@need_fetch
def test_fetch_takes_pairs_out_of_a_bam(tmp_path):
    recs = [_rec("p", 99, "chr1", 10, mate="=", mpos=200), _rec("q", 73, "chr1", 30),
            _rec("p", 147, "chr1", 200, mate="=", mpos=10), _rec("q", 133, "chr1", 30),
            _rec("p", 355, "chr2", 5, mate="=", mpos=200),
            _rec("lone", 73, "chr1", 300)]          # its mate is not in the BAM
    bam = _write(tmp_path, "in", _sam(records=recs))
    r1, r2 = tmp_path / "raw__R1.fastq.gz", tmp_path / "raw__R2.fastq.gz"
    res = _fetch_reads(tmp_path, "PE", bam, r1, r2)
    assert res.returncode == 0, res.stdout + res.stderr
    assert _fastq(r1)[0::4] == _fastq(r2)[0::4] == ["@p", "@q"]
    # a read whose mate is missing is left out, and counted in the log
    assert "1 reads without their mate in the BAM were left out" in res.stdout


@need_fetch
@pytest.mark.parametrize("records, layout, message", [
    (SE_RECS, "PE", "are not paired, but it is declared PE"),
    (PE_RECS, "SE", "are paired, but it is declared SE"),
])
def test_fetch_refuses_a_layout_the_bam_contradicts(tmp_path, records, layout, message):
    bam = _write(tmp_path, "in", _sam(sort="unsorted", records=records))
    outs = ([tmp_path / "a.fastq.gz", tmp_path / "b.fastq.gz"] if layout == "PE"
            else [tmp_path / "a.fastq.gz"])
    res = _fetch_reads(tmp_path, layout, bam, *outs)
    assert res.returncode != 0 and message in res.stdout + res.stderr


@need_fetch
@pytest.mark.skipif(shutil.which("curl") is None, reason="curl not on PATH")
def test_fetch_downloads_a_bam_url_and_reads_its_header(tmp_path):
    """A URL BAM on the reads route is downloaded, then its reads taken out;
    the main process reads a remote BAM's header from the start of the
    download (read_remote_header)."""
    served = tmp_path / "srv"
    served.mkdir()
    _write(served, "in", _sam(sort="unsorted", records=SE_RECS))
    _write(served, "unaligned", _sam(sort="unsorted", records=[_rec("u", 4, "*", 0)], sq=False))
    srv = _Server(served)
    try:
        url = f"http://127.0.0.1:{srv.port}/in.bam"
        out = tmp_path / "raw__R0.fastq.gz"
        env_path = os.environ["PATH"]
        os.environ["PATH"] = f"{Path(shutil.which('curl')).parent}:{env_path}"
        try:
            res = _fetch_reads(tmp_path, "SE", url, out)
        finally:
            os.environ["PATH"] = env_path
        assert res.returncode == 0, res.stdout + res.stderr
        assert _fastq(out)[0::4] == ["@a", "@b", "@c"]
        assert ai.header_references(ai.read_remote_header(url)) == dict(REF)
        assert ai.header_references(
            ai.read_remote_header(f"http://127.0.0.1:{srv.port}/unaligned.bam")) == {}
        with pytest.raises(OSError):
            ai.read_remote_header(f"http://127.0.0.1:{srv.port}/missing.bam")
        # a gzip header over data that is no deflate stream: a named error
        (served / "corrupt.bam").write_bytes(bytes.fromhex("1f8b0800000000000003") + b"\xff" * 64)
        with pytest.raises(ValueError, match="not a BAM file"):
            ai.read_remote_header(f"http://127.0.0.1:{srv.port}/corrupt.bam")
    finally:
        srv.stop()


@need_fetch
@pytest.mark.skipif(shutil.which("curl") is None, reason="curl not on PATH")
@pytest.mark.parametrize("remote", [False, True])
def test_fetch_compresses_plain_fastq_files(tmp_path, remote):
    """A FASTQ is compressed or not whatever its name says, as a file and as a
    URL; the inputs of a '+'-merge follow one another."""
    served = tmp_path / "srv"
    served.mkdir()
    record = "@{}\nACGT\n+\nIIII\n"
    (served / "a.fastq").write_text(record.format("a"))
    (served / "b.fastq.gz").write_text(record.format("b"))
    with gzip.open(served / "c.fastq.gz", "wt") as fh:
        fh.write(record.format("c"))
    srv = _Server(served)
    try:
        where = f"http://127.0.0.1:{srv.port}" if remote else str(served)
        out = tmp_path / "raw__R0.fastq.gz"
        path = f"{Path(shutil.which('curl')).parent}:{Path(PIGZ).parent}:/usr/bin:/bin"
        res = subprocess.run(["bash", str(FETCH), "SE", "URL" if remote else "EXPLICIT",
                              "+".join(f"{where}/{f}" for f in ("a.fastq", "b.fastq.gz", "c.fastq.gz")),
                              "1", str(tmp_path / "scratch"), "unused", "S", str(out)],
                             capture_output=True, text=True, env={"PATH": path}, cwd=tmp_path)
    finally:
        srv.stop()
    assert res.returncode == 0, res.stdout + res.stderr
    assert _fastq(out)[0::4] == ["@a", "@b", "@c"]


# --- the plots mark a pre-aligned sample ---------------------------------------

def _plot_rscript():
    """An Rscript with the plots' packages (cowplot among them): the
    pipeline's env (epibutton.yaml, where the plot rules run) built under
    .snakemake/conda, else one on PATH that has them."""
    conda = REPO / ".snakemake" / "conda"
    if conda.is_dir():
        for p in sorted(conda.iterdir()):
            if (p / "bin" / "Rscript").exists() and (p / "lib" / "R" / "library" / "cowplot").is_dir():
                return str(p / "bin" / "Rscript")
    found = shutil.which("Rscript")
    if found and subprocess.run([found, "-e", "library(cowplot)"], capture_output=True).returncode == 0:
        return found
    return None


RSCRIPT = _plot_rscript()
need_r = pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with cowplot (the epibutton env)")


@need_r
def test_mapping_stats_plot_marks_pre_aligned_samples(tmp_path):
    table = tmp_path / "summary.txt"
    table.write_text(
        "Group\tLevels\tSample\tRep\tReference_genome\tTotal_reads\tPassing_filtering\t"
        "All_mapped_reads\tUniquely_mapped_reads\tInput\n"
        "WT\tWT\tH3\trep1\tg\t1000\t900 (90%)\t800 (80%)\t700 (70%)\treads\n"
        "WT\tWT\tH3\trep2\tg\t500\t500 (100%)\t500 (100%)\t450 (90%)\tpre-aligned BAM\n")
    pdf = tmp_path / "plot.pdf"
    res = subprocess.run([RSCRIPT, str(REPO / "workflow" / "scripts" / "R_mapping_stats.R"),
                          str(table), "test", str(pdf)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    assert pdf.stat().st_size > 0


@need_r
def test_mapping_stats_plot_parts_add_up(tmp_path):
    """Filtered, unmapped, multi-mapped and unique reads add up to the
    library (unmapped among the reads that passed filtering), and the axis
    ends just above the largest library."""
    table = tmp_path / "summary.txt"
    table.write_text(
        "Group\tLevels\tSample\tRep\tReference_genome\tTotal_reads\tPassing_filtering\t"
        "All_mapped_reads\tUniquely_mapped_reads\tInput\n"
        "WT\tWT\tH3\trep1\tg\t1000000\t900000 (90%)\t800000 (80%)\t700000 (70%)\treads\n")
    script = REPO / "workflow" / "scripts" / "R_mapping_stats.R"
    text = script.read_text()
    assert "unmapped=filt-all" in text
    assert "ybreaks<-pretty(c(0, max(table$Total_reads)))" in text
    pdf = tmp_path / "plot.pdf"
    res = subprocess.run([RSCRIPT, str(script), str(table), "test", str(pdf)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    # no bar part dropped for leaving the axis (ggplot warns "Removed ... rows")
    assert "Removed" not in res.stderr, res.stderr[-2000:]


@need_r
def test_srna_sizes_plot_takes_a_pre_aligned_sample(tmp_path):
    """A BAM used as it is has all its reads and the mapped ones, beside
    samples with every read set: drawn with its unmapped reads, marked."""
    table = tmp_path / "summary.txt"
    rows = ["Sample\tType\tSize\tCount\tInput"]
    for size in (21, 24):
        rows += [f"A__g\ttrimmed\t{size}\t100\treads", f"A__g\tfiltered\t{size}\t80\treads",
                 f"A__g\tmapped\t{size}\t60\treads", f"B__g\ttrimmed\t{size}\t70\tpre-aligned BAM",
                 f"B__g\tmapped\t{size}\t50\tpre-aligned BAM"]
    table.write_text("\n".join(rows) + "\n")
    full, zoom = tmp_path / "full.pdf", tmp_path / "zoom.pdf"
    res = subprocess.run([RSCRIPT, str(REPO / "workflow" / "scripts" / "R_sizes_stats.R"),
                          str(table), "test", "20", "25", str(full), str(zoom)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    assert full.stat().st_size > 0 and zoom.stat().st_size > 0


@need_r
def test_srna_sizes_zoom_in_cpm_side_by_side(tmp_path):
    """The zoom is in reads per million of each sample's trimmed reads (all
    sizes), so samples of different depths compare, the samples side by side
    on one y axis; the full plot stays in reads, one sample under the other."""
    table = tmp_path / "summary.txt"
    rows = ["Sample\tType\tSize\tCount\tInput"]
    for size, n in ((15, 100), (21, 100), (24, 300)):     # A: 500 trimmed reads
        rows += [f"A__g\ttrimmed\t{size}\t{n}\treads", f"A__g\tmapped\t{size}\t{n}\treads"]
    for size, n in ((15, 1000), (21, 1000), (24, 3000)):  # B: ten times deeper
        rows += [f"B__g\ttrimmed\t{size}\t{n}\treads", f"B__g\tmapped\t{size}\t{n}\treads"]
    table.write_text("\n".join(rows) + "\n")
    probe = tmp_path / "probe.R"
    probe.write_text(f'''
commandArgs <- function(trailingOnly = FALSE) c("{table}", "t", "21", "24", "{tmp_path}/f.pdf", "{tmp_path}/z.pdf")
source("{REPO / 'workflow' / 'scripts' / 'R_sizes_stats.R'}")
d <- size_counts(summary_stats, 21, 24, cpm = TRUE)
m <- d[d$Type == "mapped", ]
cat(sprintf("%s %d %.0f", m$Sample, m$Size, m$Count), sep = "\\n")
p <- plot.sRNA.sizes.zoom(summary_stats, 21, 24)
lay <- ggplot2::ggplot_build(p)$layout$layout
cat("rows", max(lay$ROW), "cols", max(lay$COL), "free", isTRUE(p$facet$params$free$y), "\\n")
''')
    res = subprocess.run([RSCRIPT, str(probe)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    lines = res.stdout.strip().splitlines()
    # 100 of 500 reads = 200,000 per million, in both samples
    assert sorted(lines[:4]) == ["A__g 21 200000", "A__g 24 600000", "B__g 21 200000", "B__g 24 600000"]
    assert lines[4].split() == ["rows", "1", "cols", "2", "free", "FALSE"]


@need_r
def test_srna_sizes_zoom_wraps_past_eight_samples(tmp_path):
    """Past eight samples the zoom goes on in rows of eight, still on one y axis."""
    table = tmp_path / "summary.txt"
    rows = ["Sample\tType\tSize\tCount\tInput"]
    for s in range(10):
        rows += [f"S{s}__g\ttrimmed\t21\t100\treads", f"S{s}__g\tmapped\t21\t50\treads"]
    table.write_text("\n".join(rows) + "\n")
    probe = tmp_path / "probe.R"
    probe.write_text(f'''
commandArgs <- function(trailingOnly = FALSE) c("{table}", "t", "21", "24", "{tmp_path}/f.pdf", "{tmp_path}/z.pdf")
source("{REPO / 'workflow' / 'scripts' / 'R_sizes_stats.R'}")
lay <- ggplot2::ggplot_build(plot.sRNA.sizes.zoom(summary_stats, 21, 24))$layout$layout
cat("rows", max(lay$ROW), "cols", max(lay$COL), "\\n")
''')
    res = subprocess.run([RSCRIPT, str(probe)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    assert res.stdout.split() == ["rows", "2", "cols", "8"]
