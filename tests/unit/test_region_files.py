"""The region files of the browser and motif plots, as people write them: with
comments, blank lines, a header, names with spaces, Windows line ends, gzipped.

The regions a browser is asked for (browser_region_lines) and the shells that
read them (prep_browser_on_region, find_motifs_in_file) must agree on the lines."""

import ast
import functools
import gzip
import http.server
import os
import re
import shutil
import subprocess
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
RULES = REPO / "workflow" / "rules"
sys.path.insert(0, str(REPO / "workflow"))

from scripts.samplefile_validation import browser_region_lines, check_extra_output_files  # noqa: E402

REGIONS = "chr1\t100\t900\tmy gene\t100\nchr2\t50\t450\tB\t50\t60,200\t20,40\n"


def write(path, text):
    with (gzip.open if path.name.endswith(".gz") else open)(path, "wt", newline="") as fh:
        fh.write(text)
    return path


FORMS = {
    "plain.bed": (REGIONS, [1, 2]),
    "header.bed": ("chrom\tstart\tend\tname\tbin\n" + REGIONS, [2, 3]),
    "comments.bed": ("# my regions\n\n" + REGIONS.replace("chr2", "  # B\n   \nchr2"), [3, 6]),
    "gzipped.bed.gz": ("# my regions\n" + REGIONS, [2, 3]),
    "windows.bed": (REGIONS.replace("\n", "\r\n"), [1, 2]),
}


@pytest.mark.parametrize("name", FORMS)
def test_region_lines(tmp_path, name):
    text, lines = FORMS[name]
    assert browser_region_lines(write(tmp_path / name, text)) == lines


@pytest.mark.parametrize("text,why", [
    ("chrom\tstart\tend\tname\tbin\n", "no data rows"), ("chr1\t1\t100\n", "at least 5 tab-separated"),
    ("chr1\t100\t1\tA\t10\n", "invalid coordinates"),
    ("chr1\t1\t301\tA\t1000\n", r"bin size \(1000\) is larger than the region \(300 bp\)")])
def test_region_lines_of_a_wrong_file(tmp_path, text, why):
    with pytest.raises(ValueError, match=why):
        browser_region_lines(write(tmp_path / "r.bed", text))


SRNA = {
    "a.bed": "chr1\t0\t20\tmiR 1a\nchr2\t0\t20\tmiR1b\n",
    "a.gff3": "chr1\tx\tmiRNA\t1\t20\t.\t+\t.\tName=n;ID=miR1a\nchr2\tx\tmiRNA\t1\t20\t.\t+\t.\tName=n;ID=miR1b\n",
    "a.txt": "chr1:1-20\tmiR1a\nchr2:1-20\tmiR1b\n",
}


@pytest.mark.parametrize("name", SRNA)
def test_srna_regions_have_a_name_each(tmp_path, name):
    config = {"srna_target_file": str(write(tmp_path / name, SRNA[name]))}
    check_extra_output_files(config)
    write(tmp_path / name, SRNA[name].replace("miR1b", "miR1a").replace("miR 1a", "miR1a"))
    with pytest.raises(ValueError, match="miR1a") as error:
        check_extra_output_files(config)
    assert "1" in str(error.value) and "2" in str(error.value)


@pytest.mark.parametrize("content", [b"PK\x03\x04\xff\xfe\x00", b"\x1f\x8bnot gzip"])
@pytest.mark.parametrize("name", ["r.bed", "r.bed.gz"])
def test_a_file_that_is_no_text_is_named(tmp_path, content, name):
    path = tmp_path / name
    path.write_bytes(content)
    with pytest.raises(ValueError, match=f"heatmap_target_file: can't read {re.escape(str(path))} as text"):
        check_extra_output_files({"full_analysis": True, "heatmap_target_file": str(path)})


# --- the rules' shells ---------------------------------------------------------

def shell_of(rules, rule, **values):
    text = (RULES / rules).read_text()
    block = text[text.index(f"rule {rule}:"):]
    body = ast.literal_eval(re.search(r'shell:\s*(""".*?""")', block, re.S).group(1))
    return "set -euo pipefail\n" + body.format(**values)


def run(script, tmp_path):
    env = dict(os.environ, TMPDIR=str(tmp_path))
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=env, cwd=tmp_path)


TOOLS = ("bedtools", "bedGraphToBigWig", "bigWigToBedGraph", "multiBigwigSummary")


@pytest.mark.skipif(any(shutil.which(t) is None for t in TOOLS), reason=f"needs {', '.join(TOOLS)}")
@pytest.mark.parametrize("name", FORMS)
def test_browser_values_of_each_region(tmp_path, name):
    text, lines = FORMS[name]
    target = write(tmp_path / name, text)
    (tmp_path / "chrom.sizes").write_text("chr1\t1000\nchr2\t500\n")
    (tmp_path / "s.bg").write_text("chr1\t0\t1000\t3\nchr2\t0\t500\t7\n")
    subprocess.run(["bedGraphToBigWig", "s.bg", "chrom.sizes", "s.bw"], cwd=tmp_path, check=True)
    gene = "\tsrc\tgene\t{}\t{}\t.\t+\t.\tID={};Note=a protein kinase, putative\n"
    (tmp_path / "g.gff").write_text("chr1" + gene.format(200, 400, "g1") + "chr2" + gene.format(100, 300, "g2"))
    (tmp_path / "genes.bed").write_text("chr1\t199\t400\tg1\t.\t+\nchr2\t99\t300\tg2\t.\t+\n")
    (tmp_path / "te.bed").write_text("chr1\t500\t600\tCopia 1\t0\t?\n")
    want = [("chr1", "100", "900", "my gene", 100, "", ""), ("chr2", "50", "450", "B", 50, "60\n200\n", "20\n40\n")]
    for number, (chrom, start, end, label, size, hts, htw) in zip(lines, want):
        out = SimpleNamespace(**{k: str(tmp_path / f"{k}.{number}") for k in (
            "filenames", "genes", "tes", "genes_density", "tes_density", "htstart", "htwidth", "name", "extras",
            "tempgenes", "templocus")},
            temparray=str(tmp_path / f"a{number}.npz"), tempvalues=str(tmp_path / f"v{number}.tab"),
            trackfolder=str(tmp_path / f"tracks{number}"))
        proc = run(shell_of(
            "combined_analysis.smk", "prep_browser_on_region",
            input=SimpleNamespace(target_file=str(target), chrom_sizes="chrom.sizes", gff="g.gff",
                                  all_genes="genes.bed", TE_file="te.bed"),
            output=out, threads=1, log=str(tmp_path / "log"),
            params=SimpleNamespace(target_name="t", sample_keys="s__RNA", sample_table="table.txt",
                                   regionID=f"line{number}",
                                   extra_tracks="", browser_scales="type", mc_scales="False",
                                   cg_scale=1, chg_scale=1, chh_scale=1),
        ).replace("< table.txt", "<<< $'s.bw\\ts__RNA\\tRNA'"), tmp_path)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert Path(out.templocus).read_text() == f"{chrom}\t{start}\t{end}\n"
        assert Path(out.name).read_text() == label + "\n"
        assert (Path(out.htstart).read_text(), Path(out.htwidth).read_text()) == (hts, htw)
        values = Path(out.tempvalues).read_text().splitlines()[1:]
        assert len(values) == (int(end) - int(start)) / size
        # attributes and names keep their spaces
        assert Path(out.genes).read_text().rstrip("\n").endswith("Note=a protein kinase, putative")
        assert Path(out.tes).read_text() == ("chr1\t500\t600\tCopia 1\t0\t*\n" if chrom == "chr1" else "")
        # gene and TE counts per bin are for whole chromosomes only
        assert Path(out.genes_density).read_text() == Path(out.tes_density).read_text() == ""


@pytest.mark.skipif(any(shutil.which(t) is None for t in ("curl", "pigz")), reason="needs curl and pigz")
def test_gtf_from_a_url(tmp_path):
    served = tmp_path / "srv"
    served.mkdir()
    gtf = 'chr1\tsrc\texon\t1\t90\t.\t+\t.\tgene_id "g1";\n'
    write(served / "g.gtf", gtf)
    write(served / "z.gtf.gz", gtf)
    write(served / "g.txt", gtf)
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(served))
    handler.log_message = lambda *a: None
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        for name, ok in (("g.gtf", True), ("z.gtf.gz?download=1", True), ("g.txt", False)):
            script = shell_of("environment_setup.smk", "check_gtf", input=SimpleNamespace(gff="g.gff"),
                              output=SimpleNamespace(gtf="out.gtf"), threads=1, log="log", CURL_RETRY="--retry 0",
                              SCRIPTS_FOLDER=REPO / "workflow" / "scripts",
                              params=SimpleNamespace(gtf=f"http://127.0.0.1:{server.server_address[1]}/{name}",
                                                     ref_genome="G"))
            proc = run(script, tmp_path)
            assert (proc.returncode == 0) == ok, proc.stdout + proc.stderr
            if ok:
                assert (tmp_path / "out.gtf").read_text() == gtf
            assert not list(tmp_path.glob("*.gtf.dl")), "the download is left behind"
    finally:
        server.shutdown()


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools not on PATH")
@pytest.mark.parametrize("name,text,want", [
    ("r.bed", "# mine\nchrom\tstart\tend\tname\nchr1\t100\t200\tmy gene\nchr1\t100\t900\tB\n",
     ["my gene\t100\t200", "B\t300\t700"]),
    ("r.bed.gz", "chr1\t100\t200\tA\n", ["A\t100\t200"]),
    ("r3.bed", "chr1\t100\t200\r\n", ["chr1_100_200\t100\t200"]),
    ("p.narrowPeak.gz", "chr1\t100\t900\tmy P\t10\t.\t5\t5\t5\t250\n", ["my P\t150\t550"]),
    ("nosummit.narrowPeak", "chr1\t100\t900\tP\t10\t.\t5\t5\t5\t-1\n", ["P\t300\t700"]),
    ("nosummit.bedPeak", "chr1\t100\t900\tP\t10\t.\t5\t5\t5\t-1\n", ["P\t300\t700"]),
    ("p.broadPeak", "chr1\t100\t900\tP 1\t10\t.\t5\t5\t5\n", ["P 1\t300\t700"]),
    # cut at the ends of the chromosome (1 kb)
    ("ends.narrowPeak", "chr1\t0\t20\tA\t10\t.\t5\t5\t5\t10\nchr1\t900\t980\tB\t10\t.\t5\t5\t5\t40\n",
     ["A\t0\t210", "B\t740\t1000"]),
])
def test_motif_regions(tmp_path, name, text, want):
    write(tmp_path / name, text)
    (tmp_path / "g.fa").write_text(">chr1\n" + "ACGT" * 250 + "\n")
    (tmp_path / "chrom.sizes").write_text("chr1\t1000\n")
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for tool in ("meme", "meme-chip"):
        (bindir / tool).write_text("#!/bin/sh\nexit 0\n")
        (bindir / tool).chmod(0o755)
    script = shell_of("ChIPseq.smk", "find_motifs_in_file", input=[str(tmp_path / name), "g.fa", "chrom.sizes"],
                      output=SimpleNamespace(temp_bed="t.bed", temp_fa="t.fa", touch="done"),
                      params=SimpleNamespace(env="ChIP", peak_file="mine", min_region_size=20, meme_nmotifs=5,
                                             streme_cap="", min_width=5, max_width=20),
                      config={"output_dir": "results"}, log="log")
    proc = run(f'PATH="{bindir}:$PATH"\n' + script, tmp_path)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    rows = [line.split("\t") for line in (tmp_path / "t.bed").read_text().splitlines()]
    assert [f"{r[3]}\t{r[1]}\t{r[2]}" for r in rows] == want
    assert (tmp_path / "t.fa").read_text().count(">") == len(want)


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="needs bedtools")
def test_whole_chromosomes_count_genes_and_tes_per_bin(tmp_path):
    """On whole chromosomes the rule writes the number of genes and of TEs per
    bin of the region's bin size, for the browser to draw as histograms."""
    rules = (RULES / "combined_analysis.smk").read_text()
    block = rules[rules.index("rule prep_browser_on_region:"):]
    branch = re.search(r'if \[\[ "\{params.target_name\}" == "full_chromosomes" \]\]; then\n(.*?)\n        elif', block, re.S).group(1)
    (tmp_path / "locus.bed").write_text("chr1\t1\t3000\n")
    (tmp_path / "genes.bed").write_text("chr1\t10\t20\tg1\t.\t+\nchr1\t50\t60\tg2\t.\t-\nchr1\t1500\t1600\tg3\t.\t+\n")
    (tmp_path / "te.bed").write_text("chr1\t2100\t2200\tTE1\t0\t+\n")
    script = "set -euo pipefail\nbinsize=1000\n" + branch.format(
        output=SimpleNamespace(genes="genes.gff", templocus="locus.bed", genes_density="gd.bg", tes_density="td.bg"),
        input=SimpleNamespace(all_genes="genes.bed", TE_file="te.bed"))
    proc = run(script, tmp_path)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert (tmp_path / "gd.bg").read_text() == "chr1\t1\t1001\t2\nchr1\t1001\t2001\t1\nchr1\t2001\t3000\t0\n"
    assert (tmp_path / "td.bg").read_text() == "chr1\t1\t1001\t0\nchr1\t1001\t2001\t0\nchr1\t2001\t3000\t1\n"


@pytest.mark.parametrize("mc_scales,mark,ymax,want", [
    ("False", "mCG", "120", "0 100"), ("False", "mCHH", "36", "0 36"), ("False", "H3K9me2", "120", "-2 120"),
    ("False", "mCherry", "120", "-2 120"), ("True", "mCG", "120", "0 100")])
def test_autoscaled_methylation_stops_at_100(tmp_path, mc_scales, mark, ymax, want):
    """A browser's autoscaled methylation track (fixed_mc_scales: false) keeps
    to 0-100 %: the 20 % margin above the highest value drew axes to 120 %.
    Other tracks keep their range, and fixed scales theirs."""
    rules = (RULES / "combined_analysis.smk").read_text()
    block = rules[rules.index("rule prep_browser_on_region:"):]
    part = re.search(r'\n( +if \[\[ \{params.mc_scales\} == "True" \]\]; then\n.*?\n {12}fi\n)', block, re.S).group(1)
    script = f"set -euo pipefail\nmark={mark}\nymin=-2\nymax={ymax}\n" + part.format(
        params=SimpleNamespace(mc_scales=mc_scales, cg_scale=100, chg_scale=80, chh_scale=60)) + 'echo "$ymin $ymax"\n'
    proc = run(script, tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == want
