"""name_report.py: copies of sample-cache reports with the sample's names in
(copy_read_qc, copy_trim_report, copy_align_report, the mC stats, the
ShortStack log)."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "scripts" / "name_report.py"
sys.path.insert(0, str(SCRIPT.parent))
import name_report as nr  # noqa: E402


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)],
                          capture_output=True)


def test_every_occurrence_is_replaced():
    data = b"sample_cache/s7k2m9qhx/t1/trim__R1.fastq.gz and s7k2m9qhx again"
    out = nr.substitute(data, [("s7k2m9qhx", "WT_RNA_rep1")])
    assert out == b"sample_cache/WT_RNA_rep1/t1/trim__R1.fastq.gz and WT_RNA_rep1 again"


def test_longest_first_and_never_rewritten():
    # final.bam is inside final.bam.bai; and a replacement holding another
    # OLD (trim__R1.fastq.gz in trim__X__R1.fastq.gz's neighbour) is not
    # rewritten again
    pairs = [("final.bam", "final__X__G.bam"), ("final.bam.bai", "index"),
             ("R1", "R1_again"), ("trim__R1", "trim__X__R1")]
    out = nr.substitute(b"final.bam final.bam.bai trim__R1 R1", pairs)
    assert out == b"final__X__G.bam index trim__X__R1 R1_again"


def test_regex_characters_are_literal():
    assert nr.substitute(b"a.b axb", [("a.b", "Z")]) == b"Z axb"


def test_no_pairs_copies_as_is(tmp_path):
    src = tmp_path / "r.txt"
    src.write_bytes(b"\x00\xffbinary-ish\n")
    assert nr.substitute(src.read_bytes(), []) == src.read_bytes()


def test_bad_pairs_are_refused():
    for arg in ("noequals", "=empty-old"):
        with pytest.raises(ValueError):
            nr.pairs_from([arg])
    assert nr.pairs_from(["a=b=c", "x="]) == [("a", "b=c"), ("x", "")]


def test_cli_writes_the_copy(tmp_path):
    src = tmp_path / "trim__R0_fastqc.html"
    src.write_text("<title>trim__R0.fastq.gz FastQC Report</title><td>trim__R0.fastq.gz</td>")
    dst = tmp_path / "trim__WT_rep1__R0_fastqc.html"
    res = run(src, dst, "trim__R0.fastq.gz=trim__WT_rep1__R0.fastq.gz")
    assert res.returncode == 0, res.stderr
    assert "trim__R0.fastq.gz" not in dst.read_text()
    assert dst.read_text().count("trim__WT_rep1__R0.fastq.gz") == 2
    assert not list(tmp_path.glob("*.tmp"))


def test_cli_replaces_a_link_rather_than_writing_through_it(tmp_path):
    # a results tree from before the copies holds links into the cache:
    # writing through one would rewrite the cached report
    cache = tmp_path / "cache.txt"
    cache.write_text("s7k2m9qhx\n")
    dst = tmp_path / "report.txt"
    dst.symlink_to(cache)
    assert run(cache, dst, "s7k2m9qhx=WT_rep1").returncode == 0
    assert not dst.is_symlink()
    assert dst.read_text() == "WT_rep1\n"
    assert cache.read_text() == "s7k2m9qhx\n"


def test_cli_to_stdout(tmp_path):
    a, b = tmp_path / "a.log", tmp_path / "b.log"
    a.write_text("fetching s7k2m9qhx\n")
    b.write_text("trimming s7k2m9qhx\n")
    out = b"".join(run(f, "-", "s7k2m9qhx=WT_rep1").stdout for f in (a, b))
    assert out == b"fetching WT_rep1\ntrimming WT_rep1\n"


def test_cli_usage_errors(tmp_path):
    src = tmp_path / "r.txt"
    src.write_text("x")
    assert run(src, tmp_path / "o.txt").returncode != 0
    res = run(src, tmp_path / "o.txt", "=y")
    assert res.returncode != 0 and b"non-empty OLD" in res.stderr


def _rule_text(path, rule):
    text = (REPO / path).read_text()
    start = text.index(f"rule {rule}:")
    nxt = text.find("\nrule ", start + 1)
    return text[start:nxt if nxt > 0 else len(text)]


@pytest.mark.parametrize("path, rule", [
    ("workflow/rules/sample_tree.smk", "copy_read_qc"),
    ("workflow/rules/sample_tree.smk", "copy_trim_report"),
    ("workflow/rules/sample_tree.smk", "copy_align_report"),
    ("workflow/rules/smallRNA.smk", "dispatch_srna_alignment"),
])
def test_reports_are_copied_with_names_not_linked(path, rule):
    text = _rule_text(path, rule)
    assert '"{NAME_REPORT}"' in text
    # the script is named in the shell text, never a param or an input
    assert "NAME_REPORT" not in text.split("shell:")[0]


def test_old_link_rules_are_gone_and_named_as_renamed():
    import importlib.machinery
    import importlib.util
    loader = importlib.machinery.SourceFileLoader("epicc_cli", str(REPO / "epicc"))
    spec = importlib.util.spec_from_loader("epicc_cli", loader)
    epicc = importlib.util.module_from_spec(spec)
    loader.exec_module(epicc)
    rules = "".join((REPO / "workflow" / "rules").joinpath(f).read_text()
                    for f in os.listdir(REPO / "workflow" / "rules"))
    for old, new in (("link_read_qc", "copy_read_qc"), ("link_trim_report", "copy_trim_report"),
                     ("link_align_report", "copy_align_report")):
        assert f"rule {old}:" not in rules
        assert epicc.RENAMED_RULES[old] == new


@pytest.mark.skipif(not all(__import__("shutil").which(t) for t in
                            ("bismark", "bismark_genome_preparation", "deduplicate_bismark",
                             "bismark_methylation_extractor", "bismark2report")),
                    reason="Bismark 3.x not on PATH (the epicc_dev env has it)")
def test_bismark_reports_name_the_sample(tmp_path):
    """Bismark 3.x names the cache paths (so the UID) in its alignment and
    dedup reports and final.bam in the splitting report; the mC stats rules'
    substitutions name the sample in each, and bismark2report builds its page
    from the copies with no UID left."""
    import gzip
    import random
    random.seed(3)
    genome = "".join(random.choice("ACGT") for _ in range(30000))
    (tmp_path / "g").mkdir()
    (tmp_path / "g" / "g.fa").write_text(
        ">chr1\n" + "\n".join(genome[i:i + 60] for i in range(0, len(genome), 60)) + "\n")
    uid, sid, m = "sabc12345", "WT_WGBS_rep1", "WT_WGBS_rep1__g"
    tdir = tmp_path / "results" / "sample_cache" / uid / "tQ1W2E3R4"
    bdir = tdir / "g" / "bX"
    (bdir / "work").mkdir(parents=True)
    (bdir / "xY" / "work").mkdir(parents=True)
    with gzip.open(tdir / "trim__R0.fastq.gz", "wt") as fh:
        for i in range(2000):
            p = random.randint(0, 29000)
            seq = genome[p:p + 80].replace("C", "T")
            fh.write(f"@r{i}\n{seq}\n+\n{'I' * 80}\n")
    rel = lambda p: str(p.relative_to(tmp_path))
    sh = lambda cmd: subprocess.run(cmd, shell=True, cwd=tmp_path, capture_output=True, text=True)
    res = sh("bismark_genome_preparation g && "
             f"bismark --genome g --local -o {rel(bdir / 'work')} --temp_dir {rel(bdir / 'work')} "
             f"{rel(tdir / 'trim__R0.fastq.gz')} && "
             f"deduplicate_bismark -s --output_dir {rel(bdir / 'work')} -o final "
             f"--bam {rel(bdir / 'work' / 'trim__R0_bismark_bt2.bam')} && "
             f"mv {rel(bdir / 'work' / 'final.deduplicated.bam')} {rel(bdir / 'final.bam')} && "
             f"bismark_methylation_extractor -s --comprehensive -o {rel(bdir / 'xY' / 'work')} "
             f"--cytosine_report --CX --genome_folder g {rel(bdir / 'final.bam')}")
    assert res.returncode == 0, res.stderr[-2000:]
    pairs = [f"{uid}={sid}", f"final.bam=final__{m}.bam"]
    out = tmp_path / "reports"
    out.mkdir()
    copies = {"map": bdir / "work" / "trim__R0_bismark_bt2_SE_report.txt",
              "dedup": bdir / "work" / "final.deduplication_report.txt",
              "split": bdir / "xY" / "work" / "final_splitting_report.txt",
              "mbias": bdir / "xY" / "work" / "final.M-bias.txt"}
    for name, src in copies.items():
        assert run(src, out / f"{name}.txt", *pairs).returncode == 0
    assert uid in copies["map"].read_text() and uid in copies["dedup"].read_text()
    for name in copies:
        assert uid not in (out / f"{name}.txt").read_text()
    assert sid in (out / "map.txt").read_text()
    assert (out / "split.txt").read_text().startswith(f"final__{m}.bam")
    res = sh(f"bismark2report -o report.html --dir {rel(out)} --alignment_report {rel(out / 'map.txt')} "
             f"--dedup_report {rel(out / 'dedup.txt')} --splitting_report {rel(out / 'split.txt')} "
             f"--mbias_report {rel(out / 'mbias.txt')}")
    assert res.returncode == 0, res.stderr[-2000:]
    page = (out / "report.html").read_text()
    assert sid in page and uid not in page


def test_former_uids_are_named_too(tmp_path):
    """A cache report written before a uid_prefix_length change names the
    sample's former UID; the manifest's former_uids replace it as well."""
    import json
    (tmp_path / ".epicc").mkdir()
    (tmp_path / ".epicc" / "manifest.json").write_text(
        json.dumps({"former_uids": {"sabcdefgh12": ["sabcdefg"]}}))
    src = tmp_path / "sample_cache" / "sabcdefgh12" / "logs" / "x.log"
    src.parent.mkdir(parents=True)
    src.write_text("reads sabcdefg.fastq.gz into sabcdefgh12/\n")
    dst = tmp_path / "x.log"
    nr.name_report(str(src), str(dst), [("sabcdefgh12", "WT_rep1")])
    assert dst.read_text() == "reads WT_rep1.fastq.gz into WT_rep1/\n"


def test_former_uids_need_a_manifest(tmp_path):
    src = tmp_path / "sample_cache" / "s1" / "x.log"
    src.parent.mkdir(parents=True)
    assert nr.former_pairs(str(src), [("s1", "a")]) == []
    assert nr.former_pairs(str(tmp_path / "elsewhere.log"), [("s1", "a")]) == []
