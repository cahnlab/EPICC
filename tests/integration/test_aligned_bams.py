"""BAM inputs, planned with a dry-run: a BAM in Read_files is read on its
own, row by row (aligned_input.py).

The test sheets are rewritten so that rows read BAMs made here (a header
with @SQ lines and one mapped read, or an unaligned one); dmC rows keep
their modBAM/bedMethyl. By default an aligned BAM is imported into the sample
cache and used as it is (fetch_aligned_input, import_bam,
import_bismark_bam, cluster_srna_bam), with its own stats rows; with
force_bam_realign, a new BAM sample starts from its reads (fetch_reads,
trimming, alignment); an unaligned BAM always does; a sample already run
keeps its route. Mixed sheets, the startup checks and the refusals are
planned too.

Registration is off, as in the other planning tests.
"""

import csv
import json
import re
import shutil
import subprocess

import pytest
import yaml

from tests.integration.conftest import REPO_ROOT

DATA = REPO_ROOT / "tests" / "integration" / "data"
REFS = {"Spombe": [("I", 5579133), ("II", 4539804)],
        "test_genome": [("chr1", 100000), ("chr2", 50000)]}

pytestmark = [
    pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not on PATH"),
    pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not on PATH"),
]

IMPORT_JOBS = {"fetch_aligned_input", "import_bam", "import_bismark_bam", "cluster_srna_bam",
               "make_imported_mapping_stats", "make_mc_stats_imported",
               "make_srna_size_stats_imported"}
READ_JOBS = {"fetch_reads_pe", "fetch_reads_se", "trim_reads_pe", "trim_reads_se",
             "fastqc_raw", "fastqc_trimmed", "fastqc_srna_reads", "align_chip",
             "align_rna", "align_bismark", "map_srna", "deduplicate_srna",
             "deplete_structural_rnas", "count_srna_trimmed_lengths",
             "make_mapping_stats_pe", "make_mapping_stats_se", "make_rna_stats_pe",
             "make_rna_stats_se", "make_mc_stats_pe", "make_mc_stats_se",
             "make_srna_size_stats", "copy_read_qc", "copy_trim_report"}


def sam_text(refs, paired, sq=True):
    """One mapped read (a pair's first mate when paired) on the first
    reference; without @SQ lines (an unaligned file), one unmapped read."""
    seq = "ACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII"
    if not sq:
        flag = 77 if paired else 4
        return f"@HD\tVN:1.6\tSO:unsorted\nr1\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\n"
    head = "@HD\tVN:1.6\tSO:coordinate\n"
    head += "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in refs)
    flag = 99 if paired else 0
    return head + f"r1\t{flag}\t{refs[0][0]}\t100\t60\t20M\t=\t100\t20\t{seq}\n"


def write_rows(tmp_path, name, rows):
    sheet = tmp_path / name
    with open(sheet, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return sheet


def bam_sheet(tmp_path, tag, *, refs=None, sq=True, keep=lambda i, row: False):
    """The test sheet `tag` with each row but dmC's (and those `keep`
    selects, by index and row) reading a BAM of its own, written under
    tmp_path: aligned, or unaligned with sq=False."""
    with open(DATA / f"test_samples_{tag}.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    inputs = tmp_path / "inputs"
    inputs.mkdir(exist_ok=True)
    for i, row in enumerate(rows):
        if row["Assay"] == "dmC" or keep(i, row):
            continue
        genome_refs = refs or REFS[row["Genome"]]
        sam = inputs / f"{tag}_{i}.sam"
        sam.write_text(sam_text(genome_refs, row["Read_layout"] == "PE", sq=sq))
        path = inputs / f"{tag}_{i}.bam"
        subprocess.run(["samtools", "view", "-b", "-o", str(path), str(sam)], check=True)
        sam.unlink()
        row["Read_files"] = str(path)
    return write_rows(tmp_path, f"{tag}_bams.tsv", rows)


def plan(tmp_path, tag, sheet, *targets, force=False, options=None, config=()):
    cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
           "-n", "--nolock", "--cores", "1", *targets,
           "--configfile", str(options or DATA / f"test_options_{tag}.yaml"),
           "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
           "sample_registration=off", f"sample_file={sheet}", f"force_bam_realign={force}", *config]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)


def jobs(proc):
    """The rule names of a dry-run's job table."""
    table = proc.stdout.split("Job stats:", 1)[-1].split("Reasons:", 1)[0]
    return {m.group(1) for m in re.finditer(r"^(\w+)\s+\d+$", table, re.M)} - {"total"}


def count(proc, rule):
    m = re.search(rf"^{rule}\s+(\d+)$", proc.stdout, re.M)
    return int(m.group(1)) if m else 0


def rows_of(tag):
    with open(DATA / f"test_samples_{tag}.tsv") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["Assay"] != "dmC"]


def uids(tmp_path):
    """Sample_ID -> UID, from the registration manifest of the planned run."""
    manifest = json.loads((tmp_path / "results" / ".epicc" / "manifest.json").read_text())
    return {sid: e["uid"] for sid, e in manifest["samples"].items()}


@pytest.mark.parametrize("tag, imports", [
    ("pombe", {"import_bam", "cluster_srna_bam", "count_rna", "track_coverage",
               "track_rna_stranded", "track_srna", "dispatch_final_bam",
               "dispatch_rna_alignment", "dispatch_srna_alignment",
               "make_imported_mapping_stats", "make_srna_size_stats_imported"}),
    ("ChIP", {"import_bam", "track_coverage", "dispatch_final_bam", "calling_peaks_pe",
              "make_imported_mapping_stats"}),
    ("CUT", {"import_bam", "track_coverage", "dispatch_final_bam"}),
    ("ATAC", {"import_bam", "track_coverage", "dispatch_final_bam"}),
    ("RNA", {"import_bam", "count_rna", "dispatch_rna_alignment", "make_imported_mapping_stats"}),
    ("sRNA", {"import_bam", "cluster_srna_bam", "track_srna", "dispatch_srna_alignment",
              "make_srna_size_stats_imported"}),
    ("mC", {"import_bismark_bam", "extract_bismark", "dispatch_mc_alignment", "track_mc",
            "make_mc_stats_imported"}),
])
def test_aligned_bams_are_used_as_they_are(tmp_path, tag, imports):
    out = plan(tmp_path, tag, bam_sheet(tmp_path, tag))
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert {"fetch_aligned_input"} | imports <= planned, planned
    assert not planned & READ_JOBS, planned & READ_JOBS
    # every data type keeps its stats plot, the imported rows marked
    assert planned & {"plotting_mapping_stats", "plotting_srna_sizes_stats"}
    # the import's flagstat is the BAM rows' report (sRNA has none)
    reports = re.findall(r"reports/flagstat_(?:pe|se)__\S+\.txt", out.stdout)
    assert bool(reports) == (tag != "sRNA"), reports
    # one fetch per input file; one import per (file, genome)
    n = len(rows_of(tag))
    assert count(out, "fetch_aligned_input") == n
    assert count(out, "import_bismark_bam" if tag == "mC" else "import_bam") == n
    # the warning names the samples whose alignments are used as they are
    assert "will be used as they are" in out.stderr and "--force-bam-realign" in out.stderr


@pytest.mark.parametrize("tag", ["pombe", "ATAC", "mC"])
def test_force_starts_new_bam_samples_from_their_reads(tmp_path, tag):
    out = plan(tmp_path, tag, bam_sheet(tmp_path, tag), force=True)
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert not planned & IMPORT_JOBS, planned & IMPORT_JOBS
    assert planned & {"fetch_reads_pe", "fetch_reads_se"}
    assert planned & {"trim_reads_pe", "trim_reads_se"}
    assert "will be used as they are" not in out.stderr


def test_unaligned_bams_start_from_their_reads(tmp_path):
    """An unaligned BAM (no @SQ line) starts from its reads, flag or not."""
    out = plan(tmp_path, "ATAC", bam_sheet(tmp_path, "ATAC", sq=False))
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert not planned & IMPORT_JOBS and {"fetch_reads_pe", "trim_reads_pe", "align_chip"} <= planned
    assert "will be used as they are" not in out.stderr


def test_mixed_sheet(tmp_path):
    """BAMs mix with SRA runs: each row takes its own route, and the mapping
    stats tables mark how each sample came."""
    sheet = bam_sheet(tmp_path, "pombe", keep=lambda i, row: i % 2 == 1)
    out = plan(tmp_path, "pombe", sheet, "-p")
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert {"import_bam", "fetch_reads_se", "align_chip", "make_imported_mapping_stats",
            "make_mapping_stats_se", "plotting_mapping_stats"} <= planned
    prep = out.stdout.split("rule prepping_mapping_stats:", 1)[1].split("\nrule ", 1)[0]
    assert "pre-aligned_BAM" in prep and "reads" in prep


def test_a_sample_already_run_keeps_its_route(tmp_path):
    """The route a sample took shows in its cache: an import's flagstat, or
    a trimming report. Neither the flag nor its absence changes it."""
    sheet = bam_sheet(tmp_path, "ATAC")
    out = plan(tmp_path, "ATAC", sheet)
    assert out.returncode == 0, out.stderr[-3000:]
    rows = rows_of("ATAC")
    first, second = sorted(uids(tmp_path).items())[:2]
    cache = tmp_path / "results" / "sample_cache"
    imp = cache / first[1] / "test_genome" / "gabcdefgh"
    imp.mkdir(parents=True)
    (imp / "flagstat.txt").write_text("x")
    trim = cache / second[1] / "tabcdefgh"
    trim.mkdir(parents=True)
    (trim / "trim_pe.json").write_text("{}")
    for force in (True, False):
        out = plan(tmp_path, "ATAC", sheet, "-p", force=force)
        assert out.returncode == 0, out.stderr[-3000:]
        assert count(out, "fetch_aligned_input") == (1 if force else len(rows) - 1)
        assert count(out, "fetch_reads_pe") == (len(rows) - 1 if force else 1)
        fetched = re.findall(r"sample_cache/(s[0-9a-z]+)/aligned_input\.bam", out.stdout)
        assert first[1] in fetched and second[1] not in fetched
        warning = [l for l in out.stderr.splitlines() if "will be used as they are" in l]
        assert not any(first[0] in w for w in warning)   # not new: no warning


def test_one_genome_for_a_bam_used_as_it_is(tmp_path):
    """A BAM used as it is is aligned to one reference: a row naming two
    genomes stops at startup, naming --force-bam-realign, which aligns its
    reads to each instead."""
    options = yaml.safe_load((DATA / "test_options_ATAC.yaml").read_text())
    options["genomes"]["test_genome2"] = dict(options["genomes"]["test_genome"])
    opt_file = tmp_path / "options.yaml"
    opt_file.write_text(yaml.safe_dump(options))
    sheet = bam_sheet(tmp_path, "ATAC")
    text = sheet.read_text().splitlines()
    first = text[1].split("\t")
    first[1] = "test_genome,test_genome2"
    text[1] = "\t".join(first)
    sheet.write_text("\n".join(text) + "\n")
    out = plan(tmp_path, "ATAC", sheet, options=opt_file)
    assert out.returncode != 0
    assert "must name one Genome, not test_genome, test_genome2" in out.stdout + out.stderr
    assert "--force-bam-realign" in out.stdout + out.stderr
    out = plan(tmp_path, "ATAC", sheet, options=opt_file, force=True)
    assert out.returncode == 0, out.stderr[-3000:]


def test_aligned_bams_is_refused(tmp_path):
    out = plan(tmp_path, "ATAC", bam_sheet(tmp_path, "ATAC"), config=("aligned_bams=True",))
    assert out.returncode != 0
    assert "aligned_bams -> nothing: a BAM in Read_files is now read on its own" in out.stderr


def test_map_only_links_every_import(tmp_path):
    out = plan(tmp_path, "pombe", bam_sheet(tmp_path, "pombe"), "map_only")
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert {"dispatch_final_bam", "dispatch_rna_alignment", "dispatch_srna_alignment",
            "link_rna_counts"} <= planned
    assert not planned & READ_JOBS


def test_import_paths_are_per_genome_without_trim(tmp_path):
    out = plan(tmp_path, "RNA", bam_sheet(tmp_path, "RNA"), "-p")
    assert out.returncode == 0, out.stderr[-3000:]
    b32 = "[0-9a-hjkmnp-tv-z]{8}"
    assert re.search(rf"sample_cache/s{b32}/test_genome/g{b32}/final\.bam", out.stdout)
    assert re.search(rf"sample_cache/s{b32}/test_genome/g{b32}/counts\.tab", out.stdout)
    assert re.search(rf"sample_cache/s{b32}/aligned_input\.bam", out.stdout)


def test_reference_is_not_compared_at_startup(tmp_path):
    """The genome's FASTA index in genome_dir may be from an earlier
    fasta_file: a BAM that doesn't match it still plans, so the run can
    prepare the genome again. The import job compares every BAM with the
    index the run prepared (test_aligned_input.py)."""
    fai = tmp_path / "genomes" / "test_genome" / "test_genome.fa.fai"
    fai.parent.mkdir(parents=True)
    fai.write_text("".join(f"{n}\t{ln}\t0\t60\t61\n" for n, ln in REFS["test_genome"]))
    out = plan(tmp_path, "ATAC", bam_sheet(tmp_path, "ATAC", refs=[("chr1", 99999), ("chr2", 50000)]))
    assert out.returncode == 0, out.stderr[-3000:]
    assert "import_bam" in jobs(out)


@pytest.mark.parametrize("tag, assay", [("ATAC", "ATAC"), ("mC", "dmC")])
def test_sam_is_refused(tmp_path, tag, assay):
    """Alignments come as BAM only, for every assay."""
    sheet = bam_sheet(tmp_path, tag)
    with open(sheet) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    row = next(r for r in rows if r["Assay"] == assay)
    sam = tmp_path / "x.sam"
    sam.write_text(sam_text(REFS["test_genome"], row["Read_layout"] == "PE"))
    row["Read_files"] = str(sam)
    out = plan(tmp_path, tag, write_rows(tmp_path, "sam.tsv", rows))
    assert out.returncode != 0
    assert "SAM files are not accepted; convert to BAM" in out.stdout + out.stderr


def test_merged_bams_are_refused(tmp_path):
    sheet = bam_sheet(tmp_path, "ATAC")
    text = sheet.read_text().splitlines()
    first = text[1].split("\t")
    first[4] = f"{first[4]}+{first[4]}"
    text[1] = "\t".join(first)
    sheet.write_text("\n".join(text) + "\n")
    out = plan(tmp_path, "ATAC", sheet)
    assert out.returncode != 0
    assert "'+'-merge is not supported for bam inputs" in out.stdout + out.stderr


def test_release_removes_the_cache_link_never_the_input(tmp_path):
    """keep_final_bams: false releases an imported BAM like an aligned one,
    and an imported BAM that was coordinate-sorted is a link in the cache
    to the user's file: the link and the index go, the user's BAM stays.
    Runs fetch_aligned_input, import_bam and dispatch_final_bam for real,
    on faked genome files."""
    sheet = bam_sheet(tmp_path, "pombe")
    sid = "WT_ChIP_Input_rep1"
    checkpoint = f"{tmp_path}/results/ChIP/chkpts/map_ChIP__{sid}__Spombe.done"
    nokeep = ("keep_intermediates=custom", "keep_final_bams=False")
    out = plan(tmp_path, "pombe", sheet, checkpoint, "--printshellcmds")
    assert out.returncode == 0, out.stderr[-3000:]
    # the genome's files, faked, oldest first; the FASTA index for real
    for line in re.findall(r"^\s+output: (.*)$", out.stdout, re.M):
        for p in (q.strip() for q in line.split(",")):
            if "/sample_cache/" in p or "/results/" in p:
                continue
            path = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("x")
    fai = tmp_path / "genomes" / "Spombe" / "Spombe.fa.fai"
    fai.write_text("".join(f"{n}\t{ln}\t0\t60\t61\n" for n, ln in REFS["Spombe"]))

    def run(*args):
        cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
               "--nolock", "--cores", "1", *args,
               "--configfile", str(DATA / "test_options_pombe.yaml"),
               "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
               "sample_registration=off", f"sample_file={sheet}", *nokeep]
        return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)

    res = run(checkpoint)
    assert res.returncode == 0, res.stderr[-3000:]
    link = tmp_path / "results" / "ChIP" / "mapped" / f"final__{sid}__Spombe.bam"
    cached = link.resolve(strict=False)
    imported = next((tmp_path / "results" / "sample_cache").glob("s*/Spombe/g*/final.bam"))
    user_bam = imported.resolve()
    assert imported.is_symlink() and user_bam.parent == tmp_path / "inputs"
    assert link.is_symlink() and cached == user_bam
    # Snakemake removes temp links once read; here, by hand
    link.unlink()
    link.with_name(link.name + ".bai").unlink()

    report = f"{tmp_path}/results/ChIP/reports/flagstat_se__{sid}__Spombe.txt"
    res = run(report)
    assert res.returncode == 0, res.stderr[-3000:]
    assert f"Removed {imported} (keep_final_bams: false)" in res.stderr
    assert not imported.is_symlink() and not imported.with_name("final.bam.bai").exists()
    assert user_bam.exists()

    # The sample was run with its BAM used as it is: --force-bam-realign
    # changes nothing for it now.
    track = f"{tmp_path}/results/ChIP/tracks/coverage__{sid}__Spombe.bw"
    out = plan(tmp_path, "pombe", sheet, track, "-p", force=True)
    assert out.returncode == 0, out.stderr[-3000:]
    assert "track_coverage" in jobs(out) and not jobs(out) & READ_JOBS
    assert re.search(r"sample_cache/s[0-9a-z]+/Spombe/g[0-9a-z]+/w[0-9a-z]+/coverage\.bw", out.stdout)


def test_a_moved_bam_is_not_imported_again(tmp_path):
    """A coordinate-sorted BAM is imported as a link to the user's file. Once
    the file is moved (the sheet updated), its content keeps the UID, and the
    links it left dangling are pointed at its new place: nothing is imported
    again. Runs fetch_aligned_input, import_bam and dispatch_final_bam for
    real, on faked genome files."""
    sheet = bam_sheet(tmp_path, "pombe")
    sid = "WT_ChIP_Input_rep1"
    checkpoint = f"{tmp_path}/results/ChIP/chkpts/map_ChIP__{sid}__Spombe.done"
    out = plan(tmp_path, "pombe", sheet, checkpoint, "--printshellcmds")
    assert out.returncode == 0, out.stderr[-3000:]
    for line in re.findall(r"^\s+output: (.*)$", out.stdout, re.M):
        for p in (q.strip() for q in line.split(",")):
            if "/sample_cache/" in p or "/results/" in p:
                continue
            path = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("x")
    fai = tmp_path / "genomes" / "Spombe" / "Spombe.fa.fai"
    fai.write_text("".join(f"{n}\t{ln}\t0\t60\t61\n" for n, ln in REFS["Spombe"]))

    def run(sheet_path, *args):
        cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
               "--nolock", "--cores", "1", *args, checkpoint,
               "--configfile", str(DATA / "test_options_pombe.yaml"),
               "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
               "sample_registration=off", f"sample_file={sheet_path}"]
        return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)

    res = run(sheet)
    assert res.returncode == 0, res.stderr[-3000:]
    imported = next((tmp_path / "results" / "sample_cache").glob("s*/Spombe/g*/final.bam"))
    assert imported.is_symlink() and imported.resolve().parent == tmp_path / "inputs"

    moved = tmp_path / "moved"
    (tmp_path / "inputs").rename(moved)
    text = sheet.read_text().replace(f"{tmp_path}/inputs/", f"{moved}/")
    sheet2 = tmp_path / "moved.tsv"
    sheet2.write_text(text)
    assert not imported.exists()                       # dangling
    res = run(sheet2, "-n")
    assert res.returncode == 0, res.stderr[-3000:]
    assert "Nothing to be done" in res.stdout + res.stderr, res.stdout[-3000:]
    assert imported.resolve().parent == moved
