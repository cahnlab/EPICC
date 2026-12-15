"""Aligned BAM input (aligned_bams: true), planned with a dry-run.

Every test sheet is rewritten so that each row but dmC's reads one aligned
BAM made here (a header with @SQ lines and one mapped read); dmC rows
keep their modBAM/bedMethyl. The plan must fetch and import each file in the
sample cache (fetch_aligned_input, import_bam, import_bismark_bam), cluster
sRNA from the import (cluster_srna_bam), and make no download, trimming,
alignment, FastQC or mapping-stats job. The startup checks are run too: a
row that disagrees with aligned_bams, an unaligned file, a file aligned to
another reference (once the genome's FASTA index exists) and a SAM file
stop the run before any job.

Registration is off, as in the other planning tests.
"""

import csv
import re
import shutil
import subprocess

import pytest

from tests.integration.conftest import REPO_ROOT

DATA = REPO_ROOT / "tests" / "integration" / "data"
REFS = {"Spombe": [("I", 5579133), ("II", 4539804)],
        "test_genome": [("chr1", 100000), ("chr2", 50000)]}

pytestmark = [
    pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not on PATH"),
    pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not on PATH"),
]

READ_JOBS = {"fetch_reads_pe", "fetch_reads_se", "trim_reads_pe", "trim_reads_se",
             "fastqc_raw", "fastqc_trimmed", "fastqc_srna_reads", "align_chip",
             "align_rna", "align_bismark", "map_srna", "deduplicate_srna",
             "deplete_structural_rnas", "count_srna_trimmed_lengths",
             "make_mapping_stats_pe", "make_mapping_stats_se", "make_rna_stats_pe",
             "make_rna_stats_se", "make_mc_stats_pe", "make_mc_stats_se",
             "make_srna_size_stats", "plotting_mapping_stats", "plotting_srna_sizes_stats",
             "link_read_qc", "link_trim_report"}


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


def bam_sheet(tmp_path, tag, *, refs=None, sq=True, keep=lambda row: False):
    """The test sheet `tag` with each row but dmC's (and those `keep`
    selects) reading an aligned BAM of its own, written under tmp_path."""
    with open(DATA / f"test_samples_{tag}.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    fields = list(rows[0].keys())
    inputs = tmp_path / "inputs"
    inputs.mkdir(exist_ok=True)
    for i, row in enumerate(rows):
        if row["Assay"] == "dmC" or keep(row):
            continue
        genome_refs = refs or REFS[row["Genome"]]
        sam = inputs / f"{tag}_{i}.sam"
        sam.write_text(sam_text(genome_refs, row["Read_layout"] == "PE", sq=sq))
        path = inputs / f"{tag}_{i}.bam"
        subprocess.run(["samtools", "view", "-b", "-o", str(path), str(sam)], check=True)
        sam.unlink()
        row["Read_files"] = str(path)
    sheet = tmp_path / f"{tag}_bams.tsv"
    with open(sheet, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return sheet


def plan(tmp_path, tag, sheet, *targets, aligned=True):
    cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
           "-n", "--nolock", "--cores", "1", *targets,
           "--configfile", str(DATA / f"test_options_{tag}.yaml"),
           "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
           "sample_registration=off", f"sample_file={sheet}", f"aligned_bams={aligned}"]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)


def jobs(proc):
    """The rule names of a dry-run's job table."""
    table = proc.stdout.split("Job stats:", 1)[-1].split("Reasons:", 1)[0]
    return {m.group(1) for m in re.finditer(r"^(\w+)\s+\d+$", table, re.M)} - {"total"}


def rows_of(tag, keep=lambda row: True):
    with open(DATA / f"test_samples_{tag}.tsv") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t")
                if r["Assay"] != "dmC" and keep(r)]


@pytest.mark.parametrize("tag, imports", [
    ("pombe", {"import_bam", "cluster_srna_bam", "count_rna", "track_coverage",
               "track_rna_stranded", "track_srna", "dispatch_final_bam",
               "dispatch_rna_alignment", "dispatch_srna_alignment"}),
    ("ChIP", {"import_bam", "track_coverage", "dispatch_final_bam", "calling_peaks_pe"}),
    ("CUT", {"import_bam", "track_coverage", "dispatch_final_bam"}),
    ("ATAC", {"import_bam", "track_coverage", "dispatch_final_bam"}),
    ("RNA", {"import_bam", "count_rna", "dispatch_rna_alignment"}),
    ("sRNA", {"import_bam", "cluster_srna_bam", "track_srna", "dispatch_srna_alignment"}),
    ("mC", {"import_bismark_bam", "extract_bismark", "dispatch_mc_alignment", "track_mc",
            "make_mc_stats_imported", "plotting_mapping_stats"}),
])
def test_full_run_reads_the_imports(tmp_path, tag, imports):
    out = plan(tmp_path, tag, bam_sheet(tmp_path, tag))
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert {"fetch_aligned_input"} | imports <= planned, planned
    # mC keeps its mapping-stats plot: imported Bismark BAMs get a stats row
    # (make_mc_stats_imported), as dmC bedMethyl samples do
    read_jobs = READ_JOBS - {"plotting_mapping_stats"} if tag == "mC" else READ_JOBS
    assert not planned & read_jobs, planned & read_jobs
    # the import's flagstat is the BAM rows' report (sRNA has none)
    reports = re.findall(r"reports/flagstat_(?:pe|se)__\S+\.txt", out.stdout)
    assert bool(reports) == (tag != "sRNA"), reports
    # one fetch per input file; one import per (file, genome)
    n = len(rows_of(tag))
    assert re.search(rf"^fetch_aligned_input\s+{n}$", out.stdout, re.M), out.stdout
    importer = "import_bismark_bam" if tag == "mC" else "import_bam"
    assert re.search(rf"^{importer}\s+{n}$", out.stdout, re.M), out.stdout


def test_map_only_links_every_import(tmp_path):
    out = plan(tmp_path, "pombe", bam_sheet(tmp_path, "pombe"), "map_only")
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert {"dispatch_final_bam", "dispatch_rna_alignment", "dispatch_srna_alignment",
            "link_rna_counts"} <= planned
    assert not planned & READ_JOBS


def test_mc_keeps_dmc_route_and_its_stats(tmp_path):
    """dmC rows are untouched by aligned_bams; bisulfite rows importing BAMs
    get their stats row from make_mc_stats_imported, never from the rules
    that read Bismark's reports, and mC keeps its mapping-stats plot."""
    out = plan(tmp_path, "mC", bam_sheet(tmp_path, "mC"))
    assert out.returncode == 0, out.stderr[-3000:]
    planned = jobs(out)
    assert {"fetch_dmc_input", "convert_dmc_cx", "make_mc_stats_dmc",
            "make_mc_stats_imported", "plotting_mapping_stats"} <= planned
    assert not planned & {"make_mc_stats_pe", "make_mc_stats_se"}


def test_import_paths_are_per_genome_without_trim(tmp_path):
    out = plan(tmp_path, "RNA", bam_sheet(tmp_path, "RNA"), "-p")
    assert out.returncode == 0, out.stderr[-3000:]
    b32 = "[0-9a-hjkmnp-tv-z]{8}"
    assert re.search(rf"sample_cache/s{b32}/test_genome/g{b32}/final\.bam", out.stdout)
    assert re.search(rf"sample_cache/s{b32}/test_genome/g{b32}/counts\.tab", out.stdout)
    assert re.search(rf"sample_cache/s{b32}/aligned_input\.bam", out.stdout)


def test_fastq_row_under_aligned_bams_is_refused(tmp_path):
    sheet = bam_sheet(tmp_path, "ATAC", keep=lambda row: row["Replicate_ID"] == "rep2")
    out = plan(tmp_path, "ATAC", sheet)
    assert out.returncode != 0
    assert "aligned_bams is true, so Read_files must be one aligned BAM file" in out.stderr


def test_bam_row_without_aligned_bams_is_refused(tmp_path):
    out = plan(tmp_path, "ATAC", bam_sheet(tmp_path, "ATAC"), aligned=False)
    assert out.returncode != 0
    assert "EPICC reads only with aligned_bams: true" in out.stderr
    assert "samtools fastq" in out.stderr


def test_unaligned_input_is_refused_at_startup(tmp_path):
    sheet = bam_sheet(tmp_path, "ATAC", sq=False)
    out = plan(tmp_path, "ATAC", sheet)
    assert out.returncode != 0
    assert "has no @SQ line, so it is not aligned" in out.stderr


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
@pytest.mark.parametrize("aligned", [True, False])
def test_sam_is_refused(tmp_path, tag, assay, aligned):
    """Alignments come as BAM only, for every assay, aligned_bams or not."""
    sheet = bam_sheet(tmp_path, tag)
    with open(sheet) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    row = next(r for r in rows if r["Assay"] == assay)
    sam = tmp_path / "x.sam"
    sam.write_text(sam_text(REFS["test_genome"], row["Read_layout"] == "PE"))
    row["Read_files"] = str(sam)
    with open(sheet, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out = plan(tmp_path, tag, sheet, aligned=aligned)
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
               "sample_registration=off", f"sample_file={sheet}", "aligned_bams=True", *nokeep]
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
