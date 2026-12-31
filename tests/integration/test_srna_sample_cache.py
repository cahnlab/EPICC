"""sRNA in the sample cache: the shared download and trimming, then NEXTflex
deduplication once per trimmed read set (nextflex/, no digest), then per
genome structural-RNA depletion and ShortStack, each under its own digest.
A renamed sample reruns only its links, and a setting moves only its own
step and what follows.

Plans the sRNA test sheet (local mock inputs) with registration off.
"""

import os
import re
import shutil
import subprocess

import pytest

from tests.integration.conftest import REPO_ROOT

OPTIONS = str(REPO_ROOT / "tests" / "integration" / "data" / "test_options_sRNA.yaml")
SHEET = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_sRNA.tsv"
G = "test_genome"
SID = "WT_sRNA_rep1"
B32 = "[0-9a-z]{8}"

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")


def snakemake(tmp_path, sheet, *args, config=()):
    cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
           "--nolock", "--cores", "1", "--configfile", OPTIONS,
           "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
           "sample_registration=off", f"sample_file={sheet}", *config, *args]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)


def plan(tmp_path, sheet, *targets, config=()):
    res = snakemake(tmp_path, sheet, "--dry-run", "--printshellcmds", "--", *targets,
                    config=config)
    assert res.returncode == 0, res.stderr[-3000:] + res.stdout[-3000:]
    return res.stdout


def jobs(out):
    return set(re.findall(r"^rule (\w+):", out, flags=re.M))


def outputs(out):
    return [p.strip() for line in re.findall(r"^\s+output: (.*)$", out, flags=re.M)
            for p in line.split(",")]


def cached(out, name):
    return next(p for p in outputs(out) if p.endswith("/" + name))


def checkpoint(tmp_path, sid=SID):
    return f"{tmp_path}/results/sRNA/chkpts/map_sRNA__{sid}__{G}.done"


def stats(tmp_path, sid=SID):
    return f"{tmp_path}/results/sRNA/reports/sizes_stats__{sid}__{G}.txt"


# Temp outputs: absent after a real run. keep_trimmed_fastqs keeps all
# but the raw reads.
TEMP = ("/raw__R0.fastq.gz", "/trim__R0.fastq.gz", "/nextflex/deduplicated.fastq.gz",
        "/filtered.fastq.gz")


def logs(out):
    return [p.strip() for line in re.findall(r"^\s+log: (.*)$", out, flags=re.M)
            for p in line.split(",")]


def fake_cache(tmp_path, out, temp=TEMP):
    """Fake every kept cache output, cache log and genome file of a plan;
    temp reads and the results side stay absent, as after a real run. The
    cache's logs are kept, and dispatch_srna_alignment reads ShortStack's."""
    for p in outputs(out) + logs(out):
        if any(t in p for t in temp) or (
                "/results/" in p and "/results/sample_cache/" not in p):
            continue
        path = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.name == "structural_rnas_bt2_index":
            path.mkdir(exist_ok=True)
        else:
            path.write_text("x")


@pytest.fixture
def renamed(tmp_path):
    """The sRNA sheet with WT rep1 renamed to rep9."""
    rows = []
    for line in SHEET.read_text().splitlines(keepends=True):
        f = line.split("\t")
        if f[0] == "sRNA" and f[2] == "genotype:WT" and f[3] == "rep1":
            f[3] = "rep9"
        rows.append("\t".join(f))
    b = tmp_path / "b.tsv"
    b.write_text("".join(rows))
    return b


def test_depletion_and_shortstack_run_in_the_cache(tmp_path):
    out = plan(tmp_path, SHEET, checkpoint(tmp_path))
    assert {"fetch_reads_se", "trim_reads_se", "deplete_structural_rnas", "map_srna",
            "dispatch_srna_alignment"} <= jobs(out)
    assert "deduplicate_srna" not in jobs(out)   # nextflex off in the test options
    assert re.search(rf"/sample_cache/s{B32}/t{B32}/{G}/d{B32}/filtered\.fastq\.gz$",
                     cached(out, "filtered.fastq.gz"))
    bam = cached(out, "condensed.bam")
    assert re.search(rf"/sample_cache/s{B32}/t{B32}/{G}/k{B32}/condensed\.bam$", bam)
    # ShortStack reads the depletion of the same trim directory
    assert cached(out, "filtered.fastq.gz").rsplit("/", 3)[0] == bam.rsplit("/", 3)[0]


def test_nextflex_deduplicates_once_in_the_trim_directory(tmp_path):
    out = plan(tmp_path, SHEET, stats(tmp_path), config=("nextflex_v3_deduplication=True",))
    assert "deduplicate_srna" in jobs(out)
    dedup = cached(out, "deduplicated.fastq.gz")
    assert re.search(rf"/sample_cache/s{B32}/t{B32}/nextflex/deduplicated\.fastq\.gz$", dedup)


def test_trimmed_fastqs_skip_nextflex(tmp_path):
    """Reads that come trimmed go straight to mapping: no deduplication,
    its FastQC or its length table, and a warning names the setting."""
    res = snakemake(tmp_path, SHEET, "--dry-run", "--printshellcmds", "--",
                    checkpoint(tmp_path), stats(tmp_path),
                    config=("nextflex_v3_deduplication=True", "trimmed_fastqs=True"))
    assert res.returncode == 0, res.stderr[-3000:]
    assert "deduplicate_srna" not in jobs(res.stdout)
    assert "nextflex/" not in res.stdout   # no read set, FastQC or length table
    assert "nextflex_v3_deduplication is ignored with trimmed_fastqs" in res.stderr


def test_nextflex_warning_needs_srna_rows(tmp_path):
    """Both settings on, but no sRNA sample: no warning about NEXTflex."""
    chip = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
    res = snakemake(tmp_path, chip, "--dry-run", "--", "map_only",
                    config=("nextflex_v3_deduplication=True", "trimmed_fastqs=True"))
    assert res.returncode == 0, res.stderr[-3000:]
    assert "nextflex_v3_deduplication is ignored" not in res.stderr


@pytest.mark.parametrize("sizes, message", [
    ("srna_heatmap_sizes=[21,26]", "srna_heatmap_sizes: 26 nt is outside the track sizes"),
    ("srna_heatmap_sizes=[21,22,21]", "srna_heatmap_sizes: 21 nt is listed twice"),
    ("srna_max_size=20", "srna_max_size (20) is below srna_min_size (21)"),
    ("srna_min_size=14", "srna_min_size (14) is below the sRNA min_read_length (15)"),
])
def test_sizes_are_checked_without_srna_samples(tmp_path, sizes, message):
    """The sRNA sizes are checked on every run: an options file is refused
    the same way whatever sheet it runs with."""
    chip = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
    res = snakemake(tmp_path, chip, "--dry-run", "--", "map_only", config=(sizes,))
    assert res.returncode != 0
    assert message in res.stderr


def test_valid_sizes_plan_a_run_without_srna_samples(tmp_path):
    chip = REPO_ROOT / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
    res = snakemake(tmp_path, chip, "--dry-run", "--", "map_only",
                    config=("srna_heatmap_sizes=22",))
    assert res.returncode == 0, res.stderr[-3000:]


def test_heatmap_size_outside_the_tracks_stops_the_run(tmp_path):
    res = snakemake(tmp_path, SHEET, "--dry-run", "--", checkpoint(tmp_path),
                    config=("srna_heatmap_sizes=[21,26]",))
    assert res.returncode != 0
    assert "srna_heatmap_sizes: 26 nt is outside the track sizes" in res.stderr


def test_repeated_heatmap_size_stops_the_run(tmp_path):
    res = snakemake(tmp_path, SHEET, "--dry-run", "--", checkpoint(tmp_path),
                    config=("srna_heatmap_sizes=[21,22,21]",))
    assert res.returncode != 0
    assert "srna_heatmap_sizes: 21 nt is listed twice" in res.stderr


def test_quoted_and_single_sizes_plan_the_tracks(tmp_path):
    """Quoted track sizes and a single heatmap size reach the rules as ints:
    every size of the range is linked, the single size is plotted."""
    extra = tmp_path / "sizes.yaml"
    extra.write_text('srna_min_size: "21"\nsrna_max_size: "24"\nsrna_heatmap_sizes: 22\n')
    res = snakemake(tmp_path, SHEET, "--dry-run", "--printshellcmds",
                    "--configfile", OPTIONS, str(extra), "--", "all")
    assert res.returncode == 0, res.stderr[-3000:]
    sizes = set(re.findall(r"/results/sRNA/tracks/[^ ]*__(\d+)nt__plus\.bw", res.stdout))
    assert sizes == {"21", "22", "23", "24"}, sizes


def test_without_depletion_shortstack_reads_the_trimmed_reads(tmp_path):
    extra = tmp_path / "nodeplete.yaml"
    extra.write_text("structural_rna_classes:\n  filter: []\n")
    res = snakemake(tmp_path, SHEET, "--dry-run", "--printshellcmds",
                    "--configfile", OPTIONS, str(extra), "--", checkpoint(tmp_path))
    assert res.returncode == 0, res.stderr[-3000:]
    assert "deplete_structural_rnas" not in jobs(res.stdout)
    assert "map_srna" in jobs(res.stdout)


def test_renamed_sample_reruns_only_its_links(tmp_path, renamed):
    fake_cache(tmp_path, plan(tmp_path, SHEET, checkpoint(tmp_path), stats(tmp_path)))
    out = plan(tmp_path, renamed, checkpoint(tmp_path, "WT_sRNA_rep9"))
    assert jobs(out) == {"dispatch_srna_alignment"}, out


def test_shortstack_setting_moves_only_its_digest(tmp_path):
    first = plan(tmp_path, SHEET, checkpoint(tmp_path))
    fake_cache(tmp_path, first)
    out = plan(tmp_path, SHEET, checkpoint(tmp_path),
               config=('shortstack_params=--mmap u --dicermin 20 --dicermax 24',))
    assert "map_srna" in jobs(out)
    assert cached(out, "condensed.bam") != cached(first, "condensed.bam")
    # the depletion digest is unchanged (its temp reads are made again)
    assert cached(out, "filtered.fastq.gz") == cached(first, "filtered.fastq.gz")
    assert "--dicermin 20" in out


def depletion_dir(tmp_path, extra, *config):
    """The depletion's cache path, planned with an extra options file."""
    res = snakemake(tmp_path, SHEET, "--dry-run", "--printshellcmds",
                    "--configfile", OPTIONS, str(extra), "--", checkpoint(tmp_path),
                    config=config)
    assert res.returncode == 0, res.stderr[-3000:]
    return cached(res.stdout, "filtered.fastq.gz")


def test_infernal_threshold_moves_the_depletion_digest(tmp_path):
    """With Rfam-derived structural RNAs, cmscan's threshold sets which RNAs
    the index holds, so it moves the depletion digest."""
    extra = tmp_path / "rfam.yaml"
    extra.write_text(f'genomes:\n  {G}:\n    structural_rna_fafile: "<auto>"\n')
    assert (depletion_dir(tmp_path, extra)
            != depletion_dir(tmp_path, extra, "infernal_threshold=1e-5"))


def test_infernal_threshold_leaves_a_given_structural_rna_file_alone(tmp_path):
    """An explicit structural_rna_fafile (the test options set one) is used
    as given: no cmscan, so the threshold is no part of its digest."""
    first = plan(tmp_path, SHEET, checkpoint(tmp_path))
    out = plan(tmp_path, SHEET, checkpoint(tmp_path), config=("infernal_threshold=1e-5",))
    assert cached(out, "filtered.fastq.gz") == cached(first, "filtered.fastq.gz")


def test_shortstack_output_is_linked_into_results(tmp_path):
    """MIRNAs/, Results.gff3 and the strucVis plots stay in the cache's
    shortstack/ folder; the results tree links it next to the BAM."""
    out = plan(tmp_path, SHEET, checkpoint(tmp_path))
    bam = cached(out, "condensed.bam")
    mapped = f"{tmp_path}/results/sRNA/mapped/{SID}__{G}"
    m = re.search(rf'ln -sfn "([^"]+)" "\$\(dirname "{re.escape(mapped)}/Results\.txt"\)/shortstack"',
                  out)
    assert m, out
    assert os.path.normpath(os.path.join(mapped, m.group(1))) == \
        os.path.join(os.path.dirname(bam), "shortstack")


def test_size_stats_read_the_cached_length_tables(tmp_path):
    out = plan(tmp_path, SHEET, stats(tmp_path))
    assert {"count_srna_trimmed_lengths", "make_srna_size_stats"} <= jobs(out)
    assert cached(out, "trim_lengths.txt").endswith("/trim_lengths.txt")
    assert re.search(rf"/{G}/d{B32}/lengths\.txt$", cached(out, "lengths.txt"))


def test_dedup_and_depletion_fastqc_are_copied(tmp_path):
    reports = f"{tmp_path}/results/sRNA/reports"
    out = plan(tmp_path, SHEET, f"{reports}/deduplicated__{SID}__R0_fastqc.html",
               f"{reports}/filtered__{SID}__{G}__R0_fastqc.html",
               config=("nextflex_v3_deduplication=True",))
    assert "fastqc_srna_reads" in jobs(out) and "copy_read_qc" in jobs(out)
    html = [p for p in outputs(out) if p.endswith("_fastqc.html") and "/sample_cache/" in p]
    assert any(p.endswith("/nextflex/qc/deduplicated_fastqc.html") for p in html)
    assert any(re.search(rf"/{G}/d{B32}/qc/filtered_fastqc\.html$", p) for p in html)


def test_fastp_reports_are_copied_into_results(tmp_path):
    """The cache's fastp reports are copied into results/sRNA/reports as
    trim_se__<Sample_ID>.json/.html."""
    out = plan(tmp_path, SHEET, f"{tmp_path}/results/sRNA/chkpts/sRNA_analysis__test_sRNA__{G}.done")
    reports = [p for p in outputs(out) if "/results/sRNA/reports/trim_se__" in p]
    assert {p.rsplit("/", 1)[1] for p in reports} >= {f"trim_se__{SID}.json", f"trim_se__{SID}.html"}
    assert "copy_trim_report" in jobs(out)


def test_paired_end_srna_is_refused(tmp_path):
    """The sRNA steps take one read file: a pair would be downloaded and
    trimmed as single-end, keeping R1 alone, so the sheet is refused."""
    pair = [tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"]
    src = REPO_ROOT / "tests" / "integration" / "data" / "mock_inputs" / "srna_wt_rep1_R0.fq.gz"
    for p in pair:
        shutil.copy(src, p)
    lines = SHEET.read_text().splitlines(keepends=True)
    f = lines[1].split("\t")
    f[4], f[5] = f"{pair[0]},{pair[1]}", "PE"
    sheet = tmp_path / "pe.tsv"
    sheet.write_text(lines[0] + "\t".join(f) + "".join(lines[2:]))
    res = snakemake(tmp_path, sheet, "--dry-run", "--", checkpoint(tmp_path))
    assert res.returncode != 0
    assert "Small RNA libraries are single-end" in res.stdout + res.stderr


def test_fastqc_of_every_read_set_is_made_and_copied(tmp_path):
    """FastQC always runs: a full run makes every read set's report in the
    cache and copies it into results/sRNA/reports."""
    done = f"{tmp_path}/results/sRNA/chkpts/sRNA_analysis__test_sRNA__{G}.done"
    out = plan(tmp_path, SHEET, done)
    assert {"fastqc_raw", "fastqc_trimmed", "fastqc_srna_reads", "copy_read_qc"} <= jobs(out)
    links = {p.rsplit("/", 1)[1] for p in outputs(out) if "/results/sRNA/reports/" in p}
    assert {f"raw__{SID}__R0_fastqc.html", f"trim__{SID}__R0_fastqc.html",
            f"filtered__{SID}__{G}__R0_fastqc.html"} <= links



def test_second_run_remakes_no_reads(tmp_path):
    """After a finished run the FastQC reports exist, so a second run asks
    for no temp reads: nothing is fetched, trimmed, depleted or mapped again."""
    done = f"{tmp_path}/results/sRNA/chkpts/sRNA_analysis__test_sRNA__{G}.done"
    fake_cache(tmp_path, plan(tmp_path, SHEET, done, config=("nextflex_v3_deduplication=True",)))
    again = jobs(plan(tmp_path, SHEET, done, config=("nextflex_v3_deduplication=True",)))
    assert not again & {"fetch_reads_se", "trim_reads_se", "deduplicate_srna", "fastqc_raw",
                        "fastqc_trimmed", "fastqc_srna_reads", "deplete_structural_rnas",
                        "map_srna"}, again


def _add_a_genome(tmp_path, nextflex, keep):
    """Plan map_only for the sheet, fake the finished run, then plan it
    again with the sRNA samples also mapped to a second genome."""
    import yaml
    cfg = yaml.safe_load(open(OPTIONS))
    cfg["genomes"]["genome_two"] = dict(cfg["genomes"][G])
    opts = tmp_path / "opts.yaml"
    opts.write_text(yaml.safe_dump(cfg))
    two = tmp_path / "two.tsv"
    two.write_text("".join(
        "\t".join([f[0], f"{G},genome_two", *f[2:]]) if f[0] == "sRNA" and f[1] == G
        else "\t".join(f)
        for f in (line.split("\t") for line in SHEET.read_text().splitlines(keepends=True))))
    conf = (f"nextflex_v3_deduplication={nextflex}",)
    if keep:
        conf += ("keep_intermediates=custom", "keep_trimmed_fastqs=True")

    def run_plan(sheet):
        res = snakemake(tmp_path, sheet, "--dry-run", "--printshellcmds",
                        "--configfile", str(opts), "--", "map_only", config=conf)
        assert res.returncode == 0, res.stderr[-3000:] + res.stdout[-3000:]
        return res.stdout

    first = run_plan(SHEET)
    fake_cache(tmp_path, first, TEMP[:1] if keep else TEMP)
    for p in outputs(first):   # the results-side links, as after a real run
        if "/results/" in p and "/sample_cache/" not in p:
            path = tmp_path / p.split(str(tmp_path) + "/", 1)[1]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("x")
    out = run_plan(two)
    genomes = set()
    for block in out.split("\n\n"):
        if re.search(r"^rule (deplete_structural_rnas|map_srna):", block, flags=re.M):
            line = block.split("output:", 1)[1].split("\n", 1)[0]
            genomes.add("genome_two" if "genome_two" in line else G)
    return jobs(out), genomes


UPSTREAM = {"fetch_reads_se", "trim_reads_se"}


@pytest.mark.parametrize("nextflex", [False, True])
def test_adding_a_genome_remakes_the_temp_reads_by_default(tmp_path, nextflex):
    """By default the processed reads are temp, so a genome added later
    makes them again, and Snakemake then reruns the depletion and ShortStack
    of the genome already done ("Input files updated by another job");
    keep_trimmed_fastqs avoids it."""
    ran, genomes = _add_a_genome(tmp_path, nextflex, keep=False)
    upstream = UPSTREAM | ({"deduplicate_srna"} if nextflex else set())
    assert upstream <= ran, ran
    assert genomes == {G, "genome_two"}, genomes


@pytest.mark.parametrize("nextflex", [False, True])
def test_adding_a_genome_reruns_nothing_done_with_kept_reads(tmp_path, nextflex):
    """keep_trimmed_fastqs keeps the trimmed, deduplicated and depleted sRNA
    reads, so a genome added later reads them: nothing is fetched, trimmed
    or deduplicated again, and only the new genome is depleted and mapped."""
    ran, genomes = _add_a_genome(tmp_path, nextflex, keep=True)
    assert not ran & (UPSTREAM | {"deduplicate_srna"}), ran
    assert genomes == {"genome_two"}, genomes


def test_trimmed_input_gets_depletion_fastqc_but_no_dedup(tmp_path):
    """Trimmed reads go straight to mapping: depletion and its FastQC still
    run, NEXTflex deduplication does not, whatever the setting."""
    out = plan(tmp_path, SHEET, "map_only",
               config=("trimmed_fastqs=True", "nextflex_v3_deduplication=True"))
    html = [p for p in outputs(out) if p.endswith("_fastqc.html")]
    assert not any("/nextflex/" in p for p in html)
    assert any(p.endswith("/qc/filtered_fastqc.html") for p in html)
    assert not {"fastqc_raw", "deduplicate_srna"} & jobs(out)

def test_map_only_makes_the_cache_qc(tmp_path):
    out = plan(tmp_path, SHEET, "map_only")
    assert {"fastqc_srna_reads", "fastqc_trimmed", "fastqc_raw"} <= jobs(out)


def joint_counts(tmp_path):
    return f"{tmp_path}/results/sRNA/clusters/test_sRNA__{G}__on_new_clusters/Counts.txt"


def clusters_bed(tmp_path, sid=SID):
    return f"{tmp_path}/results/sRNA/mapped/{sid}__{G}/clusters.bed"


def test_track_sizes_leave_the_dicer_range_alone(tmp_path):
    out = plan(tmp_path, SHEET, joint_counts(tmp_path), clusters_bed(tmp_path),
               config=("srna_min_size=18", "srna_max_size=30"))
    assert "--dicermin 21 --dicermax 24" in out
    assert "-v m=21 -v n=24" in out


def test_dicer_range_of_shortstack_params_reaches_the_joint_run(tmp_path):
    out = plan(tmp_path, SHEET, joint_counts(tmp_path), clusters_bed(tmp_path),
               config=("shortstack_params=--mmap u --dicermin 20 --dicermax 25",))
    assert out.count("--dicermin 20 --dicermax 25") >= 2  # per-sample and joint
    assert "-v m=20 -v n=25" in out


def test_mapped_reads_are_counted_for_that_normalization_only(tmp_path):
    with open(OPTIONS) as f:
        name = re.search(r"^analysis_name: *\"?([^\"\s]+)", f.read(), re.M).group(1)
    target = f"{tmp_path}/results/sRNA/chkpts/calling_differential_sRNA_clusters__{name}__{G}__on_new_clusters.done"
    for normalization in ("tmm", "mapped_reads"):
        extra = tmp_path / f"{normalization}.yaml"
        extra.write_text(f"srna_deg_options:\n  normalization: {normalization}\n")
        res = snakemake(tmp_path, SHEET, "--dry-run", "--printshellcmds",
                        "--configfile", OPTIONS, str(extra), "--", target)
        assert res.returncode == 0, res.stderr[-3000:]
        assert re.search(rf"R_call_srna_DEGs\.R.* {normalization}$", res.stdout, re.M)
        assert len(re.findall(r"^rule count_mapped_srna_reads:", res.stdout, re.M)) == (
            5 if normalization == "mapped_reads" else 0)
