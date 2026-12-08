"""Per-replicate bigwig tracks in the sample cache (sample_tracks.smk): each
replicate's tracks are made under the directory they read, in a track digest,
and linked into results/<env>/tracks/. A renamed sample needs only the links,
even after its BAM or CX report was released; a track setting moves only the
track digest. Merged tracks stay in results/, and so do ChIP and ATAC
replicate tracks under aligned_bams.

Plans the test sheets (local mock inputs) with registration off.
"""

import re
import shutil
import subprocess

import pytest

from tests.integration.conftest import REPO_ROOT

DATA = REPO_ROOT / "tests" / "integration" / "data"
B32 = "[0-9a-z]{8}"

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")

# env -> (sheet/options tag, genome, the replicate renamed (Assay, Levels,
# Replicate_ID), its old and new Sample_ID, a track of it (results-relative,
# {sid} for the Sample_ID), the cache rule and the cached file's path tail)
CASES = {
    "ChIP": ("pombe", "Spombe", ("ChIP", "genotype:WT", "rep1", "Input"),
             "WT_ChIP_Input_rep1", "WT_ChIP_Input_rep9",
             "ChIP/tracks/coverage__{sid}__Spombe.bw", "track_coverage",
             rf"/a{B32}/w{B32}/coverage\.bw$"),
    "ATAC": ("ATAC", "test_genome", ("ATAC", "genotype:WT", "rep1", ""),
             "WT_ATAC_rep1", "WT_ATAC_rep9",
             "ATAC/tracks/coverage__final__{sid}__test_genome.bw", "track_coverage",
             rf"/a{B32}/w{B32}/coverage\.bw$"),
    "RNA": ("pombe", "Spombe", ("RNAseq", "genotype:WT", "rep1", ""),
            "WT_RNA_rep1", "WT_RNA_rep9",
            "RNA/tracks/{sid}__Spombe__plus.bw", "track_rna_stranded",
            rf"/r{B32}/w{B32}/plus\.bw$"),
    "sRNA": ("pombe", "Spombe", ("sRNA", "genotype:WT", "rep1", ""),
             "WT_sRNA_rep1", "WT_sRNA_rep9",
             "sRNA/tracks/{sid}__Spombe__21nt__plus.bw", "track_srna",
             rf"/k{B32}/w{B32}/21nt__plus\.bw$"),
    "mC": ("mC", "test_genome", ("WGBS", "genotype:WT,tissue:leaf", "rep1", ""),
           "WT_leaf_WGBS_rep1", "WT_leaf_WGBS_rep9",
           "mC/chkpts/bigwig__{sid}__test_genome.done", "track_mc",
           rf"/x{B32}/w{B32}/CG\.bw$"),
}


def snakemake(tmp_path, tag, sheet, *args, config=(), configfiles=()):
    cmd = ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
           "--nolock", "--cores", "1",
           "--configfile", str(DATA / f"test_options_{tag}.yaml"), *configfiles,
           "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
           "sample_registration=off", f"sample_file={sheet}", *config, *args]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)


def plan(tmp_path, tag, sheet, *targets, **kw):
    res = snakemake(tmp_path, tag, sheet, "--dry-run", "--printshellcmds", "--", *targets, **kw)
    assert res.returncode == 0, res.stderr[-3000:] + res.stdout[-3000:]
    return res.stdout


def jobs(out):
    return set(re.findall(r"^rule (\w+):", out, flags=re.M))


def outputs(out):
    return [p.strip() for line in re.findall(r"^\s+output: (.*)$", out, flags=re.M)
            for p in line.split(",")]


def local(tmp_path, p):
    return tmp_path / p.split(str(tmp_path) + "/", 1)[1]


def fake_cache(tmp_path, out):
    """Fake every kept cache output and genome file of a plan, tracks
    last; temp reads and the results side stay absent, as after a run."""
    later = []
    for p in outputs(out):
        if p.endswith(".fastq.gz") or ("/results/" in p and "/results/sample_cache/" not in p):
            continue
        path = local(tmp_path, p)
        if re.search(rf"/w{B32}/", p):
            later.append(path)
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.name.endswith("index"):
            path.mkdir(exist_ok=True)
        else:
            path.write_text("x")
    for path in later:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("x")


def renamed_sheet(tmp_path, tag, row, old, new):
    """The test sheet with one replicate's Replicate_ID changed to rep9,
    and the Controls that name it."""
    assay, levels, rep, target = row
    lines = []
    for line in (DATA / f"test_samples_{tag}.tsv").read_text().splitlines(keepends=True):
        f = line.split("\t")
        if f[0] == assay and f[2] == levels and f[3] == rep and f[6] == target:
            f[3] = "rep9"
        lines.append("\t".join(f).replace(old, new))
    b = tmp_path / "b.tsv"
    b.write_text("".join(lines))
    return b


@pytest.mark.parametrize("env", CASES)
def test_replicate_tracks_are_made_in_the_cache(tmp_path, env):
    tag, _, _, old, _, track, rule, tail = CASES[env]
    out = plan(tmp_path, tag, DATA / f"test_samples_{tag}.tsv",
               f"{tmp_path}/results/{track.format(sid=old)}")
    assert rule in jobs(out)
    assert ({"link_mc_tracks"} if env == "mC" else {"link_track"}) <= jobs(out)
    assert any(re.search(tail, p) and "/sample_cache/" in p for p in outputs(out)), out
    # the env rules make merged tracks only
    assert not jobs(out) & {"track_copied_chip", "track_merged_atac", "track_merged_mc",
                            "track_merged_rna_stranded", "track_merged_srna",
                            "filter_size_srna_sample", "atac_shift_bam"}


@pytest.mark.parametrize("env", CASES)
def test_renamed_sample_reruns_only_its_track_links(tmp_path, env):
    tag, _, row, old, new, track, _, _ = CASES[env]
    sheet = DATA / f"test_samples_{tag}.tsv"
    fake_cache(tmp_path, plan(tmp_path, tag, sheet, f"{tmp_path}/results/{track.format(sid=old)}"))
    out = plan(tmp_path, tag, renamed_sheet(tmp_path, tag, row, old, new),
               f"{tmp_path}/results/{track.format(sid=new)}")
    assert jobs(out) == ({"link_mc_tracks"} if env == "mC" else {"link_track"}), out


def test_track_link_is_relative(tmp_path):
    tag, _, _, old, _, track, _, _ = CASES["RNA"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    target = f"{tmp_path}/results/{track.format(sid=old)}"
    fake_cache(tmp_path, plan(tmp_path, tag, sheet, target))
    res = snakemake(tmp_path, tag, sheet, "--", target)
    assert res.returncode == 0, res.stderr[-3000:]
    link = local(tmp_path, target)
    assert link.is_symlink() and not link.readlink().is_absolute()
    assert str(link.readlink()).startswith("../../sample_cache/s")
    assert link.read_text() == "x"


def test_released_bam_is_not_needed_for_tracks_or_counts(tmp_path):
    """RNA: a renamed sample whose cached BAM was released needs only links
    for its tracks and its gene counts (link_rna_counts is apart from the
    BAM links)."""
    tag, _, row, old, new, track, _, _ = CASES["RNA"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    counts = "RNA/DEG/counts__{sid}__Spombe.tab"
    out = plan(tmp_path, tag, sheet, f"{tmp_path}/results/{track.format(sid=old)}",
               f"{tmp_path}/results/{counts.format(sid=old)}")
    fake_cache(tmp_path, out)
    for p in outputs(out):
        if p.endswith("/final.bam") or p.endswith("/final.bam.bai"):
            local(tmp_path, p).unlink()
    out = plan(tmp_path, tag, renamed_sheet(tmp_path, tag, row, old, new),
               f"{tmp_path}/results/{track.format(sid=new)}",
               f"{tmp_path}/results/{counts.format(sid=new)}")
    assert jobs(out) == {"link_track", "link_rna_counts"}, out


def test_released_cx_report_is_not_needed_for_mc_tracks(tmp_path):
    tag, _, row, old, new, track, _, _ = CASES["mC"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    out = plan(tmp_path, tag, sheet, f"{tmp_path}/results/{track.format(sid=old)}")
    fake_cache(tmp_path, out)
    for p in outputs(out):
        if p.endswith("/CX_report.txt.gz") or p.endswith("/final.bam"):
            local(tmp_path, p).unlink()
    out = plan(tmp_path, tag, renamed_sheet(tmp_path, tag, row, old, new),
               f"{tmp_path}/results/{track.format(sid=new)}")
    assert jobs(out) == {"link_mc_tracks"}, out


def test_track_setting_moves_only_the_track_digest(tmp_path):
    tag, _, _, old, _, track, _, tail = CASES["ChIP"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    target = f"{tmp_path}/results/{track.format(sid=old)}"
    first = plan(tmp_path, tag, sheet, target)
    fake_cache(tmp_path, first)
    extra = tmp_path / "binsize.yaml"
    extra.write_text("chip_tracks:\n  binsize: 50\n")
    out = plan(tmp_path, tag, sheet, target, configfiles=(str(extra),))
    assert jobs(out) == {"track_coverage", "link_track"}, out
    old_bw = next(p for p in outputs(first) if re.search(tail, p))
    new_bw = next(p for p in outputs(out) if re.search(tail, p))
    assert old_bw != new_bw and old_bw.rsplit("/", 2)[0] == new_bw.rsplit("/", 2)[0]
    assert "-bs 50" in out


def test_mc_contexts_move_only_the_track_digest(tmp_path):
    tag, _, _, old, _, track, _, _ = CASES["mC"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    target = f"{tmp_path}/results/{track.format(sid=old)}"
    fake_cache(tmp_path, plan(tmp_path, tag, sheet, target))
    out = plan(tmp_path, tag, sheet, target, config=("methylation_contexts=[CG]",))
    assert jobs(out) == {"track_mc", "link_mc_tracks"}, out


def test_aligned_bams_keeps_chip_replicate_tracks_in_results(tmp_path):
    tag, _, _, old, _, track, _, _ = CASES["ChIP"]
    out = plan(tmp_path, tag, DATA / f"test_samples_{tag}.tsv",
               f"{tmp_path}/results/{track.format(sid=old)}", config=("aligned_bams=True",))
    assert "track_copied_chip" in jobs(out)
    assert not jobs(out) & {"track_coverage", "link_track"}


def test_merged_tracks_stay_in_results(tmp_path):
    out = plan(tmp_path, "pombe", DATA / "test_samples_pombe.tsv",
               f"{tmp_path}/results/sRNA/tracks/sRNA__WT__Spombe__21nt__plus.bw",
               f"{tmp_path}/results/RNA/tracks/RNAseq__WT__Spombe__plus.bw")
    assert {"track_merged_srna", "track_merged_rna_stranded"} <= jobs(out)
    # their replicates' tracks are not asked for: merging reads the BAMs
    assert not jobs(out) & {"track_srna", "track_rna_stranded"}


def test_map_only_makes_rna_counts_but_no_tracks(tmp_path):
    """The gene counts are linked apart from the BAM (link_rna_counts), so
    map_only asks for them itself; tracks are not part of mapping."""
    out = plan(tmp_path, "pombe", DATA / "test_samples_pombe.tsv", "map_only")
    assert {"count_rna", "link_rna_counts"} <= jobs(out)
    assert not {j for j in jobs(out) if j.startswith("track_") or j.startswith("link_track")}


G_MC = CASES["mC"][1]


def test_mc_links_point_at_their_own_track(tmp_path):
    """link_mc_tracks pairs its nine inputs with its first nine outputs (the
    touch file is last): each link must reach the cached file of its name."""
    tag, _, _, old, _, track, _, _ = CASES["mC"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    target = f"{tmp_path}/results/{track.format(sid=old)}"
    out = plan(tmp_path, tag, sheet, target)
    fake_cache(tmp_path, out)
    for p in outputs(out):
        if re.search(rf"/w{B32}/[^/]+\.bw$", p):
            local(tmp_path, p).write_text(p.rsplit("/", 1)[1])
    res = snakemake(tmp_path, tag, sheet, "--", target)
    assert res.returncode == 0, res.stderr[-3000:]
    links = sorted((tmp_path / "results" / "mC" / "tracks").glob(f"{old}__{G_MC}__*.bw"))
    assert len(links) == 9
    for link in links:
        assert link.is_symlink()
        assert link.read_text() == link.name.split(f"{old}__{G_MC}__", 1)[1]


def test_every_rna_replicate_gets_its_bam_link(tmp_path):
    """A full run links every RNA replicate's BAM, merged or not: tracks and
    counts read the cache, so the BAM link (and the LINKED marker that
    keep_final_bams: false needs to release the cached BAM) is asked for
    by itself."""
    sheet = tmp_path / "one_rep.tsv"
    rows = (DATA / "test_samples_RNA.tsv").read_text().splitlines(keepends=True)
    sheet.write_text("".join(r for r in rows if r.split("\t")[3] != "rep2"))
    res = subprocess.run(
        ["snakemake", "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"), "--nolock",
         "--cores", "1", "--configfile", str(DATA / "test_options_RNA.yaml"),
         "--config", f"output_dir={tmp_path}/results", f"genome_dir={tmp_path}/genomes",
         "sample_registration=off", f"sample_file={sheet}", "--dry-run", "--", "all"],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-3000:]
    count = lambda rule: int(re.search(rf"^{rule}\s+(\d+)$", res.stdout, re.M).group(1))
    assert count("dispatch_rna_alignment") == count("align_rna") == len(rows) - 1 - sum(
        r.split("\t")[3] == "rep2" for r in rows)


def test_heatmap_size_outside_the_track_range_stops_the_run(tmp_path):
    """Tracks are built for srna_min_size..srna_max_size only; a heatmap
    size outside it stops planning, naming the settings to change."""
    tag = CASES["sRNA"][0]
    res = snakemake(tmp_path, tag, DATA / f"test_samples_{tag}.tsv", "--dry-run",
                    config=("srna_min_size=21", "srna_max_size=24",
                            "srna_heatmap_sizes=[19,21]"))
    assert res.returncode != 0
    err = res.stderr + res.stdout
    assert "srna_heatmap_sizes: 19 nt is outside" in err and "srna_min_size" in err, err[-2000:]


def test_only_the_track_range_is_linked(tmp_path):
    """A replicate's sRNA tracks are linked for the track range, every size
    of it, whatever the heatmaps draw."""
    tag, _, _, old, _, _, _, _ = CASES["sRNA"]
    out = plan(tmp_path, tag, DATA / f"test_samples_{tag}.tsv",
               f"{tmp_path}/results/sRNA/tracks/{old}__Spombe__23nt__plus.bw",
               config=("srna_min_size=21", "srna_max_size=24", "srna_heatmap_sizes=[21]"))
    assert {"track_srna", "link_track"} <= jobs(out)
    res = snakemake(tmp_path, tag, DATA / f"test_samples_{tag}.tsv", "--dry-run", "--",
                    f"{tmp_path}/results/sRNA/tracks/{old}__Spombe__25nt__plus.bw",
                    config=("srna_min_size=21", "srna_max_size=24"))
    assert res.returncode != 0
    assert "MissingRuleException" in res.stderr + res.stdout, (res.stderr + res.stdout)[-2000:]


def test_quoted_and_lone_sizes_reach_the_rules_as_ints(tmp_path):
    """The checked sizes go back into the config: a quoted min/max and a
    lone heatmap size plan the whole sRNA analysis, not a TypeError in
    range() or a loop over an int."""
    tag = CASES["sRNA"][0]
    extra = tmp_path / "sizes.yaml"
    extra.write_text('srna_min_size: "21"\nsrna_max_size: "24"\nsrna_heatmap_sizes: 22\n')
    out = plan(tmp_path, tag, DATA / f"test_samples_{tag}.tsv", "all",
               configfiles=(str(extra),))
    tracks = {re.search(r"__(\d+)nt__plus\.bw$", p).group(1) for p in outputs(out)
              if re.search(r"/results/sRNA/tracks/.*__\d+nt__plus\.bw$", p)}
    assert tracks == {"21", "22", "23", "24"}, tracks


def test_rna_strandedness_moves_only_the_stranded_tracks(tmp_path):
    """The unstranded track has a digest of its own: strandedness does not
    change its bytes, so a strandedness change remakes only plus/minus."""
    tag, _, _, old, _, _, _, _ = CASES["RNA"]
    sheet = DATA / f"test_samples_{tag}.tsv"
    targets = [f"{tmp_path}/results/RNA/tracks/{old}__Spombe__{s}.bw"
               for s in ("plus", "unstranded")]
    first = plan(tmp_path, tag, sheet, *targets)
    assert {"track_rna_stranded", "track_rna_unstranded"} <= jobs(first)
    stranded_dir = next(p for p in outputs(first) if p.endswith("/plus.bw")).rsplit("/", 1)[0]
    unstranded_dir = next(p for p in outputs(first) if p.endswith("/unstranded.bw")).rsplit("/", 1)[0]
    assert stranded_dir != unstranded_dir
    fake_cache(tmp_path, first)
    extra = tmp_path / "strand.yaml"
    extra.write_text("rna_tracks:\n  RNAseq:\n    strandedness: forward\n")
    out = plan(tmp_path, tag, sheet, *targets, configfiles=(str(extra),))
    assert "track_rna_stranded" in jobs(out)
    assert "track_rna_unstranded" not in jobs(out), out


def test_coverage_chip_target_links_the_bams(tmp_path):
    """coverage_chip asks for the map checkpoints too: the BAM link leaves
    the marker keep_final_bams: false needs to release the cached BAM."""
    tag = CASES["ChIP"][0]
    out = plan(tmp_path, tag, DATA / f"test_samples_{tag}.tsv", "coverage_chip",
               config=("keep_final_bams=False",))
    assert {"track_coverage", "link_track", "dispatch_final_bam"} <= jobs(out)
