"""sRNA cluster UpSet plots by size class (R_Upset_plot_clusters.R).

The script draws one page with every size class, one page per size class
(clusters found only as that class) and one for clusters found as several
classes. With srna_upset_allreps false a set is a sample, its replicates
pooled (any replicate, or every one with srna_upset_require_all_reps). The options are
checked at startup by config_validation.upset_settings.

The R checks run where an Rscript with ComplexUpset is found and are skipped
otherwise.
"""

import random
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
CLUSTERS = SCRIPTS / "R_Upset_plot_clusters.R"
sys.path.insert(0, str(REPO / "workflow"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from scripts.config_validation import upset_settings  # noqa: E402
from test_upset_memory import RSCRIPT, needs_r  # noqa: E402


# --- options -----------------------------------------------------------------

def test_upset_settings_defaults():
    assert upset_settings({}) == {"allreps": False, "srna_allreps": True,
                                  "srna_require_all_reps": False,
                                  "n_intersections": 30}


def test_upset_settings_values():
    got = upset_settings({"upset_allreps": "True", "srna_upset_allreps": "no",
                          "srna_upset_require_all_reps": True,
                          "upset_n_intersections": "45"})
    assert got == {"allreps": True, "srna_allreps": False, "srna_require_all_reps": True,
                   "n_intersections": 45}


@pytest.mark.parametrize("cfg", [
    {"upset_n_intersections": 0},
    {"upset_n_intersections": -3},
    {"upset_n_intersections": 2.5},
    {"upset_n_intersections": 501},
    {"upset_n_intersections": "many"},
    {"upset_n_intersections": True},
    {"upset_allreps": "maybe"},
    {"srna_upset_allreps": "maybe"},
    {"srna_upset_require_all_reps": 2},
])
def test_upset_settings_rejects(cfg):
    with pytest.raises(ValueError, match=next(iter(cfg))):
        upset_settings(cfg)


def test_shipped_options_set_the_upset_keys():
    text = (REPO / "config" / "epicc-options.yaml").read_text()
    for key in ("upset_allreps", "srna_upset_allreps", "srna_upset_require_all_reps",
                "upset_n_intersections"):
        assert re.search(rf"^{key}:", text, re.M), key


# --- build_sets ----------------------------------------------------------------

def _run_build_sets(tmp_path, allreps, require_all):
    """Evaluate the script's build_sets on a small matrix; print its sets."""
    code = r"""
args <- commandArgs(trailingOnly = TRUE)
for (e in parse(args[1])) {
	if (is.call(e) && identical(e[[1]], as.name("<-")) &&
	    is.name(e[[2]]) && as.character(e[[2]]) %in% c("build_sets", "notfound_class")) eval(e)
}
types <- c("21nt", "24nt")
# two samples x two replicates; ClusterIDs:
#  c1: A in both reps as 24nt         -> A_24nt (any, all)
#  c2: A rep1 24nt only               -> A_24nt (any); A Not consistent (all)
#  c3: A rep1 21nt, A rep2 24nt       -> A_21nt + A_24nt (any); Not consistent (all)
#  c4: B both reps 21nt, A rep1 24nt  -> B_21nt (all), A not consistent (all)
lib <- c("A_r1", "A_r2", "B_r1", "B_r2")
lib_sample <- setNames(c("A", "A", "B", "B"), lib)
mat <- data.frame(ClusterID = paste0("c", 1:4), Category = "Promoter", Distance = 10,
                  A_r1_21nt = c(0, 0, 1, 0), A_r2_21nt = 0, B_r1_21nt = c(0, 0, 0, 1),
                  B_r2_21nt = c(0, 0, 0, 1),
                  A_r1_24nt = c(1, 1, 0, 1), A_r2_24nt = c(1, 0, 1, 0), B_r1_24nt = 0,
                  B_r2_24nt = 0, check.names = FALSE)
lib_cols <- list("21nt" = paste0(lib, "_21nt"), "24nt" = paste0(lib, "_24nt"))
r <- build_sets(mat, types, lib_cols, args[2] == "TRUE", lib_sample, args[3] == "TRUE")
m <- r$mat
for (col in setdiff(colnames(m), c("ClusterID", "Category", "Distance")))
	cat(col, "\t", paste(m$ClusterID[m[[col]] > 0], collapse = ","), "\n", sep = "")
cat("#present\t", paste(apply(r$type_present, 1, function(x) paste(types[x], collapse = "+")),
                         collapse = ","), "\n", sep = "")
"""
    f = tmp_path / "bs.R"
    f.write_text(code)
    out = subprocess.run([RSCRIPT, str(f), str(CLUSTERS), str(allreps).upper(),
                          str(require_all).upper()],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-3000:]
    return dict(line.split("\t", 1) for line in out.stdout.splitlines())


@needs_r
def test_build_sets_per_library(tmp_path):
    got = _run_build_sets(tmp_path, True, False)
    assert got["A_r1_24nt"] == "c1,c2,c4"
    assert got["B_r2_21nt"] == "c4"
    assert got["#present"] == "24nt,24nt,21nt+24nt,21nt+24nt"


@needs_r
def test_build_sets_per_sample_any_replicate(tmp_path):
    got = _run_build_sets(tmp_path, False, False)
    sets = {k: v for k, v in got.items() if not k.startswith("#")}
    assert sets == {"A_21nt": "c3", "B_21nt": "c4", "A_24nt": "c1,c2,c3,c4"}


@needs_r
def test_build_sets_per_sample_every_replicate(tmp_path):
    got = _run_build_sets(tmp_path, False, True)
    sets = {k: v for k, v in got.items() if not k.startswith("#")}
    # c2 and c3 have no class shared by A's replicates and no other sample:
    # they are dropped; in c4 A is not consistent beside B's reproducible 21nt.
    assert sets == {"B_21nt": "c4", "A_24nt": "c1", "A_Not consistent": "c4"}
    # a cluster's size class still comes from every library
    assert got["#present"] == "24nt,21nt+24nt"


@needs_r
def test_by_hand_grouping_names_samples_from_labels(tmp_path):
    """Without argument 11, a library's sample is its label without the
    replicate the id ends with (before '__{genome}')."""
    code = r"""
args <- commandArgs(trailingOnly = TRUE)
source(file.path(dirname(args[1]), "upset_common.R"))
id_labels <- c("WT_sRNA_rep1__Spombe" = "WT_rep1", "WT_sRNA_rep2__Spombe" = "WT_rep2",
               "dcr1_sRNA_rep1__Spombe" = "dcr1")
script <- args[1]
args <- args[1:7]
for (e in parse(script)) {
	if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("lib_sample"))) eval(e)
}
cat(paste(names(lib_sample), lib_sample, sep = "=", collapse = ","))
"""
    f = tmp_path / "fallback.R"
    f.write_text(code)
    out = subprocess.run([RSCRIPT, str(f), str(CLUSTERS), *["x"] * 6],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-2000:]
    assert out.stdout == "WT_rep1=WT,WT_rep2=WT,dcr1=dcr1"


# --- the whole script ----------------------------------------------------------

TYPES = ["21nt", "22nt", "24nt", "Others"]


def _write_inputs(d, seed=3):
    """3 samples x 3 replicates named like the pipeline's mapped names."""
    rnd = random.Random(seed)
    samples = ["WT", "mut1", "mut2"]
    reps = ["rep1", "rep2", "rep3"]
    ids = {(s, r): f"{s}_sRNA_{r}__Spombe" for s in samples for r in reps}
    labels = {(s, r): f"{s}_{r}" for s in samples for r in reps}
    with open(d / "merged.txt", "w") as m, open(d / "annotated.txt", "w") as a:
        m.write("ClusterID\tSamples\n")
        a.write("RegionID\tCategory\tDistance\n")
        for c in range(600):
            cls = rnd.choices(TYPES, [3, 1, 6, 2])[0]
            toks = [f"{ids[s, r]}_{cls if rnd.random() > .1 else rnd.choice(TYPES)}"
                    for s in samples if rnd.random() < .6
                    for r in reps if rnd.random() < .85]
            if not toks:
                continue
            m.write(f"C{c}\t{','.join(toks)}\n")
            a.write(f"C{c}\t{rnd.choice(['Promoter', 'Gene_body', 'Terminator'])}\t"
                    f"{rnd.randint(-9000, 9000)}\n")
            if c % 7 == 0:  # a cluster tied between two genes: one row per gene
                a.write(f"C{c}\tPromoter\t{rnd.randint(-9000, 9000)}\n")
    return [":".join(TYPES),
            ",".join(f"{labels[k]}_{t}={t}" for k in ids for t in TYPES),
            ",".join(f"{ids[k]}={labels[k]}" for k in ids)], \
        ",".join(f"{labels[k]}={k[0]}" for k in ids)


def _pages(pdf):
    return len(re.findall(rb"/Type /Page\b", pdf.read_bytes()))


@needs_r
@pytest.mark.parametrize("extra", [
    [],                                   # run by hand: per library, 30 shown
    ["20", "True", "False", None],        # the rule, srna_upset_allreps true
    ["30", "False", "False", None],       # per sample, any replicate
    ["30", "False", "True", None],        # per sample, every replicate
    ["30", "False", "False"],             # per sample, grouped from the ids
])
def test_script_draws_every_page(tmp_path, extra):
    args, groups = _write_inputs(tmp_path)
    extra = [groups if x is None else x for x in extra]
    out = tmp_path / "upset.pdf"
    proc = subprocess.run(
        [RSCRIPT, str(CLUSTERS), str(tmp_path / "merged.txt"), str(tmp_path / "annotated.txt"),
         "sRNA", *args, str(out), *extra],
        capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stderr[-3000:]
    # all classes, one page per class, mixed sizes
    assert _pages(out) == 1 + len(TYPES) + 1


@needs_r
def test_script_rejects_a_bad_intersection_count(tmp_path):
    args, _ = _write_inputs(tmp_path)
    proc = subprocess.run(
        [RSCRIPT, str(CLUSTERS), str(tmp_path / "merged.txt"), str(tmp_path / "annotated.txt"),
         "sRNA", *args, str(tmp_path / "upset.pdf"), "0"],
        capture_output=True, text=True, timeout=300)
    assert proc.returncode != 0
    assert "upset_n_intersections must be an integer from 1 to 500" in proc.stderr
