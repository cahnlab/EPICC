"""UpSet sample columns must be assigned to their type by lookup, not by regex.

The UpSet scripts colour intersections and the "exclusive mark" violins by type
(histone mark, TSS group, sRNA size class). They used to find a type's columns
with `grep(type, colnames(mat))`, so mark `H3K9me` also claimed every `H3K9me2`
column. `define_samples_for_upset` now emits the label->type map it already
knows while building the labels, and the scripts read their column sets from it.

The function is exec'd out of the .smk and the R lookup is run out of the
scripts, so these tests check the shipped code rather than a copy.
"""

import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import sys

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
from sample_sheet import build_plot_labels, check_unique_labels  # noqa: E402
SMK = REPO / "workflow" / "rules" / "combined_analysis.smk"
SCRIPTS = REPO / "workflow" / "scripts"
UPSET_SCRIPTS = ["R_Upset_plot_regions.R", "R_Upset_plot_clusters.R"]

# (sample_name, env, sample_type, levels_label, replicates)
ROWS = [
    ("ChIP_broad__WT__H3K9me__Spombe", "ChIP", "H3K9me", "WT", ["rep1", "rep2"]),
    ("ChIP_broad__WT__H3K9me2__Spombe", "ChIP", "H3K9me2", "WT", ["rep1"]),
    ("ChIP_broad__dcr1__H3K9me2__Spombe", "ChIP", "H3K9me2", "dcr1", ["rep1"]),
    ("ATAC__WT__ATAC__Spombe", "ATAC", "ATAC", "WT", ["rep1"]),
    ("RAMPAGE__WT__RAMPAGE__Spombe", "RNA", "RAMPAGE", "WT", ["rep1", "rep2"]),
    ("RAMPAGE__WT_heat__RAMPAGE__Spombe", "RNA", "RAMPAGE", "WT_heat", ["rep1"]),
    ("sRNA__WT__sRNA__Spombe", "sRNA", "sRNA", "WT", ["rep1", "rep2"]),
    ("sRNA__dcr1__sRNA__Spombe", "sRNA", "sRNA", "dcr1", ["rep1"]),
]


def _load_define_samples_for_upset(allreps):
    text = SMK.read_text()
    m = re.search(r"^def rampage_samples_with_tss\(.*?^def define_samples_for_upset\(.*?(?=^\S)", text, re.S | re.M)
    assert m, "define_samples_for_upset not found"

    analysis_samples = pd.DataFrame(
        [{"sample_name": n, "mapped_name": n, "Assay": n.split("__")[0],
          "env": e, "sample_type": t, "levels_label": lv, "Levels": f"strain:{lv}",
          "ref_genome": "Spombe"}
         for n, e, t, lv, _ in ROWS])
    reps = {n: [f"{n}_{r}" for r in rr] for n, _, _, _, rr in ROWS}
    ns = {
        "config": {"srna_heatmap_sizes": [], "upset_allreps": allreps,
                   # track sizes: the UpSet size classes ignore them
                   "srna_min_size": 18, "srna_max_size": 30},
        # the Dicer range of shortstack_params sets the size classes
        "SHORTSTACK_DICER": (20, 24),
        "UPSET": {"allreps": allreps, "srna_allreps": True, "srna_require_all_reps": False,
                  "n_intersections": 30},
        "analysis_samples": analysis_samples,
        "samples": None,
        "rampage_control_bams": lambda name, df: ["merged__RNAseq__WT__Spombe"],
        "RESULTS_DIR": "results",
        "get_replicate_sample_ids": lambda name, df: reps[name],
        "parse_sample_name": lambda sid: {"replicate": sid.rsplit("_", 1)[1]},
        "get_peaktype_for_env": lambda name, env: "broad",
        "get_sample_info_from_name": lambda name, df, field: "PE",
        "_peak_prefix_for_sample": lambda sid, env: "peaks_atac" if env == "ATAC" else "peaks_pe",
        "build_plot_labels": build_plot_labels,
        "check_unique_labels": check_unique_labels,
    }
    exec(compile(m.group(0), str(SMK), "exec"), ns)
    return ns["define_samples_for_upset"]


def _call(env, mode, allreps=False):
    fn = _load_define_samples_for_upset(allreps)
    return fn(SimpleNamespace(ref_genome="Spombe", env=env), mode)


def _map(env, allreps=False):
    raw = _call(env, "label_types", allreps)
    return dict(pair.split("=", 1) for pair in raw.split(",")) if raw else {}


def _labels(env, allreps=False):
    return _call(env, "labels", allreps)


class TestLabelTypeMap:
    def test_chip_default(self):
        assert _map("ChIP") == {
            "WT_H3K9me": "H3K9me",
            "WT_H3K9me2": "H3K9me2",
            "dcr1_H3K9me2": "H3K9me2",
        }

    def test_chip_allreps(self):
        assert _map("ChIP", allreps=True) == {
            "WT_H3K9me_rep1": "H3K9me",
            "WT_H3K9me_rep2": "H3K9me",
            "WT_H3K9me2_rep1": "H3K9me2",
            "dcr1_H3K9me2_rep1": "H3K9me2",
        }

    def test_all_chip_spans_chip_and_atac(self):
        m = _map("all_chip")
        # The assay varies here, so ChIP labels carry it; ATAC's mark already
        # says ATAC, so it isn't repeated.
        assert m["WT_ATAC"] == "ATAC"
        assert m["WT_H3K9me2_ChIP"] == "H3K9me2"

    @pytest.mark.parametrize("allreps", [False, True])
    def test_rampage_maps_to_levels(self, allreps):
        m = _map("RAMPAGE", allreps)
        expected = ({"WT_rep1": "WT", "WT_rep2": "WT", "WT_heat_rep1": "WT_heat"}
                    if allreps else {"WT": "WT", "WT_heat": "WT_heat"})
        assert m == expected

    def test_srna_labels_carry_size_class(self):
        m = _map("sRNA")
        types = _call("sRNA", "types").split(":")
        assert types == ["20nt", "21nt", "22nt", "23nt", "24nt", "MIRNA", "Others"]
        for prefix in ("WT_rep1", "WT_rep2", "dcr1_rep1"):
            for t in types:
                assert m[f"{prefix}_{t}"] == t
        assert len(m) == 3 * len(types)

    @pytest.mark.parametrize("env,allreps", [
        ("ChIP", False), ("ChIP", True), ("ATAC", False), ("all_chip", True),
        ("RAMPAGE", False), ("RAMPAGE", True)])
    def test_every_label_is_mapped_to_a_listed_type(self, env, allreps):
        m = _map(env, allreps)
        assert set(m) == set(_labels(env, allreps))
        assert set(m.values()) <= set(_call(env, "types", allreps).split(":"))

    @pytest.mark.parametrize("env,allreps", [("ChIP", False), ("ChIP", True), ("RAMPAGE", True)])
    def test_merge_names_samples_by_id_and_plot_relabels(self, env, allreps):
        # The merged peak file is built from 'id:file' pairs, so a label change
        # doesn't rerun the merge; the plot rule maps ids to labels.
        ids = [p.split(":", 1)[0] for p in _call(env, "pairs", allreps)]
        relabel = dict(p.rsplit("=", 1) for p in _call(env, "relabel", allreps).split(","))
        assert list(relabel) == ids
        assert list(relabel.values()) == _labels(env, allreps)

    @pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not on PATH")
    def test_srna_size_class_columns_recode_to_mapped_labels(self):
        # combine_clusterfiles writes '{id}_{class}'; the plotted columns must
        # be exactly the labels the label->type map knows.
        relabel = _call("sRNA", "relabel")
        types = _call("sRNA", "types").split(":")
        ids = [p.split(":", 1)[0] for p in _call("sRNA", "pairs")]
        cells = [",".join(f"{i}_{t}" for i in ids) for t in types]
        got = _r_recode(cells, relabel, types)
        assert set(",".join(got).split(",")) == set(_map("sRNA"))

    def test_rule_passes_map_to_script(self):
        text = SMK.read_text()
        start = text.index("rule plotting_upset_regions:")
        block = text[start:text.index("\nrule ", start + 1)]
        assert 'define_samples_for_upset(wildcards, "label_types")' in block
        assert 'define_samples_for_upset(wildcards, "relabel")' in block
        assert ('"{params.types}" "{params.label_types}" "{params.relabel}" "{output.plot}"'
                ' "{params.n_intersections}" "{params.allreps}" "{params.require_all_reps}"'
                ' "{params.sample_groups}"' in block)
        # the sRNA script takes the sRNA switches, not upset_allreps
        assert "UPSET['srna_allreps'] if wildcards.env == \"sRNA\" else \"\"" in block
        assert "UPSET['srna_require_all_reps'] if wildcards.env == \"sRNA\" else \"\"" in block

    def test_srna_sample_groups_pool_replicates(self):
        # library label -> sample label: replicates of one sample share it,
        # and the sample label leaves the replicate out.
        groups = dict(p.rsplit("=", 1) for p in _call("sRNA", "sample_groups").split(","))
        assert groups == {"WT_rep1": "WT", "WT_rep2": "WT", "dcr1_rep1": "dcr1"}
        assert set(groups) == set(_labels("sRNA"))

    @pytest.mark.parametrize("env", ["ChIP", "RAMPAGE"])
    def test_sample_groups_pool_replicates_of_every_env(self, env):
        groups = dict(p.rsplit("=", 1) for p in _call(env, "sample_groups", True).split(","))
        assert set(groups) == set(_labels(env, True))
        # two replicates of one sample share its group, other samples don't
        assert len(set(groups.values())) < len(groups)

    def test_srna_merge_inputs_ignore_upset_allreps(self):
        # The pairs (the merged file's inputs) are every replicate either way:
        # the script pools them, so upset_allreps doesn't rerun the merge.
        assert _call("sRNA", "pairs", False) == _call("sRNA", "pairs", True)


COMMON_R = SCRIPTS / "upset_common.R"


def _r_type_cols(types, label_arg, sampleslist):
    """Parse the map and look up type columns with the shared R helpers."""
    code = "\n".join([
        "args<-commandArgs(trailingOnly=TRUE)",
        f"source({str(COMMON_R)!r})",
        "types<-unlist(strsplit(args[1], ':'))",
        "label_types<-parse_label_types(args[2])",
        "sampleslist<-unlist(strsplit(args[3], ','))",
        "type_cols<-upset_type_cols(types, label_types, sampleslist)",
        "for (t in names(type_cols)) cat(t, '\\t', paste(type_cols[[t]], collapse=','), '\\n', sep='')",
    ])
    out = subprocess.run(
        ["Rscript", "-e", code, ":".join(types), label_arg, ",".join(sampleslist)],
        check=True, capture_output=True, text=True).stdout
    return {k: (v.split(",") if v else [])
            for k, v in (l.split("\t", 1) for l in out.splitlines())}


def _r_recode(cells, relabel, suffixes=None):
    """Recode Samples cells with recode_sample_ids; returns (stdout lines) or raises."""
    code = "\n".join([
        "args<-commandArgs(trailingOnly=TRUE)",
        f"source({str(COMMON_R)!r})",
        "sfx<-if (nzchar(args[3])) unlist(strsplit(args[3], ':')) else NULL",
        "cat(recode_sample_ids(unlist(strsplit(args[1], ';')), parse_label_types(args[2]), sfx), sep='\\n')",
    ])
    proc = subprocess.run(["Rscript", "-e", code, ";".join(cells), relabel, ":".join(suffixes or [])],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr)
    return proc.stdout.splitlines()


def _arg(label_types):
    return ",".join(f"{k}={v}" for k, v in label_types.items())


@pytest.mark.parametrize("script", UPSET_SCRIPTS)
def test_scripts_use_the_shared_helpers(script):
    src = (SCRIPTS / script).read_text()
    assert 'source(file.path(script_dir, "upset_common.R"))' in src
    assert "parse_label_types(args[5])" in src
    assert ("recode_sample_ids(merged$Samples, parse_label_types(args[6])" in src
            or ("id_labels<-parse_label_types(args[6])" in src
                and "recode_sample_ids(merged$Samples, id_labels," in src))
    assert "output<-args[7]" in src
    assert "upset_type_cols(types, label_types, sampleslist)" in src
    # no pattern match over mat's columns (looking a column up by name is fine)
    assert not re.search(r"(grepl?|str_detect|startsWith|endsWith)\([^)]*colnames\(mat\)", src)


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not on PATH")
class TestRLookup:
    def test_substring_types_do_not_collide(self):
        label_types = {"WT_H3K9me": "H3K9me", "WT_H3K9me2": "H3K9me2",
                       "dcr1_H3K9me2": "H3K9me2"}
        got = _r_type_cols(["H3K9me", "H3K9me2"], _arg(label_types),
                           ["WT_H3K9me2", "WT_H3K9me", "dcr1_H3K9me2"])
        assert got == {"H3K9me": ["WT_H3K9me"],
                       "H3K9me2": ["WT_H3K9me2", "dcr1_H3K9me2"]}

    def test_only_present_sample_columns_are_used(self):
        # A mapped label with no regions is not a column of mat.
        label_types = {"WT_rep1_21nt": "21nt", "WT_rep1_Others": "Others",
                       "WT_rep1_24nt": "24nt"}
        got = _r_type_cols(["21nt", "24nt", "Others"], _arg(label_types),
                           ["WT_rep1_Others", "WT_rep1_21nt"])
        assert got == {"21nt": ["WT_rep1_21nt"], "24nt": [],
                       "Others": ["WT_rep1_Others"]}

    def test_pair_splits_at_the_last_equals(self):
        # Only the label side, built from Levels, could carry an '='.
        got = _r_type_cols(["H3K9me2"], "dose=1_H3K9me2=H3K9me2",
                           ["dose=1_H3K9me2"])
        assert got == {"H3K9me2": ["dose=1_H3K9me2"]}

    def test_recode_ids_to_labels(self):
        got = _r_recode(["A__G,B__G", "B__G"], "A__G=WT_H3K9me,B__G=WT_H3K9me2")
        assert got == ["WT_H3K9me,WT_H3K9me2", "WT_H3K9me2"]

    def test_recode_unknown_id_is_an_error(self):
        with pytest.raises(RuntimeError, match="stale__G"):
            _r_recode(["A__G,stale__G"], "A__G=WT")

    def test_recode_size_class_only_with_suffixes(self):
        assert _r_recode(["A__G_24nt"], "A__G=WT", ["21nt", "24nt"]) == ["WT_24nt"]
        # Peaks/TSS pass no suffixes, so a suffixed id is not guessed at.
        with pytest.raises(RuntimeError, match="A__G_24nt"):
            _r_recode(["A__G_24nt"], "A__G=WT")

    def test_empty_map(self):
        got = _r_type_cols(["H3K9me2"], "", ["WT_H3K9me2"])
        assert got == {"H3K9me2": []}

    def test_script_dir_resolution(self, tmp_path):
        """The scripts find upset_common.R next to themselves, whatever the cwd."""
        lines = (SCRIPTS / "R_Upset_plot_regions.R").read_text().splitlines()
        loader = [l for l in lines if l.startswith("script_dir<-") or
                  l.startswith("source(file.path(script_dir")]
        assert len(loader) == 2
        installed = tmp_path / "share" / "epicc" / "workflow" / "scripts"
        installed.mkdir(parents=True)
        shutil.copy(COMMON_R, installed)
        probe = installed / "probe.R"
        probe.write_text("\n".join(loader + ["cat(exists('upset_type_cols'))"]))
        out = subprocess.run(["Rscript", str(probe)], cwd=tmp_path,
                             check=True, capture_output=True, text=True).stdout
        assert out.strip() == "TRUE"
