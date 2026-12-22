"""Every option of config/epicc-options.yaml has a field in the builder, or is
on the list below, and none is lost by an import followed by an export.

The builder's whole script runs in node on an inert DOM
(js/all_options_run.js). Run with: pytest tests/unit/test_builder_all_options.py -v
"""

import ast
import copy
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import browser_extra_tracks  # noqa: E402
import config_validation  # noqa: E402
import sample_registry  # noqa: E402

BUILDER = REPO / "tools" / "epicc-builder.html"
OPTIONS = REPO / "config" / "epicc-options.yaml"
THEME = REPO / "workflow" / "scripts" / "plot_theme.R"

# Options of the shipped file left without a field on purpose. Adding an
# option to the file means giving it a field (optionFields in the builder, or
# a row of its own and an entry in formOptionPaths) or a line here saying why
# it has none.
NO_FIELD = {
    # The presets of the mapping strategies; "custom" is the one to edit.
    **{f"bt2_mapping_strategy.{s}.{k}": "preset"
       for s in ("default", "repeat", "repeatall", "all") for k in ("map_pe", "map_se", "min_mapq")},
    # Fixed parts of the commands, which the pipeline's other steps rely on.
    **{f"rna_tracks.{a}.{k}": "fixed" for a in ("RNAseq", "RAMPAGE") for k in ("file_order", "param_bg")},
    **{f"heatmaps.{k}.{b}": "fixed" for k in ("regions", "tss", "tes") for b in ("base", "base_mc")},
    "heatmaps.tss.middle": "no body to scale",
    "heatmaps.tes.middle": "no body to scale",
}

pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="node not available")


def run_builder(cases=()):
    proc = subprocess.run(
        ["node", str(REPO / "tests" / "unit" / "js" / "all_options_run.js")],
        input=json.dumps({"builder": str(BUILDER), "cases": list(cases)}),
        capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return json.loads(proc.stdout)


def leaves(node, path=()):
    for key, value in node.items():
        if isinstance(value, dict) and value:
            yield from leaves(value, path + (key,))
        else:
            yield path + (key,), value


def get(node, path):
    for key in path:
        if not isinstance(node, dict) or key not in node:
            return None
        node = node[key]
    return node


def put(node, path, value):
    for key in path[:-1]:
        node = node.setdefault(key, {})
    node[path[-1]] = value


def is_covered(path, covered):
    """Whether a field edits this option, or a block it is in."""
    if path[0] == "genomes":
        path = ("genomes", "*") + path[2:]
    return any(".".join(path[:i]) in covered for i in range(1, len(path) + 1))


@pytest.fixture(scope="module")
def shipped():
    return yaml.safe_load(OPTIONS.read_text())


@pytest.fixture(scope="module")
def tables():
    return run_builder()


class TestEveryOptionIsAccountedFor:
    def test_shipped_options(self, shipped, tables):
        missing = [".".join(p) for p, _ in leaves(shipped)
                   if not is_covered(p, tables["covered"]) and ".".join(p) not in NO_FIELD]
        assert not missing, f"no builder field, and not in NO_FIELD: {missing}"

    def test_options_the_file_shows_commented_out(self, shipped, tables):
        """`#output_dir: "results"`: a default the pipeline has without a line."""
        keys = set(re.findall(r"^#([a-z_]+):", OPTIONS.read_text(), re.M)) - set(shipped)
        assert {"output_dir", "genome_dir", "chromap_extra_flags", "keep_dmc_inputs"} <= keys
        assert not [k for k in keys if not is_covered((k,), tables["covered"])
                    and not any(c.startswith(k + ".") for c in tables["covered"])]

    def test_exceptions_are_real_and_known_to_the_builder(self, shipped, tables):
        flat = {".".join(p): v for p, v in leaves(shipped)}
        assert set(NO_FIELD) <= set(flat)
        assert {k: v.strip() if isinstance(v, str) else v
                for k, v in flat.items() if k in NO_FIELD} == tables["shipped"]

    def test_covered_paths_exist(self, shipped, tables):
        """formOptionPaths names no option that the file has lost."""
        text = OPTIONS.read_text()
        gone = []
        for path in tables["covered"]:
            last = path.split(".")[-1]
            if path.startswith("plot_theme_overrides."):
                continue  # compared with plot_theme.R below
            if not re.search(rf"^[ #]*{re.escape(last)}:", text, re.M):
                gone.append(path)
        assert not gone

    def test_every_table_option_has_a_row_in_the_form(self, tables):
        assert {f["path"] for f in tables["fields"]} == set(tables["rows"])

    def test_unread_options_are_gone_from_the_file(self, shipped, tables):
        assert not [p for p in tables["unread"] if get(shipped, p.split(".")) is not None]

    def test_trimming_assays(self, tables):
        from sample_sheet import ASSAY_TO_ENV
        env = {a.replace("_broad", "").replace("_narrow", ""): e for a, e in ASSAY_TO_ENV.items()}
        assert all(a in env for a in tables["assays"])
        # The others go by their data type's name, or aren't trimmed (dmC).
        assert set(env) - set(tables["assays"]) == {"ChIP", "ATAC", "sRNA", "dmC"}


class TestDefaults:
    def test_table_defaults_are_the_file_s(self, shipped, tables):
        for f in tables["fields"]:
            path = f["path"].split(".")
            if path[0] == "plot_theme_overrides":
                continue
            value = get(shipped, path)
            if value is None and f["dflt"] is not None:
                value = yaml.safe_load(re.search(rf"^#({f['path']}: .*)$", OPTIONS.read_text(), re.M)
                                       .group(1))[f["path"]]
            assert value == f["dflt"], f["path"]

    def test_theme_defaults_are_plot_theme_r_s(self, tables):
        text = THEME.read_text()
        block = re.sub(r"#(?![0-9a-fA-F]{6}).*", "", text[text.index(".epicc_default_theme <-"):
                                                       text.index("EPICC_THEMES <-")])
        pres = text[text.index("presentation = modifyList"):text.index(".EPICC_OPEN_MAPS")]

        def value(raw):
            raw = raw.strip()
            if raw in ("TRUE", "FALSE"):
                return raw == "TRUE"
            if raw.startswith("c("):
                return re.findall(r'"([^"]*)"', raw)
            return raw.strip('"') if raw.startswith('"') else float(raw)

        entry = r'^\s+(\w+) = (c\([^)]*\)|"[^"]*"|TRUE|FALSE|[\d.]+)\s*,?\s*$'
        base = {k: value(v) for k, v in re.findall(entry, block, re.M)}
        # ChIP = "bilinear", ...: entries of the heatmap_interpolation map
        base = {k: v for k, v in base.items() if v not in ("bilinear", "nearest")}
        large = {k: value(v) for k, v in re.findall(entry, pres, re.M)}
        ours = {f["path"].split(".")[1]: f for f in tables["fields"]
                if f["path"].startswith("plot_theme_overrides.")}
        # Every key of the theme, whatever its value is written as. No field:
        # palette, which no script reads; heatmap_colors has rows of its own.
        assert set(re.findall(r"^  (\w+) = ", block, re.M)) == set(ours) | {"palette", "heatmap_colors"}
        assert set(base) == set(ours) - {"heatmap_interpolation"}
        for key, dflt in base.items():
            assert ours[key]["dflt"] == dflt, key
        assert {k: f["pres"] for k, f in ours.items() if "pres" in f} == large

    def test_untouched_form_exports_the_shipped_values(self, shipped):
        out = run_builder([{"state": {}}])["results"][0]["out"]
        differ = {".".join(p) for p, v in leaves(out) if get(shipped, p) != v}
        # what the form fills in or leaves for the user
        assert differ == {"genomes", "sample_file", "motif_ref_genome"}

    def test_shipped_file_imports_without_a_message(self, shipped):
        assert run_builder([shipped])["results"][0]["alerts"] == []


def other_value(path, value):
    """A valid value for this option, different from the shipped one."""
    name = ".".join(path)
    special = {
        "keep_intermediates": "custom", "rna_deduplicate": "all", "chip_aligner": "chromap",
        "atac_aligner": "chromap", "chip_mapping_strategy": "custom", "atac_mapping_strategy": "custom",
        "dmr_caller": "dmrcaller", "sample_registration": "offline", "pseudorep_control": "full",
        "atac_callpeaks.peaktype": "broad", "plot_theme": "presentation", "fingerprint_samples": "100000",
        "infernal_threshold": "0.001", "methylation_contexts": ["CG"], "plot_heatmaps": ["tss"],
        "plot_profiles": ["tes"], "srna_heatmap_sizes": [21, 22],
        "structural_rna_classes.filter": ["rRNA"], "structural_rna_classes.keep": ["miRNA"],
        "plot_order.group_by": "sample", "plot_order.samples": "sheet", "plot_order.marks": "sheet",
        "heatmap_target_file": ["a.bed", "b.bed"], "heatmap_target_labels": ["one"],
        "browser_extra_tracks": [{"file": "p.bed", "label": "P", "color": "#112233"}, "q.bed"],
        "srna_deg_options": {"test": "exact"}, "browser_colors": {"H3K9me2": "red"},
        "heatmaps.regions.middle": "-m 3000", "motif_params.streme_nmotifs": 5, "motif_params.max_width": 25,
        "dmr_thresholds.min_diff.CG": 0.25, "heat_mcg": 80, "heat_mchg": 50, "heat_mchh": 20,
        "fixed_mcg": 90, "fixed_mchg": 70, "fixed_mchh": 12.5,
    }
    if name in special:
        return special[name]
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value * 2 if value > 0 else value + 1
    if isinstance(value, float):
        return value / 2
    return f"{value or ''}X"


class TestImportThenExport:
    # Options the shipped file leaves out, or shows commented out.
    EXTRA = {
        "output_dir": "/o", "genome_dir": "/g", "repo_folder": "/r", "only_genome": "ColCEN",
        "sample_file": "s.tsv", "chromap_extra_flags": "-e 4", "keep_dmc_inputs": True,
        "plot_theme": "presentation", "heatmap_target_labels": ["one"],
        "genomes.ColCEN.gtf_file": "/a.gtf", "genomes.ColCEN.star_index": "--genomeSAindexNbases 12",
        "genomes.ColCEN.genomesize": 130000000, "genomes.ColCEN.jaspar_db": "plants",
        "genomes.ColCEN.structural_rna_fafile": "/s.fa", "genomes.ColCEN.alt_te_file": "/te.bed",
        "genomes.ColCEN.conversion_control_chroms": ["Pt"],
        "trim_front.PBAT": 9, "trim_front.RNAseq": 4, "adapter1.RAMPAGE": "ACGT",
        "plot_theme_overrides.heatmap_colors": {"H3K9me2": "Reds"},
        "plot_theme_overrides.palette": ["red", "blue"],
        "an_option_of_tomorrow": {"a": [1, {"b": 2}], "c": None},
    }

    def cases(self, shipped):
        wanted = [(p, other_value(p, v)) for p, v in leaves(shipped)]
        wanted += [(tuple(k.split(".")), v) for k, v in self.EXTRA.items()]
        seen = {".".join(p) for p, _ in wanted}
        for f in run_builder()["fields"]:
            path = tuple(f["path"].split("."))
            if f["path"] in seen:
                continue
            values = f.get("values")
            value = {"dash_cycle": ["solid", "1343"], "heatmap_interpolation": {"ChIP": "nearest"},
                     "strip_fill": "white", "heatmap_missing_color": "#abcdef"}.get(path[-1])
            if value is None:
                values = [v[0] if isinstance(v, list) else v for v in values or []]
                value = (next(v for v in values if v != f["dflt"]) if values
                         else other_value(path, f["dflt"]))
            wanted.append((path, value))
        return wanted

    def test_each_option_alone(self, shipped):
        wanted = self.cases(shipped)
        configs = []
        for path, value in wanted:
            cfg = copy.deepcopy(shipped)
            # The keep_* switches count, and are exported, only under custom,
            # and motifs_allreps and srna_upset_require_all_reps with the
            # switch that enables them.
            if path[0].startswith("keep_") and path[0] != "keep_intermediates":
                cfg["keep_intermediates"] = "custom"
            if path[0] == "srna_upset_require_all_reps":
                cfg["srna_upset_allreps"] = False
            put(cfg, path, value)
            configs.append(cfg)
        lost = []
        for (path, value), res in zip(wanted, run_builder(configs)["results"]):
            got = get(res["out"], path)
            if got != value:
                lost.append(f"{'.'.join(path)}: {value!r} -> {got!r}")
        assert not lost

    def test_all_at_once_twice(self, shipped):
        """Every option changed in one file, imported, exported, and again."""
        cfg = copy.deepcopy(shipped)
        for path, value in self.cases(shipped):
            put(cfg, path, value)
        first = run_builder([cfg])["results"][0]
        second = run_builder([first["out"]])["results"][0]
        assert second["out"] == first["out"]
        note = [a for a in first["alerts"] if "have no field" in a]
        assert len(note) == 1
        for name in ("genomes.ColCEN.alt_te_file", "heatmaps.tss.base", "rna_tracks.RNAseq.param_bg",
                     "bt2_mapping_strategy.all.map_pe", "plot_theme_overrides.palette"):
            assert f"\n  {name}\n" in note[0] + "\n"

    def test_a_second_import_clears_the_first(self, shipped):
        """An option the second file leaves out gets its default, not the first's."""
        first = copy.deepcopy(shipped)
        for path, value in self.cases(shipped):
            put(first, path, value)
        second = {"analysis_name": "second"}
        both, alone = [r["out"] for r in run_builder([{"imports": [first, second]}, second])["results"]]
        paths = [f["path"] for f in run_builder()["fields"]] + list(NO_FIELD) + [
            "output_dir", "only_genome", "browser_extra_tracks", "browser_colors",
            "heatmap_target_labels", "plot_theme_overrides", "an_option_of_tomorrow", "genomes",
            "trim_front.RNAseq", "trim_front.PBAT", "adapter1.RAMPAGE"]
        kept = [p for p in paths if get(both, p.split(".")) != get(alone, p.split("."))]
        assert not kept

    def test_removed_genome_takes_its_kept_options_along(self, shipped):
        kept = {"genomes": {"Gone": {"alt_te_file": "x.bed"}}}
        out = run_builder([{"state": {"unshown_options": kept}}])["results"][0]["out"]
        assert "Gone" not in (out.get("genomes") or {})

    def test_a_genome_defined_again_starts_afresh(self):
        cfg = {"genomes": {"G": {"fasta_file": "old.fa", "alt_te_file": "x.bed"}}}
        out = run_builder([{"imports": [cfg], "remove_genome": "G"}])["results"][0]["out"]
        assert out["genomes"] == {"G": {"fasta_file": "new.fa"}}

    def test_unknown_extra_track_keys_are_named(self):
        res = run_builder([{"browser_extra_tracks": ["b.bed", {"file": "a.bed", "name": "A"}]}])["results"][0]
        assert len(res["alerts"]) == 1
        assert "browser_extra_tracks, track 2, name:" in res["alerts"][0]

    def test_block_keys_are_the_pipeline_s(self):
        """blockKeys names the keys the pipeline takes in each block."""
        import deg_options
        import plot_order
        import rfam_classes
        code = """
const fs = require("fs"), vm = require("vm"), ctx = {};
vm.createContext(ctx);
vm.runInContext(fs.readFileSync(process.argv[1], "utf8").match(/^function blockKeys\\([\\s\\S]*?^}/m)[0], ctx);
console.log(JSON.stringify(ctx.blockKeys()));
"""
        proc = subprocess.run(["node", "-e", code, str(BUILDER)], capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        assert json.loads(proc.stdout) == {
            "deg_options": list(deg_options.DEG_DEFAULTS), "srna_deg_options": list(deg_options.DEG_DEFAULTS),
            "plot_order": list(plot_order.DEFAULT), "structural_rna_classes": list(rfam_classes.LIST_KEYS),
            "dmr_thresholds.min_diff": ["CG", "CHG", "CHH"]}

    def test_a_trimming_entry_for_an_unknown_assay_is_kept_and_named(self):
        res = run_builder([{"trim_front": {"mC": 9, "WGSB": 10}}])["results"][0]
        assert res["out"]["trim_front"]["WGSB"] == 10
        assert len(res["alerts"]) == 1 and "\n  trim_front.WGSB" in res["alerts"][0]

    def test_empty_values(self):
        """An empty value is named, unless it is the default or a value of its own."""
        named, quiet = run_builder([
            {"heatmaps": {"regions": {"middle": ""}}, "pca_bs": " ", "genome_dir": "",
             "plot_theme_overrides": {"dash_cycle": []}, "motif_params": {"streme_nmotifs": [5]}},
            {"motif_params": {"streme_nmotifs": "none"}, "chromap_extra_flags": "", "atac_tracks": {"params": ""},
             "plot_theme_overrides": {"base_family": "", "heatmap_interpolation": {}}},
        ])["results"]
        assert len(named["alerts"]) == 1
        for name in ("heatmaps.regions.middle", "pca_bs", "genome_dir", "plot_theme_overrides.dash_cycle",
                     "motif_params.streme_nmotifs"):
            assert f"\n  {name}: " in named["alerts"][0]
        assert quiet["alerts"] == [] and quiet["errors"] == []
        assert quiet["out"]["atac_tracks"] == {"params": ""}
        assert "motif_params" not in quiet["out"]

    def test_an_unknown_block_is_named_once(self):
        """The old resources: block has hundreds of values."""
        blocks = {"resources": {f"rule_{i}": {"threads": 1, "mem_mb": 2} for i in range(60)},
                  "genomes": {"G": {"fasta_file": "a.fa", "new": {"x": 1, "y": 2}, "alt_te_file": "t.bed"}},
                  "mC_mapping": {"dmC": {"map_pe": "", "map_se": ""}}, "heatmaps": {"tss": {"base": "x"}}}
        res = run_builder([blocks])["results"][0]
        assert res["out"]["resources"] == blocks["resources"]
        assert len(res["alerts"]) == 1
        assert res["alerts"][0].split("\n  ")[1:] == [
            "resources", "genomes.G.new", "genomes.G.alt_te_file", "mC_mapping.dmC", "heatmaps.tss.base"]

    def test_a_genome_name_may_hold_a_dot(self):
        genome = {"fasta_file": "a.fa", "alt_te_file": "t.bed", "genomesize": 1000}
        res = run_builder([{"genomes": {"GRCh38.p14": genome}}])["results"][0]
        assert res["out"]["genomes"] == {"GRCh38.p14": genome}
        assert len(res["alerts"]) == 1
        assert res["alerts"][0].split("\n  ")[1:] == ["genomes.GRCh38.p14.alt_te_file"]

    def test_an_option_written_with_dots_is_named_and_dropped(self):
        """`heatmaps.tss.before: 3000`: the pipeline reads nested lines only."""
        dotted = {"heatmaps.tss.before": 3000, "deg_options.fdr": 0.01, "genomes.X": {"fasta_file": "a.fa"},
                  "bt2_mapping_strategy.default.map_pe": "x"}
        res = run_builder([{**dotted, "mC_mapping": {"WGBS.map_pe": "-N 1"}, "my.own": 1,
                            "browser_colors": {"H3.3": "red"}}])["results"][0]
        refused, kept = res["alerts"]
        lines = refused.split("\n  ")[1:]
        assert [line.split(": ")[0] for line in lines] == [
            "heatmaps.tss.before", "deg_options.fdr", "genomes.X", "bt2_mapping_strategy.default.map_pe",
            "mC_mapping.WGBS.map_pe"]
        assert all("written with dots" in line for line in lines)
        assert kept.split("\n  ")[1:] == ["my.own"]
        assert not set(dotted) & set(res["out"]) and "mC_mapping" not in res["out"]
        assert res["out"]["browser_colors"] == {"H3.3": "red"} and res["out"]["my.own"] == 1

    def test_a_file_that_holds_no_options_is_refused(self):
        for text in (["a", "b"], "text", 5):
            res = run_builder([{"imports": [text]}])["results"][0]
            assert res["alerts"] == ["Invalid YAML: expected an object at the top level."]
            assert "0" not in res["out"]

    def test_a_long_message_is_cut_with_a_count(self):
        """Chrome shows about 32 lines of an alert."""
        res = run_builder([{f"unknown_{i}": i for i in range(n)} for n in (30, 45)])["results"]
        assert "more" not in res[0]["alerts"][0] and "unknown_29" in res[0]["alerts"][0]
        lines = res[1]["alerts"][0].split("\n")
        assert len(lines) == 31 and lines[-2:] == ["  unknown_28", "  and 16 more"]

    def test_colors_of_another_kind_are_not_imported(self):
        res = run_builder([{"browser_colors": ["red"], "plot_theme_overrides": {"heatmap_colors": "Reds"}}])
        out = res["results"][0]["out"]
        assert "browser_colors" not in out and "plot_theme_overrides" not in out

    def test_genome_size(self):
        sizes = {"130,000,000": 130000000, "130 000 000": 130000000, "1.3e8": 130000000,
                 "130000000": 130000000, "<auto>": None, "": None}
        cases = [{"genomes": {"G": {"fasta_file": "a.fa", "genomesize": s}}} for s in sizes]
        for (text, want), res in zip(sizes.items(), run_builder(cases)["results"]):
            assert res["out"]["genomes"]["G"].get("genomesize") == want, text
        # Refused by exportYAML: NaN, which JSON writes as null.
        for text in ("130 Mb", "1,3e8", "12,34", "0", "-5", "hs"):
            out = run_builder([{"genomes": {"G": {"fasta_file": "a.fa", "genomesize": text}}}])
            assert out["results"][0]["out"]["genomes"]["G"]["genomesize"] is None, text
        body = BUILDER.read_text().split("function exportYAML() {")[1].split("\n}\n")[0]
        assert "isNaN(genomeSizeValue(configState.genomes[g].genomesize))" in body

    def test_other_spellings(self):
        res = run_builder([
            {"dmr_thresholds": {"min_diff": "AUTO", "valley": 0.5}},
            {"dmr_thresholds": {"min_diff": {"CG": 0.4}}},
            {"sample_registration": False, "hash_local_inputs": "no", "uid_prefix_length": "10"},
            {"chip_mapping_strategy": "mine", "bt2_mapping_strategy": {"mine": {"map_pe": "x"}}},
            {"heatmaps": {"regions": {"middle": "-m 3000 --unscaled5prime 100"}}},
            {"fixed_mc_scales": "maybe", "browser_extra_tracks": "a.bed", "heat_mcg": [1]},
        ])["results"]
        assert res[0]["out"]["dmr_thresholds"] == {
            "min_diff": "auto", "valley": {"CG": 0.5, "CHG": 0.5, "CHH": 0.5}}
        assert res[1]["out"]["dmr_thresholds"] == {"min_diff": {"CG": 0.4}}
        assert res[2]["out"]["sample_registration"] == "off"
        assert res[2]["out"]["hash_local_inputs"] is False
        assert res[2]["out"]["uid_prefix_length"] == 10
        assert res[3]["out"]["bt2_mapping_strategy"] == {"mine": {"map_pe": "x"}}
        assert res[3]["out"]["chip_mapping_strategy"] == "mine"
        assert res[4]["out"]["heatmaps"]["regions"] == {"middle": "-m 3000 --unscaled5prime 100"}
        assert res[4]["errors"] == []
        assert len(res[5]["alerts"]) == 2
        for name, alert in (("fixed_mc_scales", 0), ("heat_mcg", 0), ("browser_extra_tracks", 1)):
            assert name in res[5]["alerts"][alert]
            assert name not in res[5]["out"]
        assert "uses their default instead" in res[5]["alerts"][0]


    def test_the_old_filter_of_a_strategy_is_named_not_kept(self):
        old = {"map_pe": "x", "filter": "-b -h -q 20 -F 256"}
        res = run_builder([{"bt2_mapping_strategy": {s: dict(old) for s in ("default", "custom", "mine")}}])
        res = res["results"][0]
        assert res["out"]["bt2_mapping_strategy"] == {s: {"map_pe": "x"} for s in ("default", "custom", "mine")}
        for s in ("default", "custom", "mine"):
            assert any(f"bt2_mapping_strategy.{s}.filter -> bt2_mapping_strategy.{s}.min_mapq" in a
                       for a in res["alerts"])


class TestChecksBeforeExport:
    BAD = {
        "uid_prefix_length": ["5", "53", "8.5"], "atac_tracks.binsize": ["0", "x"],
        "motif_params.min_width": ["-1", "2", "9", "21"], "motif_params.max_width": ["31"],
        "motif_params.min_region_size": ["5"],
        "motif_params.streme_nmotifs": ["1.5"],
        "atac_tracks.params": ['--normalizeUsing "CPM"'],
        "bt2_mapping_strategy.custom.min_mapq": ["-1", "256", "7.5"],
        "heatmaps.tss.before": ["2010"],
        "heatmaps.regions.middle": ["5010", "0", "5kb", "5,000", "--unscaled5prime 100"],
        "heatmaps.regions.bs_mc": ["300"], "heat_mcg": ["0", "101"],
        "dmr_thresholds.q_value": ["2", "0", "1"], "dmr_thresholds.min_cytosines": ["not a number"],
        "trim_front_PBAT": ["-1", "not a number"], "dmr_thresholds.maxseg.CHH": ["-2"],
        "plot_theme_overrides.strip_fill": ["gray999"], "plot_theme_overrides.dash_cycle": ["solid, wavy"],
        "plot_theme_overrides.heatmap_interpolation": ["ChIP=smooth", "nearest", "RNA=nearest"],
        "plot_theme_overrides.base_size": ["0"],
    }

    def test_bad_values_are_refused(self):
        states = [{"state": {k: v}} for k, vals in self.BAD.items() for v in vals]
        for case, res in zip(states, run_builder(states)["results"]):
            assert len(res["errors"]) >= 1, case

    def test_a_message_names_the_field(self):
        res = run_builder([{"state": {"dmr_thresholds.bin_size": "0"}}])["results"][0]
        assert res["errors"] == ["Bin size (bp) (dmr_thresholds.bin_size): a whole number of 1 or more"]

    def test_both_windows_empty(self):
        res = run_builder([{"state": {"heatmaps.tss.before": "0", "heatmaps.tss.after": "0"}},
                           {"state": {"heatmaps.regions.before": "0", "heatmaps.regions.after": "0"}}])
        assert "both 0" in res["results"][0]["errors"][0]
        assert res["results"][1]["errors"] == []

    def test_blank_fields_take_the_default(self, tables):
        blank = {f["path"]: "" for f in tables["fields"] if f["type"] not in ("flag", "choice", "text")}
        res = run_builder([{"state": blank}])["results"][0]
        assert res["errors"] == []
        assert not [p for p in blank if get(res["out"], p.split(".")) is not None]

    def test_a_cleared_text_is_exported_empty(self):
        """"--pbat" can be removed: "" is a value, except where it means the default."""
        out = run_builder([{"state": {"mC_mapping.PBAT.map_se": "", "genome_dir": "",
                                      "dmc_methylation.alignment.preset": ""}}])["results"][0]["out"]
        assert out["mC_mapping"] == {"PBAT": {"map_se": ""}}
        assert "genome_dir" not in out and "dmc_methylation" not in out

    def test_dmc_inputs_follow_the_intermediate_files(self):
        """Kept with all, deleted with standard and none, its own switch under custom."""
        res = run_builder([{"state": {"keep_intermediates": tier, "keep_dmc_inputs": on}}
                           for tier in ("standard", "none", "all", "custom") for on in (False, True)])
        kept = [r["out"].get("keep_dmc_inputs") for r in res["results"]]
        assert kept == [None, None, None, None, True, True, None, True]

    def test_imported_dmc_inputs_against_the_tier(self):
        """standard or none with keep_dmc_inputs, all without: custom, the same files kept."""
        snakefile = (REPO / "workflow" / "Snakefile").read_text()
        tiers = ast.literal_eval(re.search(r"^TIER_DEFAULTS = (\{.*?^\})", snakefile, re.M | re.S).group(1))
        names = ("standard", "none", "all")
        # the switches of the file count only under custom: they must not come through
        res = run_builder([{**{k: not v for k, v in tiers[t].items()}, "keep_intermediates": t,
                            "keep_dmc_inputs": t != "all"} for t in names])
        for name, r in zip(names, res["results"]):
            out = {k: v for k, v in r["out"].items() if k.startswith("keep_")}
            assert out == {"keep_intermediates": "custom", **tiers[name],
                           **({} if name == "all" else {"keep_dmc_inputs": True})}

    @pytest.mark.parametrize("tier,keep", [("standard", False), ("none", False), ("all", True), ("all", None)])
    def test_imported_dmc_inputs_as_the_tier(self, tier, keep):
        cfg = {"keep_intermediates": tier, **({} if keep is None else {"keep_dmc_inputs": keep})}
        assert run_builder([cfg])["results"][0]["out"]["keep_intermediates"] == tier

    def test_the_pipeline_takes_the_exported_values(self, shipped):
        """A file with every field changed passes the pipeline's own checks."""
        cfg = copy.deepcopy(shipped)
        for path, value in TestImportThenExport().cases(shipped):
            if path[0] != "an_option_of_tomorrow":
                put(cfg, path, value)
        res = run_builder([cfg])["results"][0]
        assert res["errors"] == []
        out = res["out"]
        assert config_validation.find_quoted_params(out) == []
        assert config_validation.replaced_options(out) == []
        config_validation.motif_settings(out)
        config_validation.plot_theme_spec(out)
        sample_registry.registration_settings(out)
        sample_registry.hash_setting(out)
        tracks = browser_extra_tracks.normalize_extra_tracks(out["browser_extra_tracks"])
        assert [t["label"] for t in tracks] == ["P", "q"]


def test_extra_track_labels_match_the_pipeline():
    """extraTrackLabel mirrors label_from_path (checked before the export)."""
    paths = ["a/b.bed", "x.bed.gz", ".hidden", "..bed", "noext", "a.b.c", "d/.x.bed"]
    code = """
const fs = require("fs"), vm = require("vm");
const html = fs.readFileSync(process.argv[1], "utf8");
const ctx = {};
vm.createContext(ctx);
vm.runInContext(html.match(/^function extraTrackLabel\\([\\s\\S]*?^}/m)[0], ctx);
console.log(JSON.stringify(JSON.parse(process.argv[2]).map((p) => ctx.extraTrackLabel(p))));
"""
    proc = subprocess.run(["node", "-e", code, str(BUILDER), json.dumps(paths)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert json.loads(proc.stdout) == [browser_extra_tracks.label_from_path(p) for p in paths]
