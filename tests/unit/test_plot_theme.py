"""plot_theme.R: the shared theme every R plotting script takes its look from,
and plot_theme_spec, which hands the options-YAML choice to it as JSON.

The R tests source plot_theme.R in a throwaway Rscript and print what they
check. Skipped where Rscript with ggplot2 and jsonlite is not installed.
"""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
THEME = REPO / "workflow" / "scripts" / "plot_theme.R"
SMK = REPO / "workflow" / "rules" / "combined_analysis.smk"

sys.path.insert(0, os.path.join(REPO, "workflow", "scripts"))
from config_validation import (  # noqa: E402
    REMOVED_PLOT_OPTIONS, THEME_TYPES, plot_theme_spec, unmatched_theme_entries)


def spec_json(cfg):
    return json.loads(plot_theme_spec(cfg))


def _have_r():
    if not shutil.which("Rscript"):
        return False
    proc = subprocess.run(["Rscript", "-e", "library(ggplot2); library(jsonlite)"],
                          capture_output=True)
    return proc.returncode == 0


needs_r = pytest.mark.skipif(not _have_r(), reason="Rscript with ggplot2/jsonlite not found")


def _r(code, theme_spec=None, tmp_path=None):
    """Run R code after sourcing plot_theme.R; `th` is the loaded theme."""
    theme_file = ""
    if theme_spec is not None:
        theme_file = str(tmp_path / "theme.json")
        Path(theme_file).write_text(json.dumps(theme_spec))
    prog = f'source("{THEME}"); th <- epicc_theme("{theme_file}"); {code}'
    return subprocess.run(["Rscript", "-e", prog], capture_output=True, text=True)


# --- plot_theme_spec (Python side) -----------------------------------------

class TestPlotThemeSpec:
    def test_defaults_when_unset(self):
        assert spec_json({}) == {"theme": "default", "overrides": {}}

    def test_passes_name_and_overrides(self):
        cfg = {"plot_theme": "presentation",
               "plot_theme_overrides": {"base_size": 12,
                                        "heatmap_colors": {"RNAseq": ["white", "darkgreen"]}}}
        assert spec_json(cfg) == {
            "theme": "presentation",
            "overrides": {"base_size": 12, "heatmap_colors": {"RNAseq": ["white", "darkgreen"]}}}

    def test_null_overrides_block_is_empty(self):
        # A YAML key with every child commented out parses as None.
        assert spec_json({"plot_theme_overrides": None})["overrides"] == {}

    def test_overrides_must_be_a_mapping(self):
        with pytest.raises(ValueError, match="plot_theme_overrides"):
            plot_theme_spec({"plot_theme_overrides": ["base_size", 12]})

    def test_name_must_be_a_string(self):
        with pytest.raises(ValueError, match="plot_theme"):
            plot_theme_spec({"plot_theme": 3})

    def test_stable_text_for_the_same_choice(self):
        # The JSON is a Snakemake param: key order must not make it differ
        # between runs and retrigger the plot rules.
        a = plot_theme_spec({"plot_theme_overrides": {"base_size": 12, "line_width": 1.0}})
        b = plot_theme_spec({"plot_theme_overrides": {"line_width": 1.0, "base_size": 12}})
        assert a == b


# --- removed deeptools plot options, map entries, unmatched keys -------------

class TestRemovedPlotOptions:
    def test_shipped_options_file(self):
        import yaml
        cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        for key in REMOVED_PLOT_OPTIONS:
            assert key not in cfg
        plot_theme_spec(cfg)

    @pytest.mark.parametrize("key,value", [
        ("heatmaps_plot_params", {"all": "--colorMap seismic"}),
        ("profiles_plot_params", "--plotType lines"),
        ("heatmap_sort_mc_after_others", False),
    ])
    def test_each_stops_the_run_naming_its_replacement(self, key, value):
        with pytest.raises(ValueError, match=key) as e:
            plot_theme_spec({key: value})
        assert REMOVED_PLOT_OPTIONS[key] in str(e.value)

    def test_snakefile_has_no_translation_left(self):
        text = (REPO / "workflow" / "Snakefile").read_text()
        assert "R_DRAWN_PLOT_FAMILIES" not in text
        assert "PLOT_THEME_JSON = plot_theme_spec(config)" in text


class TestTypeMapEntries:
    def test_colour_maps_lists_and_marks_pass(self):
        cfg = {"plot_theme_overrides": {
            "heatmap_colors": {"RNAseq": "viridis", "H3K9me2": "Reds_r",
                               "sRNA_24nt": ["white", "#00ff00"]},
            "heatmap_interpolation": {"ChIP": "nearest"}}}
        assert spec_json(cfg)["overrides"] == cfg["plot_theme_overrides"]

    def test_unknown_colour_map(self):
        with pytest.raises(ValueError, match="heatmap_colors.RNAseq: unknown colour map 'nonesuch'"):
            plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": {"RNAseq": "nonesuch"}}})

    @pytest.mark.parametrize("value", [["red"], 3, [1, 2]])
    def test_a_colour_list_needs_two_colours(self, value):
        with pytest.raises(ValueError, match="at least two colours"):
            plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": {"RNAseq": value}}})

    @pytest.mark.parametrize("method", ["bicubic", "none", "lanczos"])
    def test_only_bilinear_and_nearest(self, method):
        with pytest.raises(ValueError, match="bilinear, nearest"):
            plot_theme_spec({"plot_theme_overrides": {"heatmap_interpolation": {"RNAseq": method}}})

    def test_a_map_must_be_a_mapping(self):
        with pytest.raises(ValueError, match="heatmap_colors must map"):
            plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": "viridis"}})

    def test_unmatched_entries(self):
        cfg = {"plot_theme_overrides": {
            "heatmap_colors": {"RNAseq": "viridis", "H3K9me2": "Reds", "H3K9me": "Blues",
                               "RAMPAGE": "PuOr", "mCHG": "Greens"},
            "heatmap_interpolation": {"sRNA_25nt": "nearest", "sRNA_24nt": "nearest"}}}
        marks = {"H3K9me2", "RAMPAGE", "sRNA_24nt"}
        assert unmatched_theme_entries(cfg, marks) == [
            "plot_theme_overrides.heatmap_colors.H3K9me",
            "plot_theme_overrides.heatmap_interpolation.sRNA_25nt"]
        assert unmatched_theme_entries({}, marks) == []

    def test_theme_types_match_the_theme(self):
        # Every entry plot_theme.R gives heatmap_colors / heatmap_interpolation
        # is a THEME_TYPE, so no default entry is reported as unmatched.
        text = THEME.read_text()
        for key in ("heatmap_colors", "heatmap_interpolation"):
            block = text[text.index(f"  {key} = list(") + len(f"  {key} = list("):]
            block = block[:block.index("\n  )")]
            entries = re.findall(r"^\s+(\w+) =", block, flags=re.M)
            assert set(entries) <= set(THEME_TYPES), key
        assert {"mCG", "mCHG", "mCHH"} <= set(THEME_TYPES)


def test_colour_map_table_is_sorted_and_complete():
    table = json.loads((REPO / "workflow" / "scripts" / "plot_colormaps.json").read_text())
    maps = table["maps"]
    assert {"seismic", "Oranges", "viridis", "RdBu", "coolwarm"} <= set(maps)
    assert all(len(v) == 17 and all(c.startswith("#") and len(c) == 7 for c in v)
               for v in maps.values())
    assert not any(n.endswith("_r") for n in maps)


def test_profile_rule_hands_the_theme_to_the_r_script():
    text = SMK.read_text()
    assert "theme = PLOT_THEME_JSON" in text
    assert '"$TMPDIR/plot_theme.json"' in text


# --- plot_theme.R ------------------------------------------------------------

@needs_r
class TestTheme:
    def test_default_theme_without_a_file(self, tmp_path):
        proc = _r("cat(th$base_size, th$line_width, length(th$palette))")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["11", "0.6", "20"]

    def test_palette_matches_the_snakemake_tab20(self, tmp_path):
        # Same list as _PALETTES["tab20"] in combined_analysis.smk.
        text = SMK.read_text()
        block = text[text.index('"tab20": ['):]
        block = block[:block.index("]")]
        smk_tab20 = [c.strip().strip('"').lower() for c in block.split("[", 1)[1].split(",") if c.strip()]
        proc = _r("cat(tolower(th$palette), sep='\\n')")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == smk_tab20

    def test_named_theme(self, tmp_path):
        proc = _r("cat(th$base_size)", {"theme": "presentation", "overrides": {}}, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.strip() == "15"

    def test_override_replaces_one_key(self, tmp_path):
        proc = _r("cat(th$base_size, th$line_width)",
                  {"theme": "default", "overrides": {"base_size": 14}}, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["14", "0.6"]

    def test_override_applies_on_top_of_the_named_theme(self, tmp_path):
        proc = _r("cat(th$base_size, th$line_width)",
                  {"theme": "presentation", "overrides": {"line_width": 2}}, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["15", "2"]

    def test_unknown_key_is_an_error(self, tmp_path):
        proc = _r("", {"theme": "default", "overrides": {"base_sise": 14}}, tmp_path)
        assert proc.returncode != 0
        assert "base_sise" in proc.stderr

    def test_wrong_type_is_an_error(self, tmp_path):
        proc = _r("", {"theme": "default", "overrides": {"base_size": "big"}}, tmp_path)
        assert proc.returncode != 0
        assert "base_size" in proc.stderr

    def test_unknown_theme_is_an_error(self, tmp_path):
        proc = _r("", {"theme": "neon", "overrides": {}}, tmp_path)
        assert proc.returncode != 0
        assert "neon" in proc.stderr and "presentation" in proc.stderr

    def test_heatmap_colors_is_an_open_map(self, tmp_path):
        # New data types may be added; others keep their defaults.
        spec = {"theme": "default",
                "overrides": {"heatmap_colors": {"H3K9me2": ["white", "black"]}}}
        proc = _r("cat(epicc_heatmap_colors(th, 'H3K9me2'), '|', "
                  "epicc_heatmap_colors(th, 'mC')[1])", spec, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["white", "black", "|", "#FFF5EB"]

    def test_a_marks_entry_wins_over_its_type(self, tmp_path):
        spec = {"theme": "default",
                "overrides": {"heatmap_colors": {"H3K9me2": ["white", "black"],
                                                 "ChIP": ["white", "blue"]},
                              "heatmap_interpolation": {"sRNA_24nt": "nearest"}}}
        proc = _r("cat(epicc_heatmap_colors(th, 'ChIP', 'H3K9me2'), '|', "
                  "epicc_heatmap_colors(th, 'ChIP', 'H3K27me3'), '|', "
                  "epicc_heatmap_colors(th, 'ChIP'), '|', "
                  "epicc_heatmap_interpolation(th, 'sRNA', 'sRNA_24nt'), "
                  "epicc_heatmap_interpolation(th, 'sRNA', 'sRNA_21nt'))", spec, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["white", "black", "|", "white", "blue", "|",
                                       "white", "blue", "|", "nearest", "bilinear"]

    def test_rampage_is_seismic_with_an_entry_of_its_own(self, tmp_path):
        # Seismic by default, like RNA-seq, but an RNAseq entry leaves it alone.
        proc = _r("cat(identical(epicc_heatmap_colors(th, 'RAMPAGE', 'RAMPAGE'), "
                  "epicc_heatmap_colors(th, 'RNAseq')))")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["TRUE"]
        spec = {"theme": "default", "overrides": {"heatmap_colors": {"RNAseq": "Reds"}}}
        proc = _r("cat(identical(epicc_heatmap_colors(th, 'RAMPAGE', 'RAMPAGE'), "
                  "epicc_heatmap_colors(th, 'ChIP')), identical(epicc_heatmap_colors(th, 'RNAseq'), "
                  "epicc_colormap('Reds')))", spec, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["TRUE", "TRUE"]
        # Its own entry, by type or mark key alike (RAMPAGE is both), is used.
        spec = {"theme": "default", "overrides": {"heatmap_colors": {"RAMPAGE": "Greens"},
                                                  "heatmap_interpolation": {"RAMPAGE": "nearest"}}}
        proc = _r("cat(identical(epicc_heatmap_colors(th, 'RAMPAGE', 'RAMPAGE'), "
                  "epicc_colormap('Greens')), identical(epicc_heatmap_colors(th, 'RNAseq'), "
                  "epicc_heatmap_colors(th, 'ChIP')), "
                  "epicc_heatmap_interpolation(th, 'RAMPAGE', 'RAMPAGE'))", spec, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["TRUE", "TRUE", "nearest"]

    def test_heatmap_colour_single_name_must_be_a_colour_map(self, tmp_path):
        # One string is a colour-map name; a single colour is not a ramp.
        spec = {"theme": "default", "overrides": {"heatmap_colors": {"RNAseq": "red"}}}
        proc = _r("", spec, tmp_path)
        assert proc.returncode != 0
        assert "Unknown colour map 'red'" in proc.stderr

    def test_heatmap_colour_by_map_name(self, tmp_path):
        spec = {"theme": "default",
                "overrides": {"heatmap_colors": {"RNAseq": "viridis", "sRNA": "viridis_r"}}}
        proc = _r("r <- epicc_heatmap_colors(th, 'RNAseq'); s <- epicc_heatmap_colors(th, 'sRNA'); "
                  "cat(length(r), r[1], r[17], identical(rev(r), s))", spec, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["17", "#440154", "#fde725", "TRUE"]

    def test_colour_map_table_matches_the_seismic_default(self, tmp_path):
        # plot_colormaps.json samples matplotlib; the theme's exact seismic
        # stops are its 0, 1/4, 3/4 and 1 points.
        proc = _r("m <- toupper(epicc_colormap('seismic')); cat(m[c(1, 5, 13, 17)])")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["#00004C", "#0101FF", "#FE0000", "#800000"]

    @pytest.mark.parametrize("dtype,mode", [
        ("ChIP", "bilinear"), ("RNAseq", "bilinear"), ("mC", "nearest"),
        ("mCHH", "nearest"),        # context -> mC
        ("ChIP_narrow", "bilinear"),
        ("H3K9me2", "bilinear"),    # unknown -> default
    ])
    def test_heatmap_interpolation_defaults_and_fallbacks(self, tmp_path, dtype, mode):
        proc = _r(f"cat(epicc_heatmap_interpolation(th, '{dtype}'))")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.strip() == mode

    def test_heatmap_interpolation_is_an_open_map(self, tmp_path):
        spec = {"theme": "default",
                "overrides": {"heatmap_interpolation": {"mCG": "bilinear", "default": "nearest"}}}
        proc = _r("cat(epicc_heatmap_interpolation(th, 'mCG'), epicc_heatmap_interpolation(th, 'mCHG'), "
                  "epicc_heatmap_interpolation(th, 'ChIP'), epicc_heatmap_interpolation(th, 'H3K4me3'))",
                  spec, tmp_path)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["bilinear", "nearest", "bilinear", "nearest"]

    def test_heatmap_interpolation_values(self, tmp_path):
        bad = _r("", {"theme": "default", "overrides": {"heatmap_interpolation": {"RNAseq": "bicubic"}}},
                 tmp_path)
        assert bad.returncode != 0
        assert "heatmap_interpolation.RNAseq must be one of bilinear, nearest" in bad.stderr

    def test_heatmap_raster_dpi(self, tmp_path):
        ok = _r("cat(th$heatmap_raster_dpi)",
                {"theme": "default", "overrides": {"heatmap_raster_dpi": 300}}, tmp_path)
        assert ok.returncode == 0, ok.stderr
        assert ok.stdout.strip() == "300"

    def test_profile_type_choices(self, tmp_path):
        ok = _r("cat(th$profile_type)", {"theme": "default", "overrides": {"profile_type": "se"}},
                tmp_path)
        assert ok.returncode == 0, ok.stderr
        assert ok.stdout.strip() == "se"
        bad = _r("", {"theme": "default", "overrides": {"profile_type": "heatmap"}}, tmp_path)
        assert bad.returncode != 0
        assert "profile_type must be one of lines, fill, se, std" in bad.stderr

    @pytest.mark.parametrize("dtype,first", [
        ("mCHG", "#FFF5EB"),        # context -> mC
        ("ChIP_broad", "#00004C"),  # combined token -> its family
        ("H3K27me3", "#00004C"),    # unknown -> default
    ])
    def test_heatmap_colour_fallbacks(self, tmp_path, dtype, first):
        proc = _r(f"cat(epicc_heatmap_colors(th, '{dtype}')[1])")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.strip() == first

    def test_dashes_split_only_shared_colours(self, tmp_path):
        proc = _r("d <- epicc_dashes(th, c(WT='#1f77b4', ddm1='#ff7f0e', WT_CR='#1f77b4')); "
                  "cat(paste(names(d), d, sep='='))")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["WT=solid", "ddm1=solid", "WT_CR=dashed"]

    def test_legend_wraps_at_max_rows(self, tmp_path):
        proc = _r("cat(epicc_legend_ncol(th, 1), epicc_legend_ncol(th, 25), epicc_legend_ncol(th, 26))")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["1", "1", "2"]

    def test_ggtheme_builds(self, tmp_path):
        proc = _r("g <- epicc_ggtheme(th); cat(inherits(g, 'theme'), "
                  "inherits(g$panel.grid.minor, 'element_blank'))")
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.split() == ["TRUE", "TRUE"]


def test_rna_rampage_key_refused_with_its_new_name():
    import pytest as _pt
    from config_validation import plot_theme_spec, plot_ranges_spec
    with _pt.raises(ValueError, match="now RAMPAGE"):
        plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": {"RNA_RAMPAGE": "Reds"}}})
    with _pt.raises(ValueError, match="now RAMPAGE"):
        plot_ranges_spec({"plot_ranges": {"heatmap": {"RNA_RAMPAGE": [0, 1]}}})


def test_all_white_heatmap_list_refused():
    import pytest as _pt
    from config_validation import plot_theme_spec
    with _pt.raises(ValueError, match="every colour is white"):
        plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": {"ChIP": ["white", "#FFF"]}}})
    plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": {"ChIP": ["white", "navy"]}}})
