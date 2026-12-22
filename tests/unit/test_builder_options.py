"""Builder options from issue #128, and the pipeline side of one of them.

- fastp settings by assay: an entry for CUT_RUN / CUT_TAG (or any Assay) in
  quality_threshold, min_read_length, trim_front, adapter1, adapter2 wins over
  the data type's (sample_sheet.trimming_setting), and the trimming rules
  look settings up through it.
- the builder: CUT&RUN / CUT&Tag trimming fields, heatmap colours by data
  type and mark, structural RNA classes as checkboxes, fingerprint help, and
  the beginner-facing wording of the 12-01 comment (tiers, results folder,
  JASPAR link, TMPDIR, SEACR, plot choices).
  Its helpers run in node (tests/unit/js/builder_options_test.js), skipped
  where node is absent.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
BUILDER = REPO / "tools" / "epicc-builder.html"
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from sample_sheet import TRIMMING_KEYS, trimming_setting  # noqa: E402

CONFIG = {
    "adapter1": {"ChIP": "auto", "ATAC": "NEXTERA", "mC": "auto",
                 "CUT_TAG": "CTGTCTCTTATACACATCT", "PBAT": "PBATAD"},
    "trim_front": {"ChIP": 0, "mC": 0, "CUT_RUN": 3, "CUT_TAG": None},
}


class TestTrimmingSetting:
    @pytest.mark.parametrize("assay,env,key,want", [
        ("ChIP_broad", "ChIP", "adapter1", "auto"),
        ("CUT_TAG_narrow", "ChIP", "adapter1", "CTGTCTCTTATACACATCT"),
        ("CUT_TAG", "ChIP", "adapter1", "CTGTCTCTTATACACATCT"),  # control row: no peak type
        ("CUT_RUN_broad", "ChIP", "adapter1", "auto"),           # no entry: ChIP's
        ("CUT_RUN_broad", "ChIP", "trim_front", 3),
        ("CUT_TAG_broad", "ChIP", "trim_front", 0),              # null entry: ChIP's
        ("PBAT", "mC", "adapter1", "PBATAD"),
        ("WGBS", "mC", "adapter1", "auto"),
        ("ATAC", "ATAC", "adapter1", "NEXTERA"),
    ])
    def test_assay_entry_wins(self, assay, env, key, want):
        assert trimming_setting(CONFIG, key, assay, env) == want

    def test_missing_data_type_still_fails(self):
        with pytest.raises(KeyError):
            trimming_setting(CONFIG, "adapter1", "RNAseq", "RNA")

    def test_shipped_options_unchanged_for_every_assay(self):
        """No assay entries ship, so every assay gets its data type's value
        and existing runs see the same trimming params (nothing reruns)."""
        cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        envs = {"ChIP", "RNA", "mC", "sRNA", "ATAC"}
        for key in TRIMMING_KEYS:
            assert set(cfg[key]) == envs, key
        pairs = [("ChIP_broad", "ChIP"), ("CUT_RUN_narrow", "ChIP"), ("CUT_TAG_broad", "ChIP"),
                 ("RAMPAGE", "RNA"), ("PBAT", "mC"), ("sRNA", "sRNA"), ("ATAC", "ATAC")]
        for key in TRIMMING_KEYS:
            for assay, env in pairs:
                assert trimming_setting(cfg, key, assay, env) == cfg[key][env]

    def test_trimming_rules_use_it(self):
        """The trim rules (sample cache) take their fastp settings from the
        trim digest, which _trim_settings fills with trimming_setting."""
        for rules in ("sample_tree.smk", "sample_download.smk"):
            smk = (REPO / "workflow" / "rules" / rules).read_text()
            for key in TRIMMING_KEYS:
                assert f"config['{key}'][" not in smk
                assert f'config["{key}"][' not in smk
        snakefile = (REPO / "workflow" / "Snakefile").read_text()
        trim = snakefile[snakefile.index("def _trim_settings(row):"):]
        trim = trim[:trim.index("\ndef ")]
        assert 'trimming_setting(config, k, row["Assay"], row["env"])' in trim


@pytest.fixture(scope="module")
def html():
    return BUILDER.read_text()


class TestBuilderSource:
    def test_section_names_all_three_pulldown_assays(self, html):
        assert "ChIP-seq / CUT&RUN / CUT&Tag Advanced Options" in html
        assert '"Peak calling: ChIP-seq"' in html
        assert '"Peak calling: CUT&RUN and CUT&Tag"' in html

    def test_cut_trimming_fields_fall_back_to_chip(self, html):
        assert ('buildInheritRow(r[0], r[1] + "_" + assay, r[1] + "_" + env, r[2], envLabel)'
                in html)
        assert 'appendAssayTrimming(chipBody, a[0], "ChIP", "ChIP-seq", a[2]);' in html
        m = re.search(r"function trimmingKeys\(\) \{\n  return (\[.*?\]);", html)
        assert sorted(eval(m.group(1))) == sorted(TRIMMING_KEYS)

    def test_fingerprint_samples_is_explained(self, html):
        row = re.search(r'buildTextRow\("Fingerprint samples.*?\)\);', html, re.S).group(0)
        assert "500-bp genomic bins" in row and "half of the genome's bins" in row

    def test_cut_callpeaks_fields_round_trip(self, html):
        for key in ("epic2_params", "seacr_norm", "seacr_threshold",
                    "macs2_params_pe", "macs2_params_se"):
            assert f"{key}: configState.cut_{key}" in html
            assert f"cfg.cut_callpeaks.{key} != null" in html

    def test_pseudorep_control_round_trips(self, html):
        assert 'buildSelectRow("Pseudo-replicate control:", "pseudorep_control"' in html
        assert '[["matched", "matched (same number of reads)"], ["halves", "halves"], ["full", "full (ENCODE)"]]' in html
        assert "cfg.pseudorep_control = configState.pseudorep_control;" in html
        assert "if (cfg.pseudorep_control != null) configState.pseudorep_control" in html
        assert '"pseudorep_control"' in html  # a known key, not kept as unknown

    def test_structural_rna_classes_are_checkboxes(self, html):
        assert 'buildClassChecklist("Remove:", "structural_rna_filter")' in html
        assert 'buildClassChecklist("Exempt:", "structural_rna_keep")' in html
        assert "rRNA, tRNA and snRNA" in html

    def test_heatmap_colours_export_under_theme_overrides(self, html):
        assert "cfg.plot_theme_overrides = { heatmap_colors: hc.map };" in html
        assert "refreshHeatmapColorRows();" in html

    def test_export_refuses_bad_colours(self, html):
        body = html[html.index("function exportYAML() {"):]
        body = body[:body.index("\n}\n")]
        assert "heatmapColorsToConfig(configState.heatmap_colors" in body
        assert body.index("alert(") < body.index("configStateToYAML()")

    def test_browser_colours_export_round_trip_and_refuse_bad_ones(self, html):
        assert "if (Object.keys(bc.map).length) cfg.browser_colors = bc.map;" in html
        assert "configState.browser_colors = browserColorsFromConfig(bcIn);" in html
        # The palette goes out and comes back as browser_colors.default.
        assert 'bc.map = Object.assign({ "default": configState.browser_palette }, bc.map);' in html
        assert "configState.browser_palette = browserPaletteFromConfig(bcIn);" in html
        body = html[html.index("function exportYAML() {"):]
        body = body[:body.index("\n}\n")]
        assert "browserColorsToConfig(configState.browser_colors, rColorTable()).errors" in body
        assert body.index("Fix these browser colors") < body.index("configStateToYAML()")

    def test_browser_colour_rows_rebuild_with_the_heatmap_rows(self, html):
        # Wherever the heatmap rows rebuild (sRNA sizes, mC contexts, the form,
        # each Options-tab visit), the browser rows do too.
        assert html.count("refreshBrowserColorRows();") >= 4
        assert 'row.querySelector("input").addEventListener("change", refreshBrowserColorRows);' in html
        check = html[html.index("  function checkSrnaSizes() {"):]
        assert "refreshBrowserColorRows();" in check[:check.index("\n  }\n")]
        body = html[html.index("function refreshBrowserColorRows() {"):]
        body = body[:body.index("\n}\n")]
        # The palette, genes and TEs, then collapsed (details) the data types
        # under their warning and a row per mark of the sheet; an add box
        # outside the row ids (cfg-bc-<key>-<field>) that refuses default and
        # the renamed types; a drawing of the track in each row, no swatches.
        assert "heatmapThemeTypes" not in body
        assert body.index('id: "cfg-bc-palette"') < body.index('addRow(host, "genes"')
        assert body.index('addRow(host, "genes"') < body.index('el("details"')
        assert body.index('el("details"') < body.index("Warning: a data type's colors apply")
        assert body.index("BROWSER_DATA_TYPES.forEach") < body.index("marks.forEach(function(m) { markRow(body, m); })")
        assert 'id: "cfg-bcnew"' in body
        assert "browserKeyError(m)" in body
        assert "browserTrackSvg(browserTrackColors(" in body
        assert "color-swatch" not in html


class TestBuilderWording:
    """Beginner-facing wording of the options form (issue #128, 12-01 comment)."""

    def test_required_and_optional_are_the_two_tiers(self, html):
        form = html[html.index("function buildConfigForm() {"):]
        req = form.index('className: "cfg-tier", textContent: "Required Parameters"')
        opt = form.index('className: "cfg-tier", textContent: "Optional Parameters"')
        # Every section and advanced panel comes after the Optional heading.
        assert req < form.index('"analysis_name"') < opt
        assert opt < form.index('textContent: "Output Options"')
        assert opt < form.index("ChIP-seq / CUT&RUN / CUT&Tag Advanced Options")

    def test_results_folder_round_trips_and_is_omitted_when_blank(self, html):
        assert 'buildTextRow("Results folder:", "output_dir", "results"' in html
        assert 'if (configState.output_dir && configState.output_dir.trim() !== "")' in html
        assert "cfg.output_dir = configState.output_dir.trim();" in html
        assert 'configState.output_dir = cfg.output_dir != null ? String(cfg.output_dir) : "";' in html

    def test_jaspar_links_its_downloads(self, html):
        assert 'href: "https://jaspar.elixir.no/downloads/"' in html
        assert 'rel: "noopener"' in html

    def test_rfam_pin_toggle(self, html):
        """rfam_pin_release: a toggle in the sRNA section, exported only when
        off, imported (as jaspar_pin_release) with the pipeline's values only."""
        assert 'buildToggleRow("Pin the Rfam release (15.1)", "rfam_pin_release"' in html
        assert "rfam_pin_release: true," in html
        assert 'releasePinToConfig(cfg, "rfam_pin_release", configState.rfam_pin_release);' in html
        assert '["rfam_pin_release", "jaspar_pin_release"].forEach(function(k) {' in html
        form = html[html.index("function buildConfigForm()"):]
        assert form.index('"infernal_threshold"') < form.index('"rfam_pin_release"') \
            < form.index('"shortstack_params"')

    def test_jaspar_is_per_genome_with_a_pin_toggle(self, html):
        # No global database path any more: each genome has its menu, and the
        # Motifs section only pins the release.
        assert 'buildTextRow("JASPAR database:"' not in html
        assert "JASPAR2024_CORE_plants" not in html.replace(
            '"data/JASPAR2024_CORE_plants_non-redundant_pfms_meme.txt"', "")
        assert "body.appendChild(buildJasparRow(g));" in html
        assert 'buildToggleRow("Pin the JASPAR release (2026)", "jaspar_pin_release"' in html
        assert 'releasePinToConfig(cfg, "jaspar_pin_release", configState.jaspar_pin_release);' in html
        assert "if (jdb != null) cfg.genomes[gn].jaspar_db = jdb;" in html
        # The old top-level key is named on import, not moved into the genomes.
        assert "jaspar_set" not in html
        assert 'jaspar_db: "genomes.<GENOME>.jaspar_db",' in html
        # export refuses a custom value the pipeline would reject
        assert "Fix these JASPAR motif databases" in html

    def test_jaspar_groups_match_the_pipeline(self, html):
        from jaspar import GROUPS
        m = re.search(r"function jasparGroups\(\) \{\s*return (\[[^\]]*\]);", html)
        assert m and yaml.safe_load(m.group(1)) == list(GROUPS)

    def test_tmpdir_says_leave_the_default(self, html):
        assert '"use_node_tmpdir"' in html
        # It sits in the Folders section, before Output Options.
        form = html[html.index("function buildConfigForm() {"):]
        assert (form.index('textContent: "Folders"') < form.index('"use_node_tmpdir"')
                < form.index('textContent: "Output Options"'))
        assert "If unsure, leave this off." in html

    def test_seacr_non_is_explained_and_kept(self, html):
        # "non" is SEACR's own keyword: shown with a label, exported as is.
        assert '[["norm", "norm"], ["non", "non (no normalisation)"]]' in html

    def test_seacr_default_is_norm_everywhere(self, html):
        # Builder, shipped options file and the rule's fallback agree.
        assert 'cut_seacr_norm: "norm"' in html
        opts = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        assert opts["cut_callpeaks"]["seacr_norm"] == "norm"
        smk = (REPO / "workflow" / "rules" / "ChIPseq.smk").read_text()
        assert smk.count('.get("seacr_norm", "norm")') == 1   # in peak_caller_args
        assert '.get("seacr_norm", "non")' not in smk

    @pytest.mark.parametrize("key", ["heatmaps_scales", "heatmaps_sort_options",
                                     "profiles_scale", "browser_scales"])
    def test_plot_choices_are_explained(self, html, key):
        m = re.search(r'buildSelectRow\("[^"]*", "' + key + r'",\s*\[[^\]]*\],\s*"', html)
        assert m, key

    def test_srna_sizes_refresh_the_colour_rows(self, html):
        check = html[html.index("  function checkSrnaSizes() {"):]
        check = check[:check.index("\n  }\n")]
        assert "refreshHeatmapColorRows();" in check
        # Every field that moves a size or a bound rechecks: min read length,
        # track sizes, heatmap sizes, and the trimmed-FASTQs toggle.
        assert ("[srnaMinLenRow, srnaMinTrackRow, srnaMaxTrackRow, srnaSizesRow].forEach(function(row) {\n"
                '    row.querySelector("input").addEventListener("input", checkSrnaSizes);') in html
        assert 'trimmedRow.querySelector("input").addEventListener("change", function() { checkSrnaSizes(); });' in html

    def test_colour_rows_name_the_type_and_take_typed_marks(self, html):
        body = html[html.index("function refreshHeatmapColorRows() {"):]
        body = body[:body.index("\n}\n")]
        assert '"as " + typeLabel[heatmapMarkType(m)]' in body
        assert "as its data type" not in body
        assert "heatmapMarkName(newInp.value)" in body
        assert 'm !== "RAMPAGE"' in body
        # The add box's id must not be a possible colour-row id (cfg-hc-<mark>).
        assert 'id: "cfg-hcnew"' in body and '"cfg-hc-new"' not in body

    def test_srna_sizes_have_color_rows_without_srna_rows(self, html):
        body = html[html.index("function refreshHeatmapColorRows() {"):]
        body = body[:body.index("\n}\n")]
        assert "heatmapSrnaSizeMarks(configState.srna_heatmap_sizes, sb.min, sb.max)" in body
        # Under the sRNA type row, with no subheading of their own.
        assert 'if (t[0] === "sRNA") sizes.forEach(addMarkRow);' in body
        assert "sRNA sizes (" not in body
        # A size given a color then dropped from the field moves to "Other marks".
        assert "shownTypes.map(function(t) { return t[0]; }).concat(sizes, marks)" in body
        assert "heatmapColorMarks(table.getData())" in body

    def test_srna_sizes_checked_in_field_and_export(self, html):
        # The heatmap sizes are read against the track range everywhere: the
        # color rows, the plot-order preview and the export, which refuses a
        # bad track range or heatmap size first.
        assert "return srnaFormHeatmapSizes();" in html  # plot order
        assert "cfg.srna_heatmap_sizes = srnaFormHeatmapSizes();" in html
        export = html[html.index("function exportYAML() {"):]
        export = export[:export.index("\n}\n")]
        assert "srnaTrackSizesError(sb)" in export
        # Refused with or without sRNA samples, as the pipeline checks.
        assert "sheetHasSrnaRows" not in html
        assert "srnaHeatmapSizesError(configState.srna_heatmap_sizes, sb.min, sb.max)" in export
        assert export.index("srnaTrackSizesError") < export.index("configStateToYAML()")
        # The track sizes' own floor moves with the min read length.
        assert 'buildNumberRow("Min track size:", "srna_min_size", 1, 100)' in html
        assert "least the min read length (1 when the FASTQs come trimmed)" in html

    def test_mc_context_rows_follow_the_toggles(self, html):
        body = html[html.index("function refreshHeatmapColorRows() {"):]
        body = body[:body.index("\n}\n")]
        assert "heatmapShownTypes(types, plotOrderContexts())" in body
        assert 'row.querySelector("input").addEventListener("change", refreshHeatmapColorRows);' in html
        for c in ("CG", "CHG", "CHH"):
            assert f'"mc_context_{c}"' in html
            assert f"mc_context_{c}: true," in html  # all three on by default

    def test_nextflex_toggle_says_it_is_ignored_with_trimmed_fastqs(self, html):
        start = html.index('buildToggleRow("Nextflex V3 deduplication"')
        assert "ignored when \\\"Trimmed FASTQs already available?\\\"" in html[start:start + 700]

    def test_builder_spells_color(self, html):
        assert "colour" not in html.lower()

    def test_de_novo_mirna_gives_mirbase_advice(self, html):
        start = html.index('buildToggleRow("De novo miRNA discovery"')
        after = html[start:start + 900]
        assert "--known_miRNAs KNOWN_MIRNAS.fa" in after
        assert "where KNOWN_MIRNAS.fa holds your species' miRNA sequences" in after
        assert 'el("a", { href: "https://www.mirbase.org"' in after and 'textContent: "miRBase"' in after
        opts = (REPO / "config" / "epicc-options.yaml").read_text()
        assert "--known_miRNAs KNOWN_MIRNAS.fa" in opts and "miRBase" in opts

    def test_results_folder_help_has_no_colon_after_results(self, html):
        assert 'a folder named \\"results\\" inside' in html
        assert 'a folder named \\"results\\":' not in html

    def test_seacr_help_gives_seacr_recommendation(self, html):
        row = re.search(r'buildSelectRow\("SEACR normalisation:".*?\)\);', html, re.S).group(0)
        assert "recommends it unless" in row and "usual choice" not in row


class TestBuilderDeg:
    def test_fields_and_round_trip(self, html):
        for key in ("deg_test", "deg_fdr", "deg_min_log2fc", "deg_prior_count"):
            assert f'"{key}"' in html
        for key in ("srna_deg_fdr", "srna_deg_min_log2fc", "srna_deg_prior_count"):
            assert f'"{key}", "{key[5:]}", true, "RNA-seq"' in html
        assert '["", "same as RNA-seq"]' in html
        assert "cfg.deg_options = deg.deg_options;" in html
        assert "degFromConfig(cfg, configState);" in html

    def test_builder_keys_match_the_pipeline(self, html):
        from deg_options import DEG_DEFAULTS, DEG_TESTS
        m = re.search(r'buildSelectRow\("Test:", "deg_test", (\[.*?\])', html)
        assert tuple(eval(m.group(1))) == DEG_TESTS
        m = re.search(r'deg_test: "(\w+)", deg_fdr: ([\d.]+), deg_min_log2fc: ([\d.]+), '
                      r'deg_prior_count: ([\d.]+)', html)
        assert (m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4))) == \
            (DEG_DEFAULTS["test"], DEG_DEFAULTS["fdr"], DEG_DEFAULTS["min_log2fc"],
             DEG_DEFAULTS["prior_count"])


@pytest.mark.skipif(shutil.which("node") is None, reason="node not available")
def test_builder_helpers_in_node():
    proc = subprocess.run(["node", str(REPO / "tests" / "unit" / "js" / "builder_options_test.js")],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr


@pytest.mark.skipif(shutil.which("node") is None, reason="node not available")
def test_builder_script_parses(tmp_path):
    scripts = re.findall(r"<script>([\s\S]*?)</script>", BUILDER.read_text())
    js = tmp_path / "page.js"
    js.write_text("\n".join(scripts))
    proc = subprocess.run(["node", "--check", str(js)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr


def test_upset_options_wiring():
    """Import reads the UpSet switches as the pipeline does (_flag), and
    export refuses an intersection count the pipeline would."""
    html = BUILDER.read_text()
    imp = html[html.index("function handleYAMLImport"):]
    imp = imp[:imp.index("\n}\n")]
    assert ('["upset_allreps", "srna_upset_allreps", "srna_upset_require_all_reps",\n'
            '   "motifs", "motifs_allreps", "use_node_tmpdir", "force_bam_realign"]') in imp
    assert "configState[k] = flagFromConfig(cfg[k], configState[k]);" in imp
    assert "!!cfg.upset_allreps" not in imp and "!!cfg.srna_upset" not in imp
    assert "!!cfg.motifs" not in imp and "!!cfg.force_bam_realign" not in imp
    assert "!!cfg.use_node_tmpdir" not in imp
    exp = html[html.index("function exportYAML"):]
    exp = exp[:exp.index("\n}\n")]
    assert exp.index("upsetIntersectionsError(configState.upset_n_intersections)") < exp.index("configStateToYAML()")


def test_motifs_allreps_follows_motifs():
    """motifs_allreps only adds to motifs (config_validation.motif_switches):
    its row sits right under the motifs toggle, shows only while motifs is
    on, and is exported only then."""
    html = BUILDER.read_text()
    form = html[html.index("function buildConfigForm"):]
    form = form[:form.index("\n}\n")]
    assert ("  outSec.appendChild(motifsRow);\n"
            "  outSec.appendChild(motifsAllrepsRow);") in form
    assert 'motifsAllrepsRow.style.display = configState.motifs ? "" : "none";' in form
    assert 'motifsRow.querySelector("input").addEventListener("change", syncMotifsAllrepsRow);' in form
    assert form.count('"motifs_allreps"') == 1
    exp = html[html.index("function configStateToYAML"):]
    exp = exp[:exp.index("\n}\n")]
    assert "  if (configState.motifs) cfg.motifs_allreps = configState.motifs_allreps;" in exp
    assert exp.count("cfg.motifs_allreps") == 1

