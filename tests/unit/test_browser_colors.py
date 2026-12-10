"""browser_colors: the line and fill colours of the browser tracks, one entry
per mark, and of the genes and TEs tracks.

Checked here: the option's parsing (config_validation.browser_colors_spec,
r_colour_hex), the colours a data track gets (plot_colours.track_colours:
without an entry, the Set2 shades the browser drew before the option), the
default palette (one colour per mark of the genome, Set2 then Dark2), the
browser display the rule joins, the --browser-colors flag, the rule's
annotation-colour arguments, and that the builder embeds the same R colour
table as the pipeline.
"""

import argparse
import colorsys
import importlib.util
import json
import re
import subprocess
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tests" / "unit"))
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from config_validation import (  # noqa: E402
    browser_colors_spec,
    browser_entry,
    r_colour_hex,
    unmatched_browser_colors,
)
from plot_colours import (  # noqa: E402
    BROWSER_TRACK_PALETTE,
    annotation_colours,
    browser_track_palette,
    lighter,
    track_colours,
)

SMK = REPO / "workflow" / "rules" / "combined_analysis.smk"
R_SCRIPT = REPO / "workflow" / "scripts" / "R_browser_plot.R"
BUILDER = REPO / "tools" / "epicc-builder.html"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_browser_colors", str(REPO / "epicc"))
    spec = importlib.util.spec_from_loader("epicc_cli_browser_colors", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_browser_colors", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


# --- colours R knows ------------------------------------------------------------

@pytest.mark.parametrize("value,hexval", [
    ("#1B9E77", "#1b9e77"), ("#1b9e7780", "#1b9e7780"),
    ("darkgreen", "#006400"), ("Dark Green", "#006400"), ("grey60", "#999999"),
    ("transparent", "#ffffff00"), ("#C00", "#cc0000"), ("#c008", "#cc000088"),
])
def test_r_colours(value, hexval):
    assert r_colour_hex(value) == hexval


@pytest.mark.parametrize("value", ["#12345", "#12", "#gggggg", "verydarkgreen", "", 3, None, "1"])
def test_not_r_colours(value):
    assert r_colour_hex(value) is None


# --- the option -------------------------------------------------------------------

def test_missing_or_empty_is_no_entry():
    assert browser_colors_spec({}) == {}
    assert browser_colors_spec({"browser_colors": {}}) == {}
    assert browser_colors_spec({"browser_colors": None}) == {}


@pytest.mark.parametrize("value", [[], "", False, 0, "red", ["H3K9me2"]])
def test_not_a_mapping_stops_the_run(value):
    with pytest.raises(ValueError, match="must map marks, data types"):
        browser_colors_spec({"browser_colors": value})


@pytest.mark.parametrize("key,match", [
    ("RNA_RAMPAGE", "now RAMPAGE"), ("RNA", "now RNAseq"),
])
def test_refused_keys(key, match):
    with pytest.raises(ValueError, match=match):
        browser_colors_spec({"browser_colors": {key: "red"}})


@pytest.mark.parametrize("entry", ["white", "#FFF", "ivory", {"line": "grey100", "fill": "white"},
                                   {"line": "white", "fill_below": "#ffffff80"},
                                   {"line": "lightyellow", "fill": "ivory"}])
def test_invisible_track_refused(entry):
    with pytest.raises(ValueError, match="white or nearly so"):
        browser_colors_spec({"browser_colors": {"H3K9me2": entry}})


def test_light_line_with_a_fill_or_white_annotation_fill_accepted():
    browser_colors_spec({"browser_colors": {"H3K9me2": {"line": "white", "fill": "red"},
                                            "genes": "white", "TEs": {"line": "white"}}})
    with pytest.raises(ValueError, match="white or nearly so"):
        browser_colors_spec({"browser_colors": {"TEs": {"line": "white", "fill": "ivory"}}})


@pytest.mark.parametrize("value,match", [
    (["white", "#fff"], "nearly so"), (["white", "ivory"], "nearly so"),
    (["white", "lightyellow"], "nearly so")])
def test_invisible_heatmap_list_refused(value, match):
    from config_validation import plot_theme_spec
    with pytest.raises(ValueError, match=match):
        plot_theme_spec({"plot_theme_overrides": {"heatmap_colors": {"ChIP": value}}})


def test_visibility_threshold():
    from config_validation import is_visible
    assert is_visible("#d8e219") and is_visible("navy") and is_visible("nonesuch")
    assert not is_visible("#fde725") and not is_visible("ivory")


def test_default_palette():
    from plot_colours import BROWSER_PALETTES
    spec = browser_colors_spec({"browser_colors": {"default": "tab10"}})
    assert spec == {"default": BROWSER_PALETTES["tab10"]}
    assert browser_colors_spec({"browser_colors": {"default": ["red", "#00f"]}}) == {
        "default": ["#ff0000", "#0000ff"]}
    pal = browser_track_palette(["a", "b", "c"], ["#000001", "#000002"])
    assert pal == {"a": "#000001", "b": "#000002", "c": "#000001"}
    for bad, match in (("nope", "unknown palette"), ([], "palette name"), (["nope"], "no colour R knows"),
                       ({"line": "red"}, "palette name"), (["navy", "ivory"], "nearly so")):
        with pytest.raises(ValueError, match=match):
            browser_colors_spec({"browser_colors": {"default": bad}})


def test_named_palette_skips_colours_too_light_and_says_so():
    from config_validation import palette_skipped
    from plot_colours import BROWSER_PALETTES
    cfg = {"browser_colors": {"default": "Set1"}}
    assert browser_colors_spec(cfg)["default"] == [c for c in BROWSER_PALETTES["Set1"] if c != "#ffff33"]
    assert palette_skipped(cfg) == ["#ffff33"]
    assert palette_skipped({"browser_colors": {"default": "Set2_Dark2"}}) == []
    assert palette_skipped({"browser_colors": {"default": ["navy"]}}) == []
    assert palette_skipped({}) == [] and palette_skipped({"browser_colors": None}) == []
    # The default palette has no colour too light.
    assert palette_skipped({"browser_colors": {"default": "Set2_Dark2"}}) == []


def test_snakefile_warns_about_skipped_palette_colours():
    text = (REPO / "workflow" / "Snakefile").read_text()
    assert "_skipped = palette_skipped(config)" in text
    assert "too light to see on white, so the marks skip them" in text


def test_palettes_file_matches_matplotlib_names():
    data = json.loads((REPO / "workflow" / "scripts" / "browser_palettes.json").read_text())["palettes"]
    assert data["Set2_Dark2"] == data["Set2"] + data["Dark2"]
    assert data["Set2_Dark2"] == BROWSER_TRACK_PALETTE


def test_data_type_entry_reaches_marks_without_their_own():
    spec = browser_colors_spec({"browser_colors": {
        "ChIP": "darkred", "H3K9me2": {"fill": "pink"}, "mC": "darkorange", "RNAseq": "navy",
        "RAMPAGE": "darkgreen"}})
    assert browser_entry(spec, "ChIP", "H3K27me3") == {"line": "#8b0000"}
    # A mark's entry replaces its type's whole: no line inherited.
    assert browser_entry(spec, "ChIP", "H3K9me2") == {"fill": "#ffc0cb"}
    assert browser_entry(spec, "mCHG", "mCHG") == {"line": "#ff8c00"}
    assert browser_entry(spec, "RNA", "RNAseq") == {"line": "#000080"}
    assert browser_entry(spec, "RAMPAGE", "RAMPAGE") == {"line": "#006400"}
    assert browser_entry({"RNA": {"line": "#000080"}}, "RAMPAGE", "RAMPAGE") == {}   # RNA isn't RAMPAGE
    assert browser_entry(spec, "ATAC", "ATAC") == {}


def test_one_colour_is_a_line_or_an_annotation_fill():
    spec = browser_colors_spec({"browser_colors": {
        "H3K9me2": "darkred", "genes": "grey80", "TEs": "#228B22"}})
    assert spec == {"H3K9me2": {"line": "#8b0000"}, "genes": {"fill": "#cccccc"},
                    "TEs": {"fill": "#228b22"}}


def test_mappings_resolve_each_field():
    spec = browser_colors_spec({"browser_colors": {
        "RNAseq": {"fill": "steelblue", "fill_below": "lightsteelblue"},
        "genes": {"line": "black", "fill": "white"}}})
    assert spec == {"RNAseq": {"fill": "#4682b4", "fill_below": "#b0c4de"},
                    "genes": {"line": "#000000", "fill": "#ffffff"}}


@pytest.mark.parametrize("value,match", [
    ({"H3K9me2": "notacolour"}, "no colour R knows"),
    ({"H3K9me2": {"line": "red", "colour": "blue"}}, "unknown field"),
    ({"genes": {"fill_below": "red"}}, "an annotation track takes line, fill"),
    ({"H3K9me2": None}, "quote a hex colour"),
    ({"H3K9me2": {"line": None}}, "quote a hex colour"),
    ({"H3K9me2": {}}, "must be a colour or a mapping"),
    ({"H3K9me2": ["red", "blue"]}, "must be a colour or a mapping"),
])
def test_bad_entries_stop_the_run(value, match):
    with pytest.raises(ValueError, match=match):
        browser_colors_spec({"browser_colors": value})


def test_unquoted_hex_in_yaml_is_named():
    # YAML reads '#...' as a comment: the entry comes back empty.
    config = yaml.safe_load("browser_colors:\n  H3K9me2: #1b9e77\n")
    with pytest.raises(ValueError, match="quote a hex colour"):
        browser_colors_spec(config)


def test_unmatched_keys():
    spec = {"H3K9me2": {}, "genes": {}, "TEs": {}, "atac": {}, "mCHH": {}, "ChIP": {}, "mC": {},
            "default": []}
    # A data type counts only when the run has a mark of it: mC here has none.
    assert unmatched_browser_colors(spec, {"H3K9me2", "ATAC", "mCG"}, {"ChIP", "ATAC"}) == [
        "browser_colors.atac", "browser_colors.mCHH", "browser_colors.mC"]


def test_alpha_counts_as_blended_with_white():
    from config_validation import is_visible
    assert not is_visible("#00000010")          # black at 6 %: near-white on the page
    assert is_visible("#000000cc") and is_visible("#000000")
    with pytest.raises(ValueError, match="white or nearly so"):
        browser_colors_spec({"browser_colors": {"H3K9me2": "#00000010"}})


def test_one_colour_default_says_it_is_a_colour():
    with pytest.raises(ValueError, match=r"'black' is a colour, not a palette.*\[black\]"):
        browser_colors_spec({"browser_colors": {"default": "black"}})


# --- the colours a track gets ---------------------------------------------------------

def _old_lighter(c, factor):
    """make_it_lighter of combined_analysis.smk before browser_colors."""
    r, g, b = int(c[1:3], 16) / 255, int(c[3:5], 16) / 255, int(c[5:7], 16) / 255
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    rr, gg, bb = colorsys.hls_to_rgb(h, min(0.9, l * factor), s)
    return f"#{int(rr*255+.5):02x}{int(gg*255+.5):02x}{int(bb*255+.5):02x}"


SET2 = ["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3"]


@pytest.mark.parametrize("colour", SET2)
def test_no_entry_draws_what_the_browser_drew(colour):
    assert track_colours({}, colour, False) == (
        colour, _old_lighter(colour, 1.1), _old_lighter(colour, 1.4))
    assert track_colours({}, colour, True) == (
        colour, _old_lighter(colour, 1.1), _old_lighter(colour, 1.1))


def test_palette_one_colour_per_mark():
    # Set2 first (what the browser always drew), then Dark2: 16 marks before
    # a colour repeats.
    assert BROWSER_TRACK_PALETTE[:8] == SET2
    assert len(set(BROWSER_TRACK_PALETTE)) == 16
    marks = [f"m{i}" for i in range(17)]
    pal = browser_track_palette(marks)
    assert len({pal[m] for m in marks[:16]}) == 16
    assert pal["m16"] == pal["m0"]


def test_light_colours_are_never_darkened():
    # A line lighter than the 0.9 cap keeps its lightness for the fills
    # instead of getting darker ones.
    for c in ("#ffffe0", "#ffffff", "#f0f8ff"):
        assert lighter(c, 1.1) == c and lighter(c, 1.4) == c
    # Below the cap, as before.
    assert lighter("#b3b3b3", 1.4) == _old_lighter("#b3b3b3", 1.4)


def test_fields_left_out_are_derived():
    line = "#8b0000"
    assert track_colours({"line": line}, "#66c2a5", False) == (
        line, lighter(line, 1.1), lighter(line, 1.4))
    # A fill given and no fill_below: the fill on both sides.
    assert track_colours({"fill": "#4682b4"}, "#66c2a5", False) == (
        "#66c2a5", "#4682b4", "#4682b4")
    assert track_colours({"fill_below": "#b0c4de"}, "#66c2a5", True) == (
        "#66c2a5", lighter("#66c2a5", 1.1), "#b0c4de")


def test_lighter_keeps_the_alpha():
    assert lighter("#8b000080", 1.4) == lighter("#8b0000", 1.4) + "80"


def test_annotation_defaults_and_entries():
    assert annotation_colours({}) == {"genes": {"line": "black", "fill": "grey60"},
                                      "TEs": {"line": "darkgray", "fill": "lightgreen"}}
    got = annotation_colours({"TEs": {"fill": "#228b22"}, "genes": {"line": "#ffffff"}})
    assert got == {"genes": {"line": "#ffffff", "fill": "grey60"},
                   "TEs": {"line": "darkgray", "fill": "#228b22"}}


# --- the browser display ---------------------------------------------------------------

def _browser_rows(spec, env):
    import test_plot_labels as tpl
    ns, genome = tpl._builders("test_samples_colcen.tsv", False)
    ns["BROWSER_COLORS"] = spec
    text = ns["define_key_for_plots"](SimpleNamespace(ref_genome=genome, env=env), "browser_display")
    return [line.split("\t") for line in text.split("\n")]


def _by_mark(rows):
    by_mark = {}
    for key, _label, _back, line, fill, below, *_ in rows:
        mark = re.sub(r"_(plus|minus)$", "", key.rsplit("__", 1)[1])
        by_mark.setdefault(mark, set()).add((line, fill, below))
    return by_mark


def test_display_without_entries_is_unchanged():
    # Back colour (column 3) stays the sample colour; line and fills are the
    # mark's palette colour and its shades, one line colour per mark.
    by_mark = _by_mark(_browser_rows({}, "all"))
    lines = []
    for colours in by_mark.values():
        assert len(colours) == 1
        line, fill, below = next(iter(colours))
        assert fill == _old_lighter(line, 1.1)
        lines.append(line)
    assert len(set(lines)) == len(lines)


def test_a_mark_keeps_its_colour_in_every_browser():
    # Colours are assigned over the genome's marks, not each plot's, so the
    # mC contexts are drawn alike in the mC and the all browsers.
    every = _by_mark(_browser_rows({}, "all"))
    for env in ("most", "mC"):
        for mark, colours in _by_mark(_browser_rows({}, env)).items():
            assert colours == every[mark], (env, mark)


def test_display_takes_the_entries():
    base = _browser_rows({}, "most")
    marks = sorted(_by_mark(base))
    chip = next(m for m in marks if m.startswith("H3"))
    spec = browser_colors_spec({"browser_colors": {
        chip: "darkred", "ATAC": {"fill": "steelblue"}}})
    rows = _browser_rows(spec, "most")
    assert [r[:3] for r in rows] == [r[:3] for r in base]   # keys, labels, backgrounds
    got, before = _by_mark(rows), _by_mark(base)
    assert got[chip] == {("#8b0000", lighter("#8b0000", 1.1), lighter("#8b0000", 1.4))}
    (atac_line, _, _), = before["ATAC"]
    assert got["ATAC"] == {(atac_line, "#4682b4", "#4682b4")}
    # Every other mark as before.
    for m in marks:
        if m not in (chip, "ATAC"):
            assert got[m] == before[m], m
    # A ChIP entry reaches every ChIP mark but the one with its own.
    spec = browser_colors_spec({"browser_colors": {"ChIP": "navy", chip: "darkred"}})
    got = _by_mark(_browser_rows(spec, "most"))
    for m in marks:
        if m == chip:
            assert got[m] == {("#8b0000", lighter("#8b0000", 1.1), lighter("#8b0000", 1.4))}
        elif not m.startswith(("ATAC", "RNA", "RAMPAGE", "sRNA")):
            assert got[m] == {("#000080", lighter("#000080", 1.1), lighter("#000080", 1.4))}, m


# --- the rule and the R script ------------------------------------------------------------

def _rule(name):
    text = SMK.read_text()
    start = text.index(f"rule {name}:")
    nxt = re.search(r"^(?:rule|checkpoint) ", text[start + 1:], re.M)
    return text[start:start + 1 + nxt.start()] if nxt else text[start:]


def test_rule_passes_the_annotation_colours_last():
    block = _rule("make_single_loci_browser_plot")
    assert "annotation_colours = " in block
    assert '"{input.extras}" {params.annotation_colours}\n' in block
    # Only the browser rule takes them: a change redraws browsers only.
    assert SMK.read_text().count("BROWSER_ANNOTATION_COLOURS") == 2
    assert SMK.read_text().count("BROWSER_COLORS") == 3   # annotation, track colours, palette


def test_r_script_reads_arguments_9_to_12():
    text = R_SCRIPT.read_text()
    for i, default in ((9, "black"), (10, "grey60"), (11, "darkgray"), (12, "lightgreen")):
        assert f'colour_arg({i}, "{default}")' in text
    assert "col=geneline, fill=genefill" in text
    assert "col = teline, fill = tefill" in text


# --- --browser-colors -----------------------------------------------------------------------

def _parse(*argv):
    p = argparse.ArgumentParser()
    epicc.add_plot_options(p)
    return p.parse_args(list(argv))


def test_flag_parses_colours_and_fields():
    got = epicc._parse_browser_colors(
        "H3K9me2=darkred, RNAseq=:lightblue,mCG=#000000:#ffffff:#eeeeee,genes=black:grey80,TEs=forestgreen")
    assert got == {"H3K9me2": {"line": "darkred"}, "RNAseq": {"fill": "lightblue"},
                   "mCG": {"line": "#000000", "fill": "#ffffff", "fill_below": "#eeeeee"},
                   "genes": {"line": "black", "fill": "grey80"}, "TEs": {"fill": "forestgreen"}}
    # Every value parses as an option entry.
    browser_colors_spec({"browser_colors": got})


@pytest.mark.parametrize("bad", ["H3K9me2", "=red", "H3K9me2=", "RNA=::", "RNA=a:b:c:d",
                                 "genes=a:b:c", ","])
def test_flag_refuses_malformed_values(bad):
    with pytest.raises(argparse.ArgumentTypeError):
        epicc._parse_browser_colors(bad)


def test_flag_spellings_and_default():
    assert _parse().browser_colors is None
    assert _parse("--browser-colours", "ATAC=red").browser_colors == {"ATAC": {"line": "red"}}
    # default= is the palette: a name, or colours joined by ':'.
    assert _parse("--browser-colors", "default=tab10").browser_colors == {"default": "tab10"}
    assert _parse("--browser-colors", "default=red:navy").browser_colors == {"default": ["red", "navy"]}


def test_flag_merges_field_by_field(tmp_path, monkeypatch):
    opts = tmp_path / "opts.yaml"
    opts.write_text(yaml.safe_dump({"browser_colors": {
        "ATAC": "red", "RNAseq": "blue", "TEs": "forestgreen",
        "H3K9me2": {"line": "black", "fill": "grey70"}}}))
    monkeypatch.chdir(tmp_path)
    args = _parse("--browser-colors", "RNAseq=:lightblue,TEs=white:,H3K9me2=darkred,genes=grey80")
    args.options = str(opts)
    args.te_file = None
    merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
    # The options file's fields stay unless the flag names them; a one-colour
    # entry is its main field (a line; genes and TEs: a fill).
    assert merged["browser_colors"] == {
        "ATAC": {"line": "red"}, "RNAseq": {"line": "blue", "fill": "lightblue"},
        "TEs": {"line": "white", "fill": "forestgreen"},
        "H3K9me2": {"line": "darkred", "fill": "grey70"}, "genes": {"fill": "grey80"}}
    browser_colors_spec(merged)


def test_flag_default_palette_kept_whole(tmp_path, monkeypatch):
    opts = tmp_path / "opts.yaml"
    opts.write_text(yaml.safe_dump({"browser_colors": {"default": "Set1", "ATAC": "red"}}))
    monkeypatch.chdir(tmp_path)
    args = _parse("--browser-colors", "default=tab10,genes=grey80")
    args.options = str(opts)
    args.te_file = None
    merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
    assert merged["browser_colors"] == {"default": "tab10", "ATAC": {"line": "red"},
                                        "genes": {"fill": "grey80"}}
    browser_colors_spec(merged)


# --- the builder ------------------------------------------------------------------------------

def test_builder_embeds_the_r_colour_table():
    text = BUILDER.read_text()
    body = text[text.index("function rColorTable() {"):]
    body = body[body.index("return ") + len("return "):body.index("};") + 1]
    table = json.loads(body)
    shipped = json.loads((REPO / "workflow" / "scripts" / "r_colors.json").read_text())["colors"]
    assert table == shipped


# --- the colours reach the Gviz tracks ----------------------------------------------------

from test_browser_extra_tracks_render import RSCRIPT  # noqa: E402


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with Gviz")
@pytest.mark.parametrize("annotation", [[], ["#111111", "#222222", "#333333", "#444444"]])
def test_colours_reach_the_tracks(tmp_path, annotation):
    """Draw a locus and record, from the track list handed to plotTracks, the
    colours of the data, genes and TEs tracks: the display table's for the
    data track, arguments 9-12 (or the defaults) for genes and TEs."""
    probe = tmp_path / "probe.R"
    probe.write_text(f"""
suppressMessages(library(rtracklayer))
gr <- GenomicRanges::GRanges("Chr1", IRanges::IRanges(seq(1000, 9950, by = 50), width = 50), score = 1)
GenomeInfoDb::seqlengths(gr) <- c(Chr1 = 20000)
export.bw(gr, "{tmp_path}/s.bw")
orig <- Gviz::plotTracks
assignInNamespace("plotTracks", function(trackList, ...) {{
  pick <- function(n) Filter(function(t) names(t) == n, trackList)[[1]]
  d <- pick("WT"); g <- pick("Genes"); te <- pick("TEs")
  writeLines(c(displayPars(d, "col"), displayPars(d, "fill.mountain"),
               displayPars(g, "col"), displayPars(g, "fill"),
               displayPars(te, "col"), displayPars(te, "fill")), "{tmp_path}/probe.txt")
  orig(trackList, ...)
}}, ns = "Gviz")
plotTracks <- get("plotTracks", envir = asNamespace("Gviz"))
""")
    (tmp_path / "tracks.txt").write_text(
        "Name\tPath\tBackcolor\tTrackcolor\tFillcolorplus\tFillcolorminus\tYmin\tYmax\n"
        f"WT\t{tmp_path}/s.bw\tblue\t#8b0000\t#aa0000\t#cc0000\t0\t2\n")
    (tmp_path / "tes.bed").write_text("Chr1\t4000\t6000\tTE1\t0\t+\n")
    (tmp_path / "genes.gff").write_text(
        "##gff-version 3\n"
        "Chr1\tt\tgene\t2000\t3000\t.\t+\t.\tID=g1\n"
        "Chr1\tt\tmRNA\t2000\t3000\t.\t+\t.\tID=t1;Parent=g1\n"
        "Chr1\tt\texon\t2000\t3000\t.\t+\t.\tParent=t1\n"
        "Chr1\tt\tCDS\t2000\t3000\t.\t+\t0\tParent=t1\n")
    (tmp_path / "extras.txt").write_text("Label\tColor\tPath\n")
    for f in ("hs.txt", "hw.txt"):
        (tmp_path / f).write_text("")
    args = [f"{tmp_path}/tracks.txt", f"{tmp_path}/genes.gff", f"{tmp_path}/tes.bed", "t",
            f"{tmp_path}/out.pdf", f"{tmp_path}/hs.txt", f"{tmp_path}/hw.txt",
            f"{tmp_path}/extras.txt"] + annotation
    runner = tmp_path / "run.R"
    runner.write_text(
        f'source("{probe}")\n'
        "commandArgs <- function(trailingOnly = FALSE) c("
        + ", ".join(f'"{a}"' for a in args) + ")\n"
        f'source("{R_SCRIPT}")\n')
    proc = subprocess.run([RSCRIPT, str(runner)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    got = (tmp_path / "probe.txt").read_text().split()
    expected_annotation = annotation or ["black", "grey60", "darkgray", "lightgreen"]
    # fill.mountain is c(below, above).
    assert got == ["#8b0000", "#cc0000", "#aa0000"] + expected_annotation
