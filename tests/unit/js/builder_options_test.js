// Behavioral tests for the builder's option helpers: trimming entries, heatmap
// and browser colors, sRNA sizes, DEG options, JASPAR and release pins, heatmap
// targets, and what an imported options file is refused for. The helpers are
// pure, so they are extracted from the shipped HTML and run without a DOM.
//
// Run via tests/unit/test_builder_options.py, or directly:
//   node tests/unit/js/builder_options_test.js
// Exits non-zero on failure.

const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const BUILDER = process.env.EPICC_BUILDER_HTML ||
  path.join(__dirname, "..", "..", "..", "tools", "epicc-builder.html");
const src = fs.readFileSync(BUILDER, "utf8");

function extract(name) {
  const m = src.match(new RegExp("^function " + name + "\\([\\s\\S]*?^}", "m"));
  if (!m) throw new Error("could not extract " + name + " from " + BUILDER);
  return m[0];
}

const ctx = {};
vm.createContext(ctx);
["trimmingKeys", "trimmingAssays", "trimmingToConfig", "trimmingFromConfig", "blockKeys", "optionBlocks", "isDottedOption", "formOptionPaths", "optionFields", "unshownDefaults", "isMapping", "getOption", "heatmapColormapNames", "heatmapThemeTypes",
 "parseHeatmapColorSpec", "heatmapColorsToConfig", "heatmapColorsFromConfig",
 "heatmapColorMarks", "srnaMinSizeFrom", "srnaSizeBounds", "srnaTrackSizesError", "srnaHeatmapSizes", "srnaHeatmapSizesError", "heatmapSrnaSizeMarks", "heatmapShownTypes", "heatmapMarkType", "heatmapMarkName", "structuralRnaClasses", "degToConfig", "degFromConfig", "matrixKindsFromConfig", "matrixKindsToConfig",
 "rnaDedupFromConfig", "refusedOptionsInConfig", "unknownOptionsInConfig", "unknownMessage", "isOptionBlock", "isKnownWithoutField", "jasparGroups", "jasparChoice", "jasparToConfig", "jasparCustomError",
 "flagFromConfig", "upsetIntersectionsError", "releasePinFromConfig", "releasePinToConfig",
 "targetFilesFromConfig", "targetFilesToConfig", "targetLabelsToConfig", "targetLabelsError",
 "targetLabelsWithCommas", "targetGroupLabel",
 "rColorTable", "rColorHex", "browserColorFields", "browserColorsToConfig",
 "browserColorsFromConfig", "browserColorMarks", "browserKeyError", "heatmapColormapStops", "heatmapTopColor",
 "heatmapSpecColors", "colorLuminance", "lighterColor", "browserTrackColors", "heatmapEffectiveSpec",
 "heatmapToBrowserColors", "browserToHeatmapColors", "browserMarkType", "browserPaletteSkipped", "browserPaletteError",
 "clearTypeMarks", "isVisibleColor", "browserPalettes", "browserPaletteColors",
 "browserPaletteFromConfig"].forEach((n) => vm.runInContext(extract(n), ctx));
const H = (name) => ctx[name];
// BROWSER_DATA_TYPES and VISIBLE_LUMINANCE are top-level vars of the builder.
vm.runInContext(src.match(/var BROWSER_DATA_TYPES = [^\n]*\n/)[0]
  + src.match(/var VISIBLE_LUMINANCE = [^\n]*\n/)[0], ctx);

let failures = 0;
function test(name, fn) {
  try { fn(); console.log("ok   " + name); }
  catch (e) { failures++; console.log("FAIL " + name + "\n     " + e.message); }
}
const plain = (x) => JSON.parse(JSON.stringify(x));

function baseState() {
  const st = {};
  for (const k of ["quality_threshold", "min_read_length", "trim_front"]) {
    for (const e of ["ChIP", "RNA", "mC", "sRNA", "ATAC"]) st[k + "_" + e] = 10;
    st[k + "_CUT_RUN"] = ""; st[k + "_CUT_TAG"] = "";
  }
  for (const k of ["adapter1", "adapter2"]) {
    for (const e of ["ChIP", "RNA", "mC", "sRNA", "ATAC"]) st[k + "_" + e] = "auto";
    st[k + "_CUT_RUN"] = ""; st[k + "_CUT_TAG"] = "";
  }
  return st;
}

// --- trimming -----------------------------------------------------------------

test("blank CUT&x fields export no entry", () => {
  const out = plain(H("trimmingToConfig")(baseState()));
  for (const k of Object.keys(out)) {
    assert.deepStrictEqual(Object.keys(out[k]), ["ChIP", "RNA", "mC", "sRNA", "ATAC"], k);
  }
});

test("a cleared field exports no entry, so takes EPICC's default", () => {
  const st = baseState();
  st.adapter1_RNA = " ";
  st.quality_threshold_ATAC = "";
  ["ChIP", "RNA", "mC", "sRNA", "ATAC"].forEach((a) => { st["trim_front_" + a] = ""; });
  const out = plain(H("trimmingToConfig")(st));
  assert.deepStrictEqual(Object.keys(out.adapter1), ["ChIP", "mC", "sRNA", "ATAC"]);
  assert.deepStrictEqual(Object.keys(out.quality_threshold), ["ChIP", "RNA", "mC", "sRNA"]);
  assert.ok(!("trim_front" in out));
});

test("CUT&Tag entries export typed: numbers as numbers", () => {
  const st = baseState();
  st.adapter1_CUT_TAG = " CTGTCTCTTATACACATCT ";
  st.min_read_length_CUT_TAG = "25";
  st.trim_front_CUT_RUN = "0";
  const out = plain(H("trimmingToConfig")(st));
  assert.strictEqual(out.adapter1.CUT_TAG, "CTGTCTCTTATACACATCT");
  assert.strictEqual(out.min_read_length.CUT_TAG, 25);
  assert.strictEqual(out.trim_front.CUT_RUN, 0);   // "0" is a value, not blank
  assert.ok(!("CUT_RUN" in out.adapter1));
});

test("import fills CUT&x and other assay fields, round-trips", () => {
  const cfg = {
    adapter1: { ChIP: "auto", RNA: "auto", mC: "auto", sRNA: "X", ATAC: "Y",
                CUT_TAG: "CTGTCTCTTATACACATCT", PBAT: "PPP" },
    trim_front: { ChIP: 0, RNA: 0, mC: 9, sRNA: 0, ATAC: 0, CUT_RUN: 3 },
    quality_threshold: { ChIP: 20, RNA: 10, mC: 10, sRNA: 10, ATAC: 10 },
  };
  const st = baseState();
  st.adapter2_CUT_RUN = "stale";               // cleared by an import
  H("trimmingFromConfig")(cfg, st);
  assert.strictEqual(st.adapter1_CUT_TAG, "CTGTCTCTTATACACATCT");
  assert.strictEqual(st.trim_front_CUT_RUN, "3");
  assert.strictEqual(st.adapter2_CUT_RUN, "");
  assert.strictEqual(st.quality_threshold_ChIP, 20);
  assert.strictEqual(st.adapter1_PBAT, "PPP");
  const out = plain(H("trimmingToConfig")(st));
  assert.deepStrictEqual(out.adapter1, cfg.adapter1);
  assert.deepStrictEqual(out.trim_front, cfg.trim_front);
});

// --- heatmap colors ----------------------------------------------------------

const names = H("heatmapColormapNames")();

test("color-map names match plot_colormaps.json", () => {
  const json = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "plot_colormaps.json"), "utf8"));
  assert.deepStrictEqual(Array.from(names).sort(), Object.keys(json.maps).sort());
});

test("specs: names, reversed names, color lists, blanks", () => {
  const p = (x) => plain(H("parseHeatmapColorSpec")(x, names));
  assert.deepStrictEqual(p("viridis"), { value: "viridis", error: null });
  assert.deepStrictEqual(p(" RdBu_r "), { value: "RdBu_r", error: null });
  assert.deepStrictEqual(p("white: darkgreen"), { value: ["white", "darkgreen"], error: null });
  assert.deepStrictEqual(p("#ffffff:#b2182b:#000"), { value: ["#ffffff", "#b2182b", "#000"], error: null });
  assert.deepStrictEqual(p("   "), { value: null, error: null });
});

test("specs: bad entries say why", () => {
  const p = (x) => H("parseHeatmapColorSpec")(x, names);
  assert.match(p("virdis").error, /not a known color map/);
  assert.match(p("white:").error, /two or more colors/);
  assert.match(p("red::blue").error, /two or more colors/);
});

test("export map drops blanks and reports errors; import joins lists", () => {
  const r = H("heatmapColorsToConfig")({ RNAseq: "white:darkgreen", H3K9me2: "Reds", ATAC: "", mC: "nope" }, names);
  assert.deepStrictEqual(plain(r.map), { RNAseq: ["white", "darkgreen"], H3K9me2: "Reds" });
  assert.deepStrictEqual(Object.keys(r.errors), ["mC"]);
  assert.deepStrictEqual(plain(H("heatmapColorsFromConfig")(r.map)),
    { RNAseq: "white:darkgreen", H3K9me2: "Reds" });
  assert.deepStrictEqual(plain(H("heatmapColorsFromConfig")(undefined)), {});
});

test("theme types match THEME_TYPES in config_validation.py", () => {
  const py = fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "config_validation.py"), "utf8");
  const m = py.match(/THEME_TYPES = \(([\s\S]*?)\)/);
  const types = m[1].match(/"([^"]+)"/g).map((x) => x.slice(1, -1));
  assert.deepStrictEqual(plain(H("heatmapThemeTypes")().map((t) => t[0])), types);
});

test("marks: peak-called pulldowns, RNA assays; not controls or commented rows", () => {
  const rows = [
    { Assay: "ChIP", IP_target: "Input", Control: "" },
    { Assay: "ChIP", IP_target: "H3K9me2", Control: "WT_ChIP_Input_rep1" },
    { Assay: "CUT_TAG", IP_target: "H3K27me3", Control: "WT_CT_IgG_rep1" },
    { Assay: "CUT_RUN", IP_target: "H3K9me2", Control: "x" },
    { Assay: "ChIP", IP_target: "H3K4me3", Control: "x", _commented: true },
    { Assay: "ChIP", IP_target: "Example", Control: "x", _example: true },
    { Assay: "RAMPAGE" }, { Assay: "RNAseq" }, { Assay: "sRNA" }, { Assay: "WGBS" },
  ];
  assert.deepStrictEqual(plain(H("heatmapColorMarks")(rows)),
    ["H3K9me2", "H3K27me3", "RAMPAGE", "RNAseq"]);
  assert.deepStrictEqual(plain(H("heatmapColorMarks")([{ Assay: "ATAC" }])), []);
});

test("sRNA size marks: the valid Heatmap sizes entries, as the export writes them", () => {
  const f = (x) => plain(H("heatmapSrnaSizeMarks")(x, 15, 30));
  assert.deepStrictEqual(f("21, 22, 24"), ["sRNA_21nt", "sRNA_22nt", "sRNA_24nt"]);
  assert.deepStrictEqual(f("24,21, 24"), ["sRNA_24nt", "sRNA_21nt"]);
  assert.deepStrictEqual(f("21, x, 14, 31, -22, 0,"), ["sRNA_21nt"]);
  assert.deepStrictEqual(f("15, 30"), ["sRNA_15nt", "sRNA_30nt"]);
  assert.deepStrictEqual(f([21, 24]), ["sRNA_21nt", "sRNA_24nt"]);
  assert.deepStrictEqual(f(""), []);
  assert.deepStrictEqual(f(undefined), []);
});

test("sRNA heatmap sizes: whole numbers within the track sizes, once each", () => {
  const p = (x, lo, hi) => plain(H("srnaHeatmapSizes")(x, lo, hi));
  assert.deepStrictEqual(p("21, 22, 24", 21, 24),
    { sizes: [21, 22, 24], bad: [], outside: [], twice: [] });
  assert.deepStrictEqual(p("21, 20, 25, 21nt, 22.5, -22, , 0", 21, 24),
    { sizes: [21], bad: ["21nt", "22.5", "-22", "0"], outside: [20, 25], twice: [] });
  assert.deepStrictEqual(p("21, 22, 021, 22, 21", 21, 24),
    { sizes: [21, 22], bad: [], outside: [], twice: [21, 22] });
  assert.deepStrictEqual(p("21", NaN, 24), { sizes: [], bad: [], outside: [21], twice: [] });
  const e = H("srnaHeatmapSizesError");
  assert.strictEqual(e("21, 22, 24", 21, 24), "");
  assert.strictEqual(e("", 21, 24), "");
  assert.strictEqual(e("22", 21, 24), "");   // a single size
  assert.match(e("21, x", 21, 24), /must be positive whole numbers: x$/);
  assert.match(e("21, 22, 21", 21, 24), /21 nt is listed twice; each size is one heatmap column/);
  assert.match(e("26, 21, 19", 21, 24), /19, 26 nt are outside the track sizes \(21\.\.24\)/);
  assert.match(e("26", 21, 24), /26 nt is outside/);
});

test("sRNA smallest read: the min read length, 1 when unset or trimmed", () => {
  const f = H("srnaMinSizeFrom");
  assert.strictEqual(f(15), 15);
  assert.strictEqual(f("18"), 18);
  assert.strictEqual(f(18, true), 1);
  for (const x of [0, "", null, undefined, "x", -3]) assert.strictEqual(f(x), 1, String(x));
});

test("sRNA track sizes: min at least the min read length, max at least min", () => {
  const b = (st) => plain(H("srnaSizeBounds")(st));
  const e = (st) => H("srnaTrackSizesError")(H("srnaSizeBounds")(st));
  const st = { min_read_length_sRNA: 15, srna_min_size: 21, srna_max_size: 24, trimmed_fastqs: false };
  assert.deepStrictEqual(b(st), { read: 15, min: 21, max: 24 });
  assert.strictEqual(e(st), "");
  assert.match(e({ ...st, srna_min_size: 12 }), /at least the min read length \(15 nt\)/);
  assert.strictEqual(e({ ...st, srna_min_size: 12, trimmed_fastqs: true }), "");
  assert.match(e({ ...st, srna_min_size: 0, trimmed_fastqs: true }), /\(1 nt, the reads coming trimmed\)/);
  assert.match(e({ ...st, srna_max_size: 20 }), /Max track size must be at least the min/);
  assert.strictEqual(e({ ...st, srna_min_size: 15, srna_max_size: 15 }), "");
  // Not whole numbers: refused, as the pipeline refuses them (_whole).
  assert.match(e({ ...st, srna_min_size: 21.5 }), /Min track size must be a whole number/);
  assert.match(e({ ...st, srna_max_size: 24.5 }), /Max track size must be a whole number/);
  assert.match(e({ ...st, srna_max_size: "" }), /Max track size must be a whole number/);
  assert.deepStrictEqual(b({ ...st, srna_min_size: "21" }), { read: 15, min: 21, max: 24 });
});

test("shown types: the mC contexts analyzed, every other type", () => {
  const types = H("heatmapThemeTypes")();
  const keys = (c) => plain(H("heatmapShownTypes")(types, c)).map((t) => t[0]);
  const all = plain(types).map((t) => t[0]);
  assert.deepStrictEqual(keys(["CG", "CHG", "CHH"]), all);
  assert.deepStrictEqual(keys(["CG"]), all.filter((k) => k !== "mCHG" && k !== "mCHH"));
  assert.deepStrictEqual(keys([]), all.filter((k) => !/^mC(G|HG|HH)$/.test(k)));
  assert.ok(keys([]).includes("mC"));
});

test("RAMPAGE is a type of its own, seismic by default", () => {
  const types = plain(H("heatmapThemeTypes")());
  assert.deepStrictEqual(types.find((t) => t[0] === "RAMPAGE"), ["RAMPAGE", "seismic"]);
});

test("theme defaults match plot_theme.R", () => {
  const r = fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "plot_theme.R"), "utf8");
  const block = r.match(/heatmap_colors = list\(([\s\S]*?)\n  \)/)[1];
  const want = {};
  for (const m of block.matchAll(/^\s*(\w+) = ("?)([.\w]+)\2,?$/gm)) {
    want[m[1]] = m[3].replace(".EPICC_SEISMIC", "seismic").replace(".EPICC_ORANGES", "Oranges");
  }
  const got = {};
  for (const t of H("heatmapThemeTypes")()) if (!t[1].startsWith("as ")) got[t[0]] = t[1];
  assert.deepStrictEqual(got, want);
});

test("a mark's data type: RNA-seq, RAMPAGE, sRNA sizes, else a ChIP mark", () => {
  const f = H("heatmapMarkType");
  assert.strictEqual(f("RNAseq"), "RNAseq");
  assert.strictEqual(f("RAMPAGE"), "RAMPAGE");
  assert.strictEqual(f("sRNA_23nt"), "sRNA");
  assert.strictEqual(f("H3K27me3"), "ChIP");
  assert.strictEqual(f("sRNA_nt"), "ChIP");     // not a size: an IP_target name
  const types = H("heatmapThemeTypes")().map((t) => t[0]);
  for (const m of ["RNAseq", "RAMPAGE", "sRNA_24nt", "H3K9me2"]) assert.ok(types.includes(f(m)), m);
});

test("typed mark names: trimmed, no spaces or --heatmap-colors separators", () => {
  const f = H("heatmapMarkName");
  assert.strictEqual(f("  H3K4me3 "), "H3K4me3");
  assert.strictEqual(f("sRNA_23nt"), "sRNA_23nt");
  for (const bad of ["", "   ", "H3 K4", "a:b", "a,b", "a=b", null, undefined]) {
    assert.strictEqual(f(bad), null, String(bad));
  }
});

// --- structural RNA classes -----------------------------------------------------

test("structural RNA classes match KNOWN_CLASSES in rfam_classes.py", () => {
  const py = fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "rfam_classes.py"), "utf8");
  const m = py.match(/KNOWN_CLASSES = frozenset\(\{([\s\S]*?)\}\)/);
  const known = m[1].match(/"([^"]+)"/g).map((x) => x.slice(1, -1)).sort();
  assert.deepStrictEqual(plain(H("structuralRnaClasses")().map((c) => c[0]).sort()), known);
});

// --- DEG options -----------------------------------------------------------------

test("deg_options always exported; srna_deg_options only what is set", () => {
  const st = { deg_test: "qlf", deg_fdr: 0.05, deg_min_log2fc: 1, deg_prior_count: 2,
               srna_deg_test: "", srna_deg_fdr: "", srna_deg_min_log2fc: "", srna_deg_prior_count: "" };
  let out = plain(H("degToConfig")(st));
  assert.deepStrictEqual(out, { deg_options: { test: "qlf", fdr: 0.05, min_log2fc: 1, prior_count: 2 },
                                srna_deg_options: { normalization: "tmm" } });
  st.srna_deg_test = "exact"; st.srna_deg_min_log2fc = "2";
  out = plain(H("degToConfig")(st));
  assert.deepStrictEqual(out.srna_deg_options, { test: "exact", min_log2fc: 2, normalization: "tmm" });
});

test("DEG import fills both blocks and clears unset sRNA fields", () => {
  const st = { srna_deg_fdr: "0.2" };
  H("degFromConfig")({ deg_options: { test: "treat", fdr: 0.1 }, srna_deg_options: { test: "exact" } }, st);
  assert.strictEqual(st.deg_test, "treat");
  assert.strictEqual(st.deg_fdr, 0.1);
  assert.strictEqual(st.srna_deg_test, "exact");
  assert.strictEqual(st.srna_deg_fdr, "");
  const back = plain(H("degToConfig")(Object.assign({ deg_min_log2fc: 1, deg_prior_count: 2 }, st)));
  assert.deepStrictEqual(back.srna_deg_options, { test: "exact", normalization: "tmm" });
  H("degFromConfig")({ srna_deg_options: { normalization: "mapped_reads" } }, st);
  assert.deepStrictEqual(plain(H("degToConfig")(st)).srna_deg_options, { normalization: "mapped_reads" });
});

// --- heatmaps / profiles drawn ------------------------------------------------------

test("matrix kinds: missing = all, [] = none, pipeline order", () => {
  const from = H("matrixKindsFromConfig"), to = H("matrixKindsToConfig");
  assert.deepStrictEqual(plain(from(undefined)), ["regions", "tss", "tes"]);
  assert.deepStrictEqual(plain(from(null)), ["regions", "tss", "tes"]);
  assert.deepStrictEqual(plain(from([])), []);
  assert.deepStrictEqual(plain(from(["tes", "regions", "genes"])), ["regions", "tes"]);
  assert.deepStrictEqual(plain(to(["tes", "tss"])), ["tss", "tes"]);
  assert.deepStrictEqual(plain(to([])), []);
});

test("rna_deduplicate: none, pe or all; any other value is refused", () => {
  const f = H("rnaDedupFromConfig");
  assert.strictEqual(f("all"), "all");
  assert.strictEqual(f("pe"), "pe");
  assert.strictEqual(f("none"), "none");
  assert.strictEqual(f(null), "none");
  for (const bad of [true, false, "bogus"]) assert.strictEqual(f(bad), null, String(bad));
});

test("unknown options are named by their full path", () => {
  const f = H("unknownOptionsInConfig"), message = H("unknownMessage");
  assert.deepStrictEqual(plain(f({
    deg_options: { test: "treat", fdr_cutoff: 0.01 }, plot_order: { groupby: "mark" },
    structural_rna_classes: { filter: [], remove: [] }, dmr_thresholds: { min_diff: { CG: 0.4, CAG: 0.2 } },
    browser_colors: { default: "tab10", H3: { line: "red", width: 2 }, genes: { fill_below: "red" }, TEs: "blue" },
    trim_front: { mC: 9, PBAT: 3, WGSB: 10 }, genomes: { G: { fasta: "a.fa", alt_te_file: "t.bed" } },
    bt2_mapping_strategy: { mine: { map_pe: "x", filter: "-q 10" } }, "heatmaps.tss.before": 5,
    resources: { a: { threads: 1 }, b: { threads: 2 } }, plot_ranges: { heatmap: { mCG: "0:80" } },
  })), [
    "deg_options.fdr_cutoff", "plot_order.groupby", "structural_rna_classes.remove",
    "dmr_thresholds.min_diff.CAG", "browser_colors.H3.width", "browser_colors.genes.fill_below",
    "trim_front.WGSB", "genomes.G.fasta", "bt2_mapping_strategy.mine.filter",
    "heatmaps.tss.before (one key per line, nested, not joined by dots)", "resources",
  ]);
  assert.deepStrictEqual(plain(f({
    deg_options: null, dmr_thresholds: { min_diff: "auto" }, plot_heatmaps: ["tss"],
    plot_order: { group_by: "sample", samples: { tissue: ["leaf"] }, marks: "sheet" },
    plot_theme_overrides: { heatmap_colors: { H3K9me2: "Reds" }, heatmap_interpolation: { ChIP: "nearest" } },
  })), []);
  assert.strictEqual(message("option", ["a", "b.c"]), "Unknown options encountered and dropped: a, b.c");
  assert.strictEqual(message("column", ["Batch"]), "Unknown column encountered and dropped: Batch");
  assert.ok(message("option", Array.from({ length: 45 }, (_, i) => "o" + i)).endsWith("o28, o29 and 15 more"));
});

test("values the pipeline refuses are named on import, not imported", () => {
  const f = H("refusedOptionsInConfig");
  assert.deepStrictEqual(plain(f({ rna_deduplicate: "pe", genomes: { ColCEN: { fasta_file: "a.fa" } } })), []);
  assert.deepStrictEqual(plain(f({ plot_ranges: { heatmap: { mCG: "0:80" } } })), [
    "plot_ranges: refused in an options file; use epicc output --heatmap-plot-range, "
      + "--profile-plot-range or --browser-plot-range",
  ]);
  assert.deepStrictEqual(plain(f({ methylation_contexts: ["CG", "CAG"], plot_profiles: ["body"] })), [
    "methylation_contexts, CAG: not one of CG, CHG, CHH, which the pipeline refuses",
    "plot_profiles, body: not one of regions, tss, tes, which the pipeline refuses",
  ]);
  assert.deepStrictEqual(plain(f({
    deg_options: null, dmr_thresholds: { min_diff: "auto" }, plot_heatmaps: ["tss"],
    plot_order: { group_by: "sample", samples: { tissue: ["leaf"] }, marks: "sheet" },
  })), []);
  // one number for the three contexts is fine; blocks and lists of another kind are not
  assert.deepStrictEqual(plain(f({ dmr_thresholds: { min_diff: 0.2, valley: 0.5, maxseg: -1 } })), []);
  const at = plain(f({
    srna_deg_options: 5, trim_front: 5, heatmaps: { tss: "2000" }, browser_colors: ["red"],
    dmr_thresholds: { min_diff: [0.2] }, bt2_mapping_strategy: { custom: "--local", mine: "--local" },
    plot_theme_overrides: { heatmap_colors: "Reds" }, genomes: { G: "a.fa" },
    methylation_contexts: "CG", plot_heatmaps: "tss",
  }));
  for (const p of ["srna_deg_options", "trim_front", "heatmaps.tss", "browser_colors", "dmr_thresholds.min_diff",
    "bt2_mapping_strategy.custom", "bt2_mapping_strategy.mine", "plot_theme_overrides.heatmap_colors", "genomes.G"]) {
    assert.ok(at.includes(p + ': not a block of "key: value" lines, as the pipeline needs'), p);
  }
  assert.ok(at.includes("methylation_contexts: not a list, which the pipeline refuses"));
  assert.ok(at.includes("plot_heatmaps: not a list, which the pipeline refuses"));
  assert.strictEqual(at.length, 11);
});

test("jaspar_db: auto / group / all / custom, and back", () => {
  const choice = H("jasparChoice"), to = H("jasparToConfig");
  for (const v of [undefined, null, "", "auto", "AUTO", "<auto>"]) {
    assert.deepStrictEqual(plain(choice(v)), { choice: "auto", custom: "" });
  }
  assert.deepStrictEqual(plain(choice("Plants")), { choice: "plants", custom: "" });
  assert.deepStrictEqual(plain(choice("all")), { choice: "all", custom: "" });
  assert.deepStrictEqual(plain(choice(" /d/m.meme ")), { choice: "custom", custom: "/d/m.meme" });
  assert.strictEqual(to("auto", ""), null);
  assert.strictEqual(to("vertebrates", "ignored"), "vertebrates");
  assert.strictEqual(to("custom", "  "), null);
  assert.strictEqual(to("custom", "https://x.org/m.txt"), "https://x.org/m.txt");
  // Every group round-trips.
  for (const g of H("jasparGroups")().concat(["all"])) {
    const c = choice(g);
    assert.strictEqual(to(c.choice, c.custom), g);
  }
});

test("release pins: on unless turned off, exported only when off", () => {
  const from = H("releasePinFromConfig"), to = H("releasePinToConfig");
  for (const v of [undefined, null, true, "true", "Yes", "1", 1]) assert.strictEqual(from(v), true, String(v));
  for (const v of [false, "false", "No", "0", 0]) assert.strictEqual(from(v), false, String(v));
  // an unquoted on/off: a boolean to the pipeline's YAML 1.1, text to js-yaml
  assert.strictEqual(from("on"), true);
  assert.strictEqual(from("OFF"), false);
  // what rfam_release.pin_setting refuses
  for (const v of ["maybe", "2", 2, 0.5, "1.0", [true]]) assert.strictEqual(from(v), null, String(v));
  assert.strictEqual(from(1.0), true);  // js-yaml's 1.0; release_pin takes it too
  for (const key of ["rfam_pin_release", "jaspar_pin_release"]) {
    assert.deepStrictEqual(plain(to({}, key, true)), {});
    assert.deepStrictEqual(plain(to({}, key, false)), { [key]: false });
    assert.strictEqual(from(to({}, key, false)[key]), false);
  }
});

test("custom jaspar_db: a bare word must be a group, as the pipeline says", () => {
  const err = H("jasparCustomError");
  assert.ok(err("plant").includes("no JASPAR group"));
  for (const ok of ["", "plants", "/d/m.meme", "m.txt", "https://x.org/m", "./plant"]) {
    assert.strictEqual(err(ok), "", ok);
  }
});

test("UpSet switches import as the pipeline reads them (_flag)", () => {
  const f = H("flagFromConfig");
  for (const v of [true, "true", "Yes", "on", "1", 1]) assert.strictEqual(f(v, false), true, String(v));
  for (const v of [false, "false", "No", "OFF", "0", 0]) assert.strictEqual(f(v, true), false, String(v));
  assert.strictEqual(f(undefined, true), true);
  assert.strictEqual(f(null, false), false);
  assert.strictEqual(f("maybe", true), true);
  assert.strictEqual(f("maybe", null), null);  // how import spots a value the pipeline refuses
});

test("upset_n_intersections: a whole number from 1 to 500", () => {
  const err = H("upsetIntersectionsError");
  for (const ok of [1, 30, 500, "45", " 7 "]) assert.strictEqual(err(ok), "", String(ok));
  for (const bad of [0, 501, 1000, -3, 2.5, "", "many", null]) assert.ok(err(bad), String(bad));
});

// --- heatmap target files ------------------------------------------------------

test("heatmap_target_file: one path, or several as region groups", () => {
  const to = H("targetFilesToConfig"), from = H("targetFilesFromConfig");
  assert.strictEqual(to("data/genes.bed"), "data/genes.bed");
  assert.strictEqual(to(" data/genes.bed , "), "data/genes.bed");
  assert.deepStrictEqual(plain(to("a.bed, b.bed,c.bed")), ["a.bed", "b.bed", "c.bed"]);
  assert.strictEqual(to(""), "");
  assert.strictEqual(from(["a.bed", "b.bed"]), "a.bed, b.bed");
  assert.strictEqual(from("x.bed"), "x.bed");
  assert.strictEqual(from(null), "");
  assert.deepStrictEqual(plain(to(from(["a.bed", "b.bed"]))), ["a.bed", "b.bed"]);
});

test("heatmap_target_labels: one per file, checked as the pipeline does", () => {
  const to = H("targetLabelsToConfig"), err = H("targetLabelsError");
  assert.strictEqual(to(""), null);
  assert.deepStrictEqual(plain(to("Up genes, Down")), ["Up genes", "Down"]);
  assert.deepStrictEqual(plain(to("Only")), ["Only"]);
  assert.strictEqual(err("a.bed, b.bed", ""), "");
  assert.strictEqual(err("a.bed, b.bed", "A, B"), "");
  assert.strictEqual(err("a.bed", "A"), "");
  assert.match(err("a.bed, b.bed", "A"), /1 region label\(s\) for 2/);
  assert.match(err("a.bed, b.bed", "A, A"), /repeated: A/);
  assert.match(err("a.bed, b.bed", "g, g_nostrand"), /g_nostrand/);
  // no labels: two files of one name are refused, as the pipeline does
  assert.match(err("up/genes.bed, down/genes.bed.gz", ""), /share a name \(genes\)/);
  assert.strictEqual(err("up/genes.bed, down/loci.bed", ""), "");
  assert.strictEqual(err("rep.1.bed, rep.2.bed", ""), "");
  assert.strictEqual(err("x.bed", ""), "");
  const gl = H("targetGroupLabel");
  assert.strictEqual(gl("/a/b/Genes.BED.gz"), "Genes");
  assert.strictEqual(gl("C:\\d\\rep.1.bed"), "rep.1");
  const commas = H("targetLabelsWithCommas");
  assert.deepStrictEqual(plain(commas(["Genes, up", "Down"])), ["Genes, up"]);
  assert.deepStrictEqual(plain(commas("A, B")), []);
});

// --- browser colors ------------------------------------------------------------

test("R colours: hex, names as R reads them, transparent; else null", () => {
  const t = H("rColorTable")(), hex = H("rColorHex");
  assert.strictEqual(hex("#1B9E77", t), "#1b9e77");
  assert.strictEqual(hex("#1b9e7780", t), "#1b9e7780");
  assert.strictEqual(hex("Dark Green", t), "#006400");
  assert.strictEqual(hex("grey60", t), "#999999");
  assert.strictEqual(hex("transparent", t), "#ffffff00");
  assert.strictEqual(hex("#C00", t), "#cc0000");       // short forms, as R reads them
  assert.strictEqual(hex("#c008", t), "#cc000088");
  for (const bad of ["#12345", "#12", "verydarkgreen", "", null, "1"]) assert.strictEqual(hex(bad, t), null);
  const shipped = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "r_colors.json"), "utf8")).colors;
  assert.deepStrictEqual(plain(t), shipped);
});

test("browser fields: line, fill, fill below; genes and TEs line and fill", () => {
  const f = H("browserColorFields");
  assert.deepStrictEqual(plain(f("H3K9me2")), ["line", "fill", "fill_below"]);
  assert.deepStrictEqual(plain(f("genes")), ["line", "fill"]);
  assert.deepStrictEqual(plain(f("TEs")), ["line", "fill"]);
});

test("browser export: main field alone as one colour, else a mapping; errors by key", () => {
  const t = H("rColorTable")();
  const r = H("browserColorsToConfig")({
    H3K9me2: { line: "darkred" }, RNAseq: { fill: "steelblue", fill_below: " " },
    genes: { fill: "grey80" }, TEs: { line: "black", fill: "forestgreen" },
    ATAC: { line: "" }, mCG: { line: "nope", fill: "red" } }, t);
  assert.deepStrictEqual(plain(r.map), { H3K9me2: "darkred", RNAseq: { fill: "steelblue" },
    genes: "grey80", TEs: { line: "black", fill: "forestgreen" } });
  assert.deepStrictEqual(Object.keys(r.errors), ["mCG"]);
  assert.match(r.errors.mCG, /line 'nope'/);
  // A data track's lone fill, an annotation track's lone line: mappings.
  assert.deepStrictEqual(plain(H("browserColorsToConfig")({ ATAC: { fill: "red" },
    genes: { line: "red" } }, t).map), { ATAC: { fill: "red" }, genes: { line: "red" } });
  // Data types are keys (all their marks); default, the palette, is not.
  const dt = H("browserColorsToConfig")({ ChIP: { line: "red" }, default: { line: "red" } }, t);
  assert.deepStrictEqual(plain(dt.map), { ChIP: "red" });
  assert.deepStrictEqual(Object.keys(dt.errors), ["default"]);
});

test("browser keys: default refused, data types and marks accepted", () => {
  const e = H("browserKeyError");
  assert.ok(e("default"));
  for (const k of ["ChIP", "sRNA", "mC", "RNAseq", "H3K9me2", "ATAC", "RAMPAGE", "sRNA_24nt", "mCHG", "genes"]) {
    assert.strictEqual(e(k), null, k);
  }
});

test("browser marks: the sheet's marks in the browser's order", () => {
  const m = H("browserColorMarks");
  const rows = [
    { Assay: "ChIP", IP_target: "H3K9me2", Control: "WT_ChIP_Input_rep1" },
    { Assay: "ChIP", IP_target: "Input", Control: "" },          // control only: no track
    { Assay: "CUT_RUN", IP_target: "H3K27me3", Control: "x" },
    { Assay: "RAMPAGE" }, { Assay: "RNAseq" }, { Assay: "ATAC" },
    { Assay: "sRNA" }, { Assay: "EMseq" },
    { Assay: "ChIP", IP_target: "H3K4me3", Control: "x", _commented: true },
  ];
  assert.deepStrictEqual(plain(m(rows, ["CG", "CHH"], [24, 21])),
    ["H3K27me3", "H3K9me2", "ATAC", "RAMPAGE", "RNAseq", "sRNA_21nt", "sRNA_24nt", "mCG", "mCHH"]);
  assert.deepStrictEqual(plain(m([{ Assay: "RNAseq" }], ["CG"], [24])), ["RNAseq"]);
  assert.deepStrictEqual(plain(m([], ["CG"], [24])), []);
});

test("browser import: one colour is the main field; round-trips", () => {
  const map = { H3K9me2: "darkred", RNAseq: { fill: "steelblue", fill_below: "lightsteelblue" },
    genes: "grey80", TEs: { line: "black", fill: "forestgreen" } };
  const state = H("browserColorsFromConfig")(map);
  assert.deepStrictEqual(plain(state), { H3K9me2: { line: "darkred" },
    RNAseq: { fill: "steelblue", fill_below: "lightsteelblue" }, genes: { fill: "grey80" },
    TEs: { line: "black", fill: "forestgreen" } });
  assert.deepStrictEqual(plain(H("browserColorsToConfig")(state, H("rColorTable")()).map), map);
  assert.deepStrictEqual(plain(H("browserColorsFromConfig")(undefined)), {});
});

test("colormap stops match plot_colormaps.json", () => {
  const maps = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "plot_colormaps.json"), "utf8")).maps;
  assert.deepStrictEqual(plain(H("heatmapColormapStops")()), maps);
});

test("heatmap colours: map stops (reversed for _r), listed colours as hex", () => {
  const c = H("heatmapSpecColors"), st = H("heatmapColormapStops")();
  assert.deepStrictEqual(plain(c("white:darkgreen", st)), ["#ffffff", "#006400"]);
  assert.strictEqual(c("Reds_r", st)[0], "#67000d");
  assert.deepStrictEqual(plain(c("nope", st)), []);
});

test("pushed colour: the top, or the first one down from it visible on white", () => {
  const top = H("heatmapTopColor"), st = H("heatmapColormapStops")();
  assert.strictEqual(top("white:darkgreen", st), "darkgreen");
  assert.strictEqual(top("Reds", st), "#67000d");
  assert.strictEqual(top("magma", st), "#fec488");      // #fcfdbf, #fde2a3 too light
  assert.strictEqual(top("viridis", st), "#d8e219");    // #fde725 too light; still yellow
  assert.strictEqual(top("Greys_r", st), "#d9d9d9");
  assert.strictEqual(top("navy:lightyellow", st), "navy");
  assert.strictEqual(top("white:ivory", st), null);
  assert.strictEqual(top("nope", st), null);
});

test("lighter and track colours match the pipeline (plot_colours.py)", () => {
  const l = H("lighterColor");
  const want = { "#66c2a5": ["#7bcab1", "#bbe4d7"], "#ffd92f": ["#ffdf4d", "#ffefa8"],
    "#b3b3b3": ["#c5c5c5", "#e6e6e6"], "#8b0000": ["#990000", "#c30000"],
    "#ffffe0": ["#ffffe0", "#ffffe0"], "#1b9e77": ["#1eae83", "#29daa5"],
    "#666666": ["#707070", "#8f8f8f"], "#4682b480": ["#568ebd80", "#8cb2d280"] };
  for (const [c, [a, b]] of Object.entries(want)) {
    assert.strictEqual(l(c, 1.1), a, c); assert.strictEqual(l(c, 1.4), b, c);
  }
  const t = H("browserTrackColors");
  assert.deepStrictEqual(plain(t({}, "#66c2a5", false)), ["#66c2a5", "#7bcab1", "#bbe4d7"]);
  assert.deepStrictEqual(plain(t({}, "#66c2a5", true)), ["#66c2a5", "#7bcab1", "#7bcab1"]);
  assert.deepStrictEqual(plain(t({ fill: "#4682b4" }, "#66c2a5", false)), ["#66c2a5", "#4682b4", "#4682b4"]);
});

test("browser palettes match browser_palettes.json; default Set2_Dark2", () => {
  const want = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "..", "..", "workflow",
    "scripts", "browser_palettes.json"), "utf8")).palettes;
  const pal = H("browserPalettes")();
  assert.deepStrictEqual(plain(pal), want);
  const c = H("browserPaletteColors"), t = H("rColorTable")();
  assert.deepStrictEqual(plain(c(null, pal, t)), want.Set2_Dark2);
  assert.deepStrictEqual(plain(c("tab10", pal, t)), want.tab10);
  // A named palette's colors too light to see on white are skipped, and listed.
  assert.deepStrictEqual(plain(c("Set1", pal, t)), want.Set1.filter((x) => x !== "#ffff33"));
  assert.deepStrictEqual(plain(H("browserPaletteSkipped")("Set1", pal)), ["#ffff33"]);
  assert.deepStrictEqual(plain(H("browserPaletteSkipped")("Set2_Dark2", pal)), []);
  assert.deepStrictEqual(plain(H("browserPaletteSkipped")(["ivory"], pal)), []);
  const err = H("browserPaletteError");
  assert.strictEqual(err(null, pal, t), null);
  assert.strictEqual(err("tab10", pal, t), null);
  assert.match(err("Set21", pal, t), /unknown palette/);
  assert.match(err("black", pal, t), /is a color, not a palette/);
  assert.match(err(["navy", "ivory"], pal, t), /nearly so/);
  assert.match(err(["navy", "nope"], pal, t), /no R color/);
  assert.strictEqual(err(["navy", "#c00"], pal, t), null);
  assert.deepStrictEqual(plain(c(["red", "#00f"], pal, t)), ["#ff0000", "#0000ff"]);
  const f = H("browserPaletteFromConfig");
  assert.strictEqual(f({ default: "Set1" }), "Set1");
  assert.strictEqual(f({ default: "Set2_Dark2" }), null);
  assert.deepStrictEqual(plain(f({ default: ["red", "blue"] })), ["red", "blue"]);
  assert.strictEqual(f({ H3K9me2: "red" }), null);
  // The palette isn't a browser row.
  assert.deepStrictEqual(plain(H("browserColorsFromConfig")({ default: "Set1", ATAC: "red" })),
    { ATAC: { line: "red" } });
});

test("heatmap preview: own entry, else type, else mC, else theme default", () => {
  const e = H("heatmapEffectiveSpec");
  assert.strictEqual(e("H3K9me2", { ChIP: "Reds" }), "Reds");
  assert.strictEqual(e("H3K9me2", {}), "seismic");
  assert.strictEqual(e("mCHG", { mC: "Purples" }), "Purples");
  assert.strictEqual(e("mCHG", {}), "Oranges");
  assert.strictEqual(e("RAMPAGE", { RNAseq: "Blues" }), "seismic");   // RNA-seq doesn't reach RAMPAGE
  assert.strictEqual(e("sRNA_24nt", { sRNA: "Greens", sRNA_24nt: "white:navy" }), "white:navy");
});

test("a browser mark's data type", () => {
  const t = H("browserMarkType");
  assert.deepStrictEqual(["H3K9me2", "ATAC", "RNAseq", "RAMPAGE", "sRNA_24nt", "mCHH"].map(t),
    ["ChIP", "ATAC", "RNAseq", "RAMPAGE", "sRNA", "mC"]);
});

test("heatmap -> browser: same keys, types reach their marks, default and white skipped", () => {
  const r = H("heatmapToBrowserColors")({ H3K9me2: "white:darkred", ChIP: "viridis",
    mC: "Oranges", mCHH: "Purples", RNAseq: "Blues", RAMPAGE: "Greens",
    sRNA_24nt: "white:#c00", ATAC: "bogus", default: "Greys", sRNA: "white:ivory" },
    { H3K9me2: { line: "black", fill: "pink" }, H3K4me3: { line: "red" }, mCG: { line: "red" },
      mCHH: { line: "red" }, genes: { fill: "grey80" } }, H("heatmapColormapStops")());
  assert.deepStrictEqual(plain(r.set), { H3K9me2: "darkred", ChIP: "#d8e219", mC: "#7f2704",
    mCHH: "#3f007d", RNAseq: "#08306b", RAMPAGE: "#00441b", sRNA_24nt: "#c00" });
  assert.deepStrictEqual(plain(r.colors.H3K9me2), { line: "darkred" });
  // H3K4me3 and mCG had browser entries but no heatmap one: they follow ChIP / mC now.
  assert.deepStrictEqual(plain(r.cleared).sort(), ["H3K4me3", "mCG"]);
  assert.ok(!("H3K4me3" in r.colors) && !("mCG" in r.colors));
  assert.deepStrictEqual(plain(r.colors.genes), { fill: "grey80" });
  assert.deepStrictEqual(plain(r.skipped).sort(), ["ATAC", "default", "sRNA"]);   // sRNA: nothing visible
});

test("browser -> heatmap: white to the line (or the fill), types reach their marks", () => {
  const r = H("browserToHeatmapColors")({ H3K9me2: { line: "darkred", fill: "pink" },
    RAMPAGE: { line: "#1b9e77" }, RNAseq: { fill: "steelblue" }, genes: { fill: "grey80" },
    sRNA: { line: "steelblue" }, mCG: { line: "white" }, H3K4me3: { line: "ivory" },
    mCHG: { line: "white", fill: "darkorange" }, mCHH: { line: "ivory", fill: "white", fill_below: "navy" } },
    { ChIP: "viridis", sRNA_21nt: "Reds", H3K9me2: "Blues" });
  assert.deepStrictEqual(plain(r.colors), { ChIP: "viridis", H3K9me2: "white:darkred",
    RAMPAGE: "white:#1b9e77", RNAseq: "white:steelblue", sRNA: "white:steelblue",
    mCHG: "white:darkorange", mCHH: "white:navy" });   // a line too light: the fill that shows
  assert.deepStrictEqual(plain(r.cleared), ["sRNA_21nt"]);
  assert.deepStrictEqual(plain(r.skipped).sort(), ["H3K4me3", "genes", "mCG"]);
});

test("invisible entries refused in both maps (white or nearly so)", () => {
  const t = H("rColorTable")();
  const b = H("browserColorsToConfig")({ H3K9me2: { line: "white" }, H3K4me3: { line: "ivory" },
    ATAC: { line: "white", fill: "red" }, mCG: { line: "lightyellow", fill_below: "white" },
    TEs: { line: "white", fill: "#fff" }, genes: { fill: "white" } }, t);
  assert.deepStrictEqual(Object.keys(b.errors).sort(), ["H3K4me3", "H3K9me2", "TEs", "mCG"]);
  assert.match(b.errors.H3K9me2, /white or nearly so/);
  assert.deepStrictEqual(plain(b.map), { ATAC: { line: "white", fill: "red" }, genes: "white" });
  const names = H("heatmapColormapNames")(), p = H("parseHeatmapColorSpec");
  for (const bad of ["white:grey100", "white:ivory", "white:lightyellow"]) assert.match(p(bad, names).error, /nearly so/, bad);
  assert.strictEqual(p("white:navy", names).error, null);
  assert.strictEqual(p("white:#c00:dark green", names).error, null);
  assert.match(p("white:blu", names).error, /'blu' is not a hex color/);
  const v = H("isVisibleColor");
  assert.ok(v("#d8e219") && v("navy") && v("unknowncolor"));
  assert.ok(!v("ivory") && !v("#fde725") && !v("white"));
  assert.ok(!v("#00000010") && v("#000000cc"));   // alpha blended with white
});

// --- fields that depend on the assay ------------------------------------------

test("a field the assay doesn't take is cleared, and editable while it holds a value", () => {
  vm.runInContext(["CHIP_ASSAYS", "CUT_RUN_ASSAYS", "CUT_TAG_ASSAYS", "IP_PEAK_ASSAYS",
    "CONTROL_ASSAYS", "PEAK_TYPE_ASSAYS", "ASSAY_GATED_FIELDS"].map((n) => {
    const m = src.match(new RegExp("^const " + n + "\\s+= [\\s\\S]*?;$", "m"));
    return m[0];
  }).join("\n") + ["isFieldEditableForAssay", "fieldsToClear", "isCellEditable"].map(extract).join("\n"), ctx);
  const row = { Assay: "RNAseq", IP_target: "", Control: "WT_ChIP_Input_rep1", Peak_type: "narrow" };
  assert.deepStrictEqual(plain(H("fieldsToClear")(row)).sort(), ["Control", "Peak_type"]);
  assert.ok(H("isCellEditable")("Control", row) && H("isCellEditable")("Peak_type", row));
  assert.ok(!H("isCellEditable")("IP_target", row));
  assert.deepStrictEqual(plain(H("fieldsToClear")({ ...row, Assay: "ChIP" })), []);
  assert.ok(H("isCellEditable")("IP_target", { ...row, Assay: "ChIP" }));
});

test("a number field keeps what is typed, blank included", () => {
  vm.runInContext("var configState = { deg_fdr: 0.05, quality_threshold_ChIP: 10 }; "
    + "function el(tag, props) { return Object.assign({ made: tag, children: [], appendChild(c) { this.children.push(c); } }, props); }"
    + ["typedText", "buildNumberRow", "trimmingErrors", "trimmingSpec", "numberError", "degErrors", "degSpecs", "degValueError"]
      .map(extract).join("\n"), ctx);
  const type = (key, value) => {
    const box = ctx.buildNumberRow("x", key, 0, 1).children[1];
    box.oninput.call({ value, validity: {} });
    return ctx.configState[key];
  };
  assert.strictEqual(type("deg_fdr", "0.01"), "0.01");
  assert.strictEqual(type("deg_fdr", ""), "");
  const state = { ...baseState(), deg_test: "qlf", deg_fdr: "", deg_min_log2fc: 1, deg_prior_count: 2,
                  quality_threshold_ChIP: type("quality_threshold_ChIP", "") };
  assert.match(plain(H("degErrors")(state)).join(), /deg_options\.fdr/);
  assert.match(plain(H("trimmingErrors")(state)).join(), /quality_threshold\.ChIP/);
  assert.strictEqual(H("degToConfig")({ ...state, deg_fdr: "0.01" }).deg_options.fdr, 0.01);
  assert.strictEqual(plain(H("trimmingToConfig")({ ...state, quality_threshold_ChIP: "30" })).quality_threshold.ChIP, 30);
});

if (failures) { console.log(failures + " failure(s)"); process.exit(1); }
console.log("all passed");
