// Behavioral tests for the builder's option helpers (issue #128): CUT&RUN /
// CUT&Tag trimming entries, heatmap colour entries and the marks they can
// name. The helpers are pure, so they are extracted from the shipped HTML and
// run without a DOM.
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
["trimmingToConfig", "trimmingFromConfig", "heatmapColormapNames", "heatmapThemeTypes",
 "parseHeatmapColorSpec", "heatmapColorsToConfig", "heatmapColorsFromConfig",
 "heatmapColorMarks", "heatmapMarkType", "heatmapMarkName", "structuralRnaClasses", "degToConfig", "degFromConfig", "matrixKindsFromConfig", "matrixKindsToConfig",
 "rnaDedupFromConfig", "jasparGroups", "jasparChoice", "jasparToConfig", "jasparCustomError",
 "flagFromConfig", "upsetIntersectionsError"].forEach((n) => vm.runInContext(extract(n), ctx));
const H = (name) => ctx[name];

let failures = 0;
function test(name, fn) {
  try { fn(); console.log("ok   " + name); }
  catch (e) { failures++; console.log("FAIL " + name + "\n     " + e.message); }
}
const plain = (x) => JSON.parse(JSON.stringify(x));

function baseState() {
  const st = { trimming_extra: {} };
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

test("import fills CUT&x fields, keeps other assay entries, round-trips", () => {
  const cfg = {
    adapter1: { ChIP: "auto", RNA: "auto", mC: "auto", sRNA: "X", ATAC: "Y",
                CUT_TAG: "CTGTCTCTTATACACATCT", PBAT: "ZZZ" },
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
  assert.deepStrictEqual(plain(st.trimming_extra), { adapter1: { PBAT: "ZZZ" } });
  const out = plain(H("trimmingToConfig")(st));
  assert.deepStrictEqual(out.adapter1, cfg.adapter1);
  assert.deepStrictEqual(out.trim_front, cfg.trim_front);
});

// --- heatmap colours ----------------------------------------------------------

const names = H("heatmapColormapNames")();

test("colour-map names match plot_colormaps.json", () => {
  const json = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "plot_colormaps.json"), "utf8"));
  assert.deepStrictEqual(Array.from(names).sort(), Object.keys(json.maps).sort());
});

test("specs: names, reversed names, colour lists, blanks", () => {
  const p = (x) => plain(H("parseHeatmapColorSpec")(x, names));
  assert.deepStrictEqual(p("viridis"), { value: "viridis", error: null });
  assert.deepStrictEqual(p(" RdBu_r "), { value: "RdBu_r", error: null });
  assert.deepStrictEqual(p("white: darkgreen"), { value: ["white", "darkgreen"], error: null });
  assert.deepStrictEqual(p("#ffffff:#b2182b:#000"), { value: ["#ffffff", "#b2182b", "#000"], error: null });
  assert.deepStrictEqual(p("   "), { value: null, error: null });
});

test("specs: bad entries say why", () => {
  const p = (x) => H("parseHeatmapColorSpec")(x, names);
  assert.match(p("virdis").error, /not a known colour map/);
  assert.match(p("white:").error, /two or more colours/);
  assert.match(p("red::blue").error, /two or more colours/);
});

test("export map drops blanks and reports errors; import joins lists", () => {
  const r = H("heatmapColorsToConfig")({ RNA: "white:darkgreen", H3K9me2: "Reds", ATAC: "", mC: "nope" }, names);
  assert.deepStrictEqual(plain(r.map), { RNA: ["white", "darkgreen"], H3K9me2: "Reds" });
  assert.deepStrictEqual(Object.keys(r.errors), ["mC"]);
  assert.deepStrictEqual(plain(H("heatmapColorsFromConfig")(r.map)),
    { RNA: "white:darkgreen", H3K9me2: "Reds" });
  assert.deepStrictEqual(plain(H("heatmapColorsFromConfig")(undefined)), {});
});

test("theme types match THEME_TYPES in config_validation.py", () => {
  const py = fs.readFileSync(path.join(__dirname, "..", "..", "..",
    "workflow", "scripts", "config_validation.py"), "utf8");
  const m = py.match(/THEME_TYPES = \(([\s\S]*?)\)/);
  const types = m[1].match(/"([^"]+)"/g).map((x) => x.slice(1, -1));
  assert.deepStrictEqual(plain(H("heatmapThemeTypes")().map((t) => t[0])), types);
});

test("marks: peak-called pulldowns, RNA assays, sRNA sizes; not controls or commented rows", () => {
  const rows = [
    { Assay: "ChIP", IP_target: "Input", Control: "" },
    { Assay: "ChIP", IP_target: "H3K9me2", Control: "WT_ChIP_Input_rep1" },
    { Assay: "CUT_TAG", IP_target: "H3K27me3", Control: "WT_CT_IgG_rep1" },
    { Assay: "CUT_RUN", IP_target: "H3K9me2", Control: "x" },
    { Assay: "ChIP", IP_target: "H3K4me3", Control: "x", _commented: true },
    { Assay: "ChIP", IP_target: "Example", Control: "x", _example: true },
    { Assay: "RAMPAGE" }, { Assay: "RNAseq" }, { Assay: "sRNA" }, { Assay: "WGBS" },
  ];
  assert.deepStrictEqual(plain(H("heatmapColorMarks")(rows, "21, 22,24")),
    ["H3K9me2", "H3K27me3", "RAMPAGE", "RNAseq", "sRNA_21nt", "sRNA_22nt", "sRNA_24nt"]);
  assert.deepStrictEqual(plain(H("heatmapColorMarks")([{ Assay: "ATAC" }], "24")), []);
});

test("RAMPAGE is shown as RAMPAGE, seismic by default; no TF type", () => {
  const types = plain(H("heatmapThemeTypes")());
  const rampage = types.find((t) => t[0] === "RNA_RAMPAGE");
  assert.deepStrictEqual(rampage, ["RNA_RAMPAGE", "seismic", "RAMPAGE"]);
  assert.ok(!types.some((t) => t[0] === "TF"));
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
  assert.strictEqual(f("RNAseq"), "RNA");
  assert.strictEqual(f("RAMPAGE"), "RNA_RAMPAGE");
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
                                srna_deg_options: {} });
  st.srna_deg_test = "exact"; st.srna_deg_min_log2fc = "2";
  out = plain(H("degToConfig")(st));
  assert.deepStrictEqual(out.srna_deg_options, { test: "exact", min_log2fc: 2 });
});

test("DEG import fills both blocks and clears unset sRNA fields", () => {
  const st = { srna_deg_fdr: "0.2" };
  H("degFromConfig")({ deg_options: { test: "treat", fdr: 0.1 }, srna_deg_options: { test: "exact" } }, st);
  assert.strictEqual(st.deg_test, "treat");
  assert.strictEqual(st.deg_fdr, 0.1);
  assert.strictEqual(st.srna_deg_test, "exact");
  assert.strictEqual(st.srna_deg_fdr, "");
  const back = plain(H("degToConfig")(Object.assign({ deg_min_log2fc: 1, deg_prior_count: 2 }, st)));
  assert.deepStrictEqual(back.srna_deg_options, { test: "exact" });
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

test("rna_deduplicate: none / pe / all, old booleans map to none and pe", () => {
  const f = H("rnaDedupFromConfig");
  assert.strictEqual(f("all"), "all");
  assert.strictEqual(f("pe"), "pe");
  assert.strictEqual(f("none"), "none");
  assert.strictEqual(f(true), "pe");
  assert.strictEqual(f(false), "none");
  assert.strictEqual(f("bogus"), "none");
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

if (failures) { console.log(failures + " failure(s)"); process.exit(1); }
console.log("all passed");
