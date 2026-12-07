// Behavioral tests for the builder's plot-order helpers (plot_order): the
// option round-trips through the options file, custom lists keep entries
// that are not in the sample sheet, and the preview orders columns as
// workflow/scripts/plot_order.py does.
//
// Run via tests/unit/test_plot_order_builder.py, or directly:
//   node tests/unit/js/plot_order_test.js
// With --columns it instead reads {rows, spec, sizes, contexts} as JSON on
// stdin and prints plotOrderColumns' result, for the parity test against
// the pipeline. Exits non-zero on failure.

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
["plotOrderFamily", "plotOrderRowMarks", "plotOrderSamples", "plotOrderSampleKey",
 "plotOrderMarkKey", "plotOrderCompare", "plotOrderColumns", "plotOrderSheetFactors",
 "plotOrderSheetMarks", "plotOrderMergeList", "plotOrderMergeFactors", "plotOrderMarkFamily",
 "plotOrderMergeMarks", "plotOrderToConfig",
 "plotOrderFromConfig", "plotOrderSpec", "plotOrderGenomes", "plotOrderGenomeRows"].forEach((n) => vm.runInContext(extract(n), ctx));
const H = (name) => ctx[name];
const plain = (x) => JSON.parse(JSON.stringify(x));

if (process.argv[2] === "--columns") {
  const input = JSON.parse(fs.readFileSync(0, "utf8"));
  const rows = input.genome ? H("plotOrderGenomeRows")(input.rows, input.genome) : input.rows;
  const cols = H("plotOrderColumns")(rows, input.spec, input.sizes, input.contexts);
  process.stdout.write(JSON.stringify(plain(cols)));
  process.exit(0);
}

let failures = 0;
function test(name, fn) {
  try { fn(); console.log("ok   " + name); }
  catch (e) { failures++; console.log("FAIL " + name + "\n     " + e.message); }
}

const ROWS = [
  { Assay: "RNAseq", Levels: "genotype:met1,tissue:leaf", Sample_ID: "met1_leaf_RNA_rep1" },
  { Assay: "ChIP", Levels: "genotype:WT,tissue:leaf", IP_target: "H3K9me2", Control: "WT_leaf_ChIP_Input_rep1", Sample_ID: "WT_leaf_ChIP_H3K9me2_rep1" },
  { Assay: "ChIP", Levels: "genotype:WT,tissue:leaf", IP_target: "Input", Control: "", Sample_ID: "WT_leaf_ChIP_Input_rep1" },
  { Assay: "RNAseq", Levels: "genotype:WT,tissue:leaf", Sample_ID: "WT_leaf_RNA_rep1" },
  { Assay: "RNAseq", Levels: "genotype:WT,tissue:leaf", Sample_ID: "WT_leaf_RNA_rep2" },
  { Assay: "WGBS", Levels: "genotype:met1,tissue:leaf", Sample_ID: "met1_leaf_WGBS_rep1" },
];
const DEFAULT = { group_by: "mark", samples: "alphabetical", marks: "default" };
const show = (cols) => plain(cols).map((c) => c.label + " " + c.mark);

test("default: ChIP marks, RNA, mC; samples by assay then levels", () => {
  assert.deepStrictEqual(show(H("plotOrderColumns")(ROWS, DEFAULT, [24], ["CG"])),
    ["WT_leaf H3K9me2", "WT_leaf RNAseq", "met1_leaf RNAseq", "met1_leaf mCG"]);
});

test("controls without a Control and replicates draw no column of their own", () => {
  assert.strictEqual(H("plotOrderSamples")(ROWS, [], ["CG"]).length, 4);
});

test("sheet order and group by sample", () => {
  const spec = { group_by: "sample", samples: "sheet", marks: "sheet" };
  assert.deepStrictEqual(show(H("plotOrderColumns")(ROWS, spec, [], ["CG", "CHG"])),
    ["met1_leaf RNAseq", "met1_leaf mCG", "met1_leaf mCHG", "WT_leaf RNAseq", "WT_leaf H3K9me2"]);
});

test("factor levels and a mark list with a family and an absent mark", () => {
  const spec = { group_by: "mark", samples: [["genotype", ["met1", "WT"]]],
                 marks: ["mC", "H3K4me3", "RNAseq"] };
  assert.deepStrictEqual(show(H("plotOrderColumns")(ROWS, spec, [], ["CG"])),
    ["met1_leaf mCG", "met1_leaf RNAseq", "WT_leaf RNAseq", "WT_leaf H3K9me2"]);
});

test("sheet factors and marks, in sheet order", () => {
  assert.deepStrictEqual(plain(H("plotOrderSheetFactors")(ROWS)),
    [["genotype", ["met1", "WT"]], ["tissue", ["leaf"]]]);
  assert.deepStrictEqual(plain(H("plotOrderSheetMarks")(ROWS, [21, 24], ["CG"])),
    ["RNAseq", "H3K9me2", "mCG"]);
});

test("custom lists keep entries not in the sheet and gain new sheet entries", () => {
  assert.deepStrictEqual(plain(H("plotOrderMergeList")(["H3K4me3", "RNAseq"], ["RNAseq", "H3K9me2"])),
    ["H3K4me3", "RNAseq", "H3K9me2"]);
  assert.deepStrictEqual(plain(H("plotOrderMergeFactors")([["genotype", ["ddm1", "WT"]]],
      [["genotype", ["WT", "met1"]], ["tissue", ["leaf"]]])),
    [["genotype", ["ddm1", "WT", "met1"]], ["tissue", ["leaf"]]]);
});

test("sheet marks a listed family already places are not appended", () => {
  assert.deepStrictEqual(plain(H("plotOrderMergeMarks")(["mC", "H3K4me3", "RNA"],
      ["H3K9me2", "mCG", "mCHH", "RNAseq", "sRNA_24nt", "ATAC"])),
    ["mC", "H3K4me3", "RNA", "H3K9me2", "sRNA_24nt", "ATAC"]);
});

test("export and import round-trip", () => {
  const st = { plot_order_group_by: "sample", plot_order_samples: "custom",
    plot_order_factor_levels: [["tissue", ["root", "leaf"]], ["genotype", []]],
    plot_order_marks: "custom", plot_order_mark_list: ["H3K4me3", "mC", "ATAC"] };
  const cfg = plain(H("plotOrderToConfig")(st));
  assert.deepStrictEqual(cfg, { group_by: "sample", samples: { tissue: ["root", "leaf"] },
                                marks: ["H3K4me3", "mC", "ATAC"] });
  const back = plain(H("plotOrderFromConfig")(cfg));
  assert.deepStrictEqual(plain(H("plotOrderToConfig")(back)), cfg);
  assert.deepStrictEqual(plain(H("plotOrderToConfig")(H("plotOrderFromConfig")(
    { samples: "sheet", marks: "sheet" }))), { group_by: "mark", samples: "sheet", marks: "sheet" });
});

test("empty custom lists export the defaults", () => {
  const cfg = plain(H("plotOrderToConfig")({ plot_order_samples: "custom", plot_order_factor_levels: [],
    plot_order_marks: "custom", plot_order_mark_list: [] }));
  assert.deepStrictEqual(cfg, DEFAULT);
});

test("preview genomes: sheet order, a multi-genome row in each, a blank Genome in all", () => {
  const rows = [{ Assay: "ATAC", Genome: "W22", Sample_ID: "a" },
                { Assay: "RNAseq", Genome: "B73, W22", Sample_ID: "b" },
                { Assay: "RNAseq", Genome: "", Sample_ID: "c" },
                { Assay: "ATAC", Genome: "B73", Sample_ID: "d" }];
  assert.deepStrictEqual(plain(H("plotOrderGenomes")(rows)), ["W22", "B73"]);
  const ids = (g) => plain(H("plotOrderGenomeRows")(rows, g)).map((r) => r.Sample_ID);
  assert.deepStrictEqual(ids("B73"), ["b", "c", "d"]);
  assert.deepStrictEqual(ids("W22"), ["a", "b", "c"]);
});

if (failures) { console.log(failures + " failure(s)"); process.exit(1); }
console.log("all passed");
