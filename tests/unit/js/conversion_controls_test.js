// Behavioral tests for the builder's conversion-control chromosome field
// (genomes.<G>.conversion_control_chroms). The helpers are pure, so they are
// extracted from the shipped HTML and run without a DOM.
//
// Run via tests/unit/test_builder_conversion_controls.py, or directly:
//   node tests/unit/js/conversion_controls_test.js
// With an argument, prints conversionControlsToConfig of each argument as a
// JSON list (the Python test feeds that to config_validation).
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
["conversionControlsToConfig", "conversionControlsFromConfig", "conversionControlsError"]
  .forEach((n) => vm.runInContext(extract(n), ctx));
const toConfig = ctx.conversionControlsToConfig;
const fromConfig = ctx.conversionControlsFromConfig;
const plain = (x) => JSON.parse(JSON.stringify(x));

if (process.argv.length > 2) {
  console.log(JSON.stringify(process.argv.slice(2).map((t) => toConfig(t))));
  process.exit(0);
}

let failures = 0;
function test(name, fn) {
  try { fn(); console.log("ok   " + name); }
  catch (e) { failures++; console.log("FAIL " + name + "\n     " + e.message); }
}

test("blank field exports nothing (the pipeline's default)", () => {
  assert.strictEqual(toConfig(""), null);
  assert.strictEqual(toConfig("   "), null);
  assert.strictEqual(toConfig(undefined), null);
});

test("none exports an empty list", () => {
  assert.deepStrictEqual(plain(toConfig("none")), []);
  assert.deepStrictEqual(plain(toConfig(" None ")), []);
});

test("names split on commas and spaces, repeats dropped, order kept", () => {
  assert.deepStrictEqual(plain(toConfig("ChrC, Lambda")), ["ChrC", "Lambda"]);
  assert.deepStrictEqual(plain(toConfig("Lambda pUC19,,ChrC Lambda")), ["Lambda", "pUC19", "ChrC"]);
  assert.deepStrictEqual(plain(toConfig("lam.b\\da")), ["lam.b\\da"]);
});

test("import shows the names, none, or blank", () => {
  assert.strictEqual(fromConfig(undefined), "");
  assert.strictEqual(fromConfig(null), "");
  assert.strictEqual(fromConfig([]), "none");
  assert.strictEqual(fromConfig(["ChrC", "Lambda"]), "ChrC, Lambda");
  assert.strictEqual(fromConfig("Lambda"), "Lambda");
  assert.strictEqual(fromConfig([1, "MT"]), "1, MT");
});

test("import then export round-trips", () => {
  for (const v of [[], ["ChrC"], ["Lambda", "pUC19", "ChrC"]]) {
    assert.deepStrictEqual(plain(toConfig(fromConfig(v))), v);
  }
  assert.strictEqual(toConfig(fromConfig(undefined)), null);
});

test("an imported list is exported as it was while the field is unedited", () => {
  for (const v of [["lambda,NC_001416"], ["none"], ["Chr C?"], [1, "MT"], []]) {
    const shown = fromConfig(v);
    assert.deepStrictEqual(plain(toConfig(shown, v)), v.map(String));
  }
});

test("an edited field is parsed, whatever was imported", () => {
  assert.deepStrictEqual(plain(toConfig("ChrC, Lambda", ["lambda,NC_001416"])), ["ChrC", "Lambda"]);
  assert.strictEqual(toConfig("", ["ChrC"]), null);
  assert.deepStrictEqual(plain(toConfig("none", ["none"])), ["none"]);
  assert.deepStrictEqual(plain(toConfig("none", ["ChrC"])), []);
  assert.deepStrictEqual(plain(toConfig("ChrC", null)), ["ChrC"]);
});

test("a name with a quote is refused, as the pipeline refuses it", () => {
  const err = ctx.conversionControlsError;
  assert.strictEqual(err("ChrC, Lambda"), "");
  assert.strictEqual(err(""), "");
  assert.strictEqual(err("none"), "");
  assert.match(err("ChrC, lam\"bda"), /lam"bda holds a quote/);
  assert.match(err("it's"), /it's holds a quote/);
  assert.match(err("x\"y", ["x\"y"]), /holds a quote/);
});

if (failures) { console.log(failures + " failure(s)"); process.exit(1); }
