// Runs the builder's whole script on an inert DOM and reports, as JSON, what
// test_builder_all_options.py asks for. Input (stdin): {"builder": path,
// "cases": [case, ...]}, each case an options object to import, or
// {"state": {...}} to set configState directly, {"imports": [...]} to import
// several one after the other in one session, {"each": [...]} to import and
// export each of them, or {"sheet": [row, ...], "factors": [name, ...]} to
// check a sample sheet, its Levels given whole or in a column per factor.
// Output: one {"out": exported config, "alerts": [...], "errors": [...]} per
// case ({"errors": [...], "warnings": [...]} for a sheet; for "each", a list of
// {"alerts": those of the import, "refused": those of the export, "exported":
// the file or null}), plus the builder's tables.
//
// The YAML library is replaced by JSON, whose text is valid YAML; reading and
// writing YAML is js-yaml's business, not tested here.

const fs = require("fs");
const vm = require("vm");

const { builder, cases } = JSON.parse(fs.readFileSync(0, "utf8"));
const html = fs.readFileSync(builder, "utf8");
const from = html.lastIndexOf("<script>") + "<script>".length;
const script = new vm.Script(html.slice(from, html.lastIndexOf("</script>")));

// A DOM where every property is another such object: enough for the form to be
// built and thrown away.
function inert() {
  return new Proxy(function () {}, {
    get(t, k) {
      if (k === Symbol.toPrimitive) return () => "";
      if (k === Symbol.iterator) return function* () {};
      if (k === "length") return 0;
      if (k === "firstChild") return null;
      if (k === "getData") return () => [];
      if (!Object.prototype.hasOwnProperty.call(t, k)) t[k] = inert();
      return t[k];
    },
    set(t, k, v) { t[k] = v; return true; },
    apply: inert,
    construct: inert,
  });
}

function load() {
  const alerts = [];
  const ctx = {
    console, alerts, alert: (m) => alerts.push(m), confirm: () => true,
    document: inert(), window: inert(), Tabulator: inert(), localStorage: inert(),
    navigator: inert(), location: inert(), Blob: inert(), FileReader: inert(), URL,
    setTimeout: () => 0, clearTimeout() {},
    jsyaml: { load: JSON.parse, dump: JSON.stringify },
  };
  vm.createContext(ctx);
  script.runInContext(ctx);
  return ctx;
}

const ask = (ctx, code) => JSON.parse(vm.runInContext("JSON.stringify(" + code + ")", ctx));

const results = cases.map((c) => {
  const ctx = load();
  if (c.sheet) {
    ctx.given = JSON.stringify(c.sheet);
    ctx.names = JSON.stringify(c.factors || []);
    vm.runInContext("var sheetRows = JSON.parse(given), sheetErrors, sheetWarnings; factors = JSON.parse(names); "
      + "table = { getData: () => sheetRows, getRows: () => sheetRows.map((r, i) => ({ getIndex: () => i })) }; "
      + "updateCellStyles = () => {}; "
      + "renderDiagnostics = (errors, warnings) => { sheetErrors = errors; sheetWarnings = warnings; }; "
      + "runValidation()", ctx);
    return { errors: ask(ctx, "sheetErrors"), warnings: ask(ctx, "sheetWarnings") };
  }
  if (c.each) {
    // The rows of the form are not drawn: only the values matter here.
    vm.runInContext("var exported; downloadBlob = (text) => { exported = text; }; buildConfigForm = () => {};", ctx);
    return c.each.map((cfg) => {
      ctx.text = JSON.stringify(cfg);
      ctx.alerts.length = 0;
      vm.runInContext("exported = null; handleYAMLImport(text)", ctx);
      const alerts = ctx.alerts.splice(0);
      vm.runInContext("exportYAML()", ctx);
      return { alerts, refused: ctx.alerts.splice(0), exported: JSON.parse(ctx.exported) };
    });
  }
  if (c.state) {
    ctx.given = JSON.stringify(c.state);
    vm.runInContext("Object.assign(configState, JSON.parse(given))", ctx);
  } else {
    (c.imports || [c]).forEach((cfg) => {
      ctx.text = JSON.stringify(cfg);
      vm.runInContext("handleYAMLImport(text)", ctx);
    });
  }
  if (c.remove_genome) {
    ctx.genome = c.remove_genome;
    vm.runInContext("removeDefinedGenome(genome); definedGenomes.push(genome); "
      + "configState.genomes[genome] = { fasta_file: 'new.fa' }", ctx);
  }
  return { out: ask(ctx, "configStateToYAML()"), alerts: ctx.alerts,
           errors: ask(ctx, "[optionFieldErrors, trimmingErrors, degErrors, otherErrors]"
                            + ".reduce((all, check) => all.concat(check(configState)), [])") };
});
const ctx = load();
// The options that got a row when the form was built.
vm.runInContext("buildConfigForm()", ctx);
process.stdout.write(JSON.stringify({
  results,
  fields: ask(ctx, "optionFields()"),
  covered: ask(ctx, "formOptionPaths()"),
  shipped: ask(ctx, "unshownDefaults()"),
  assays: ask(ctx, "trimmingAssays()"),
  menus: ask(ctx, "menuWords()"),
  switches: ask(ctx, "switchOptions()"),
  rows: ask(ctx, "optionRows.map(function(r) { return r.path; })"),
}));
