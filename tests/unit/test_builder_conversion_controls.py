"""The builder's conversion-control chromosome field.

Each genome entry has a field for `genomes.<G>.conversion_control_chroms`
(blank = the pipeline's default, `none` = []). The helpers run in node
(`tests/unit/js/conversion_controls_test.js`), skipped where node is absent,
and what they export is checked against `config_validation.
conversion_controls`, which the pipeline runs at startup.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
BUILDER = REPO / "tools" / "epicc-builder.html"
JS_TEST = REPO / "tests" / "unit" / "js" / "conversion_controls_test.js"
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from config_validation import CONVERSION_CONTROL_DEFAULT, conversion_controls  # noqa: E402

NODE = pytest.mark.skipif(shutil.which("node") is None, reason="node not available")


def test_field_is_wired():
    html = BUILDER.read_text()
    assert 'conversion_controls: ""' in html
    assert "body.appendChild(buildConversionControlsRow(g));" in html
    assert "cfg.genomes[gn].conversion_control_chroms = ccc;" in html
    assert ("conversionControlsToConfig(g.conversion_controls, "
            "g.conversion_controls_imported)") in html
    assert "conversionControlsFromConfig(val.conversion_control_chroms)" in html
    assert "conversion_controls_imported: val.conversion_control_chroms == null" in html
    assert '"Optional files, Gene Ontology, motifs & methylation QC"' in html
    assert ("var ce = conversionControlsError(cs.conversion_controls, "
            "cs.conversion_controls_imported);") in html


def test_placeholder_is_the_pipeline_default():
    html = BUILDER.read_text()
    assert f'"{", ".join(CONVERSION_CONTROL_DEFAULT)}", "ChrC, Lambda"' in html


@NODE
def test_helpers_in_node():
    proc = subprocess.run(["node", str(JS_TEST)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr


@NODE
def test_exports_pass_the_pipeline_check():
    fields = ["ChrC, Lambda", "none", "pUC19 Lambda", "1, MT"]
    proc = subprocess.run(["node", str(JS_TEST), *fields], capture_output=True, text=True,
                          check=True)
    exported = json.loads(proc.stdout)
    genomes = {f"G{i}": {"conversion_control_chroms": v} for i, v in enumerate(exported)}
    out = conversion_controls({"genomes": genomes})
    assert [out[f"G{i}"] for i in range(len(fields))] == [
        (("ChrC", "Lambda"), True), ((), True), (("pUC19", "Lambda"), True),
        (("1", "MT"), True)]
