"""Undo and redo in the builder: one key press is one step back, of the sample
table only, and only while it is on screen (tableUndoKey)."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

BUILDER = Path(__file__).resolve().parents[2] / "tools" / "epicc-builder.html"

# (keys held, key, what it is pressed in, is the Samples section shown) -> action
PRESSES = [
    (["ctrlKey"], "z", "page", True, "undo"), (["metaKey"], "z", "page", True, "undo"),
    (["ctrlKey"], "Z", "page", True, "undo"),   # caps lock
    (["ctrlKey", "shiftKey"], "Z", "page", True, "redo"), (["ctrlKey"], "y", "page", True, "redo"),
    ([], "z", "page", True, ""), (["ctrlKey"], "c", "page", True, ""), (["ctrlKey", "altKey"], "z", "page", True, ""),
    (["ctrlKey"], "z", "text field", True, ""), (["ctrlKey"], "y", "text field", True, ""),
    (["ctrlKey"], "z", "page", False, ""), (["ctrlKey"], "z", "text field", False, ""),
]


@pytest.mark.skipif(shutil.which("node") is None, reason="node not on PATH")
def test_what_a_key_press_does(tmp_path):
    html = BUILDER.read_text()
    code = re.search(r"^function tableUndoKey\([\s\S]*?^}", html, re.M).group(0)
    script = tmp_path / "keys.js"
    script.write_text(code + f"""
const presses = {json.dumps(PRESSES)};
console.log(JSON.stringify(presses.map(([held, key, where, shown]) => {{
  const e = {{ key, target: {{ closest: () => where === "text field" ? {{}} : null }} }};
  held.forEach(k => {{ e[k] = true; }});
  return tableUndoKey(e, shown);
}})));""")
    proc = subprocess.run(["node", str(script)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert json.loads(proc.stdout) == [p[-1] for p in PRESSES]


def test_the_table_library_leaves_the_keys_to_it():
    """Tabulator binds the same keys: both would act on one press."""
    assert re.search(r"new Tabulator\([\s\S]{0,400}?keybindings: \{ undo: false, redo: false \}", BUILDER.read_text())
