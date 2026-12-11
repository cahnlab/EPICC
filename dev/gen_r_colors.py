#!/usr/bin/env python3
"""Write workflow/scripts/r_colors.json: R's colour names (`colors()`) as hex.

`browser_colors` entries may name a colour the R way (darkgreen, grey60,
"dark green", Red: R ignores case and spaces). config_validation.py checks the
names against this table and turns each into hex, which the browser's fills are
derived from (plot_colours.lighter) and which the browser rule hands to Gviz;
the builder embeds the same names (tools/epicc-builder.html, rColorHex), kept
in step by tests/unit/test_browser_colors.py.

Run with any Rscript on PATH (the epicc-test env has one):
  python dev/gen_r_colors.py
"""

import json
import subprocess
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "r_colors.json"

R_CODE = r"""
n <- colors()
m <- col2rgb(n)
cat(R.version.string, "\n")
cat(sprintf("%s\t#%02x%02x%02x\n", n, m[1, ], m[2, ], m[3, ]), sep = "")
"""


def main():
    out = subprocess.run(["Rscript", "-e", R_CODE], check=True, capture_output=True,
                         text=True).stdout.splitlines()
    version, rows = out[0].strip(), out[1:]
    colours = dict(row.split("\t") for row in rows if row)
    source = f"{version}, colors() and col2rgb(); regenerate with dev/gen_r_colors.py"
    # One colour per line, so a regenerated table diffs by colour.
    lines = [f"  {json.dumps(n)}: {json.dumps(colours[n])}" for n in colours]
    OUT.write_text("{\n" + f'"_source": {json.dumps(source)},\n"colors": {{\n'
                   + ",\n".join(lines) + "\n}\n}\n")
    print(f"{len(colours)} colours -> {OUT}")


if __name__ == "__main__":
    main()
