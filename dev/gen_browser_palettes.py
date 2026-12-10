#!/usr/bin/env python3
"""Write workflow/scripts/browser_palettes.json: the categorical palettes a
browser_colors `default` entry may name, from matplotlib's qualitative maps,
plus Set2_Dark2 (Set2 then Dark2), the browsers' default.

Run with an interpreter that has matplotlib (the epicc-test env here):
    python dev/gen_browser_palettes.py
"""
import json
from pathlib import Path

import matplotlib
from matplotlib import colors as mc

NAMES = ["tab10", "tab20", "tab20b", "tab20c", "Set1", "Set2", "Set3", "Dark2",
         "Paired", "Accent", "Pastel1", "Pastel2"]

pal = {n: [mc.to_hex(c) for c in matplotlib.colormaps[n].colors] for n in NAMES}
out = {"_source": f"matplotlib {matplotlib.__version__} qualitative maps; regenerate with "
                  "dev/gen_browser_palettes.py",
       "palettes": {"Set2_Dark2": pal["Set2"] + pal["Dark2"], **pal}}
path = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "browser_palettes.json"
path.write_text(json.dumps(out, indent=1) + "\n")
print(f"wrote {path}")
