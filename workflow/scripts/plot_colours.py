"""Sample colours for all-replicates plots: one hue per sample, a shade per replicate.

Plots colour samples from tab20 in plot order, so neighbours are the dark and
light halves of one hue (blue, light blue, orange, light orange, ...). Shading a
sample's replicates there would make them drift toward the neighbouring sample.
Under plot_allreps each sample takes a tab10 hue instead (the dark half of each
tab20 pair) and its replicates lightness steps of it: the first replicate the
hue itself, then lighter, darker, lighter again, ... (`replicate_shades`).

The shades are kept only if every one of them is closer to its own sample's
colour than to any colour of another sample, and the shades of one sample are
far enough apart to tell (CIE76 distance in CIELAB, `delta_e`). Otherwise, or
past 10 samples, every replicate takes its sample's colour (None is returned
and the caller keeps tab20): a sample's replicates are then drawn alike.
"""

import colorsys

TAB10 = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
         "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]

# Lightness steps tried per sample, widest first: replicate k > 0 moves by
# ceil(k / 2) * step, lighter for odd k and darker for even k. A sample whose
# shades come too near another sample's colours takes the next, narrower step.
STEPS = (0.15, 0.12, 0.10, 0.08, 0.06)
MIN_OWN_DISTANCE = 6.0      # ΔE between two shades of one sample
L_BOUNDS = (0.12, 0.88)     # HLS lightness kept off black and white


def _hex_to_rgb(c):
    return tuple(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))


def _rgb_to_hex(rgb):
    return "#" + "".join(f"{min(255, max(0, int(round(v * 255)))):02x}" for v in rgb)


def _lab(c):
    def lin(v):
        return v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4
    r, g, b = (lin(v) for v in _hex_to_rgb(c))
    x = (0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047
    y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    z = (0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883

    def f(t):
        return t ** (1 / 3) if t > 0.008856 else 7.787 * t + 16 / 116
    fx, fy, fz = f(x), f(y), f(z)
    return 116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)


def delta_e(a, b):
    """CIE76 colour distance between two hex colours."""
    la, lb = _lab(a), _lab(b)
    return sum((p - q) ** 2 for p, q in zip(la, lb)) ** 0.5


def shade(colour, k, step):
    """Replicate k's shade of a colour (k = 0: the colour itself)."""
    if k == 0:
        return colour
    h, l, s = colorsys.rgb_to_hls(*_hex_to_rgb(colour))
    d = ((k + 1) // 2) * step * (1 if k % 2 else -1)
    l2 = l + d
    if not L_BOUNDS[0] <= l2 <= L_BOUNDS[1]:
        return None
    return _rgb_to_hex(colorsys.hls_to_rgb(h, l2, s))


def _bad_samples(colours):
    """The samples whose shades fail: a shade missing (lightness out of
    bounds), two shades of the sample closer than MIN_OWN_DISTANCE, or a shade
    no nearer its own sample's colour than to some colour of another sample
    (both samples of such a pair are returned)."""
    bad = set()
    for sample, own in colours.items():
        if any(c is None for c in own):
            bad.add(sample)
            continue
        if any(delta_e(a, b) < MIN_OWN_DISTANCE
               for i, a in enumerate(own) for b in own[i + 1:]):
            bad.add(sample)
        for c in own[1:]:
            to_own = delta_e(c, own[0])
            for s, cs in colours.items():
                if s != sample and any(o is not None and delta_e(c, o) <= to_own for o in cs):
                    bad.update((sample, s))
    return bad


def replicate_shades(sample_reps):
    """{(sample, replicate): colour} for samples in colour order, each with its
    replicate ids in order ([(sample, [rep, ...]), ...]), or None when the
    shades can't keep replicates nearer their own sample than any other (or
    there are more samples than tab10 hues)."""
    if not sample_reps or len(sample_reps) > len(TAB10):
        return None
    base = {s: TAB10[i] for i, (s, _) in enumerate(sample_reps)}
    nreps = {s: len(reps) for s, reps in sample_reps}
    step = {s: 0 for s in base}

    def colours():
        return {s: [shade(base[s], k, STEPS[step[s]]) for k in range(nreps[s])] for s in base}

    current = colours()
    bad = _bad_samples(current)
    while bad:
        for s in bad:
            # A sample with one replicate has no shade to narrow.
            if nreps[s] > 1:
                step[s] += 1
                if step[s] == len(STEPS):
                    return None
        if all(nreps[s] < 2 for s in bad):
            return None
        current = colours()
        bad = _bad_samples(current)
    return {(s, r): current[s][k] for s, reps in sample_reps for k, r in enumerate(reps)}


# --- browser track colours ----------------------------------------------------

# Annotation tracks of the browser, as R_browser_plot.R drew them before
# browser_colors: genes outlined black and filled grey, TEs in light green with
# Gviz's default outline.
BROWSER_ANNOTATION_DEFAULTS = {"genes": {"line": "black", "fill": "grey60"},
                               "TEs": {"line": "darkgray", "fill": "lightgreen"}}


# Default line colours of the browser's data tracks, one per mark of the
# genome: Set2 (the colours the browser always drew), then Dark2, its hues
# darker, so up to 16 marks get colours of their own before any repeats.
# The palettes a browser_colors `default` entry may name
# (browser_palettes.json, from dev/gen_browser_palettes.py).
def _browser_palettes():
    import json
    import os
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "browser_palettes.json")
    with open(path) as fh:
        return json.load(fh)["palettes"]


BROWSER_PALETTES = _browser_palettes()
BROWSER_DEFAULT_PALETTE = "Set2_Dark2"
BROWSER_TRACK_PALETTE = BROWSER_PALETTES[BROWSER_DEFAULT_PALETTE]


def browser_track_palette(marks, palette=None):
    """{mark: hex} over `marks`, the genome's marks in the browser's order:
    `palette` (a list of hex, the browser_colors `default` entry) or
    BROWSER_TRACK_PALETTE in turn, repeating past its end."""
    pal = palette or BROWSER_TRACK_PALETTE
    return {m: pal[i % len(pal)] for i, m in enumerate(marks)}


def lighter(colour, factor):
    """A hex colour (#rrggbb or #rrggbbaa) with its HLS lightness times
    `factor`, capped at 0.9 but never below the colour's own (a colour
    lighter than 0.9 is kept as it is, not darkened); an alpha is kept."""
    r, g, b = _hex_to_rgb(colour)
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    rr, gg, bb = colorsys.hls_to_rgb(h, max(l, min(0.9, l * factor)), s)
    out = f"#{int(rr * 255 + .5):02x}{int(gg * 255 + .5):02x}{int(bb * 255 + .5):02x}"
    return out + colour[7:9] if len(colour) == 9 else out


def track_colours(entry, default_line, same_below):
    """(line, fill above, fill below) of one browser data track.

    `entry` is the track's browser_colors entry ({field: hex}, maybe empty)
    and `default_line` its mark's palette colour. A field the entry leaves out
    is derived as before browser_colors: the line is the palette colour, the
    fill above it a shade lighter, the fill below lighter still -- or the fill
    above when `same_below` (RNA and sRNA, whose minus strand is drawn below
    the baseline) or when the entry gives a fill but no fill_below."""
    line = entry.get("line") or default_line
    fill = entry.get("fill") or lighter(line, 1.1)
    if entry.get("fill_below"):
        below = entry["fill_below"]
    elif entry.get("fill") or same_below:
        below = fill
    else:
        below = lighter(line, 1.4)
    return line, fill, below


def annotation_colours(spec):
    """{track: {"line", "fill"}} of the browser's genes and TEs tracks: the
    browser_colors entry of each (`spec` from browser_colors_spec), field by
    field over BROWSER_ANNOTATION_DEFAULTS."""
    return {track: {**defaults, **(spec.get(track) or {})}
            for track, defaults in BROWSER_ANNOTATION_DEFAULTS.items()}
