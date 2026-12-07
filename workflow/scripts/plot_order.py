"""Column order of the heatmaps, profiles and browsers (`plot_order`).

    plot_order:
      group_by: mark          # mark | sample
      samples: alphabetical   # alphabetical | sheet | {factor: [level, ...], ...}
      marks: default          # default | sheet | [mark, ...]

`group_by: mark` puts every sample of one mark side by side, the marks one
after the other; `sample` puts every mark of one sample side by side, a
sample here being its Levels (WT leaf), whatever the assays that profile it.
`samples` orders the samples: `alphabetical` is the order the pipeline has
always used (the sample sheet sorted by Assay, then Levels); `sheet` is the
order of each sample's first row in the sample sheet; a mapping gives, per
factor, the order of its levels, the first factor sorting first. Levels a list
leaves out go after the listed ones, alphabetically, and factors the mapping
leaves out break ties in the alphabetical order. `marks` orders the marks:
`default` is ChIP marks, ATAC, RNA, sRNA, mC (alphabetical within each);
`sheet` is the order of each mark's first row in the sheet (sRNA sizes and
mC contexts in their default order); a list names marks (`H3K9me2`, `ATAC`,
`RNAseq`, `RAMPAGE`, `sRNA_24nt`, `mCG`, ...) or a whole family (`ChIP`,
`RNA`, `sRNA`, `mC`), a mark named itself taking its own place before its
family's. Marks the list leaves out follow in the default order; names no
sample has are ignored, so one list can serve several sample sheets.

Plot order is cosmetic: matrices and browser extractions keep a fixed column
order and the plot rules reorder from the display table, so a change reruns
plots only. Stdlib only, so it loads in the Snakefile and in the unit tests.
"""

GROUP_BY = ("mark", "sample")
SAMPLE_MODES = ("alphabetical", "sheet")
MARK_MODES = ("default", "sheet")
# Default mark order by family, as _plot_columns has always drawn it.
FAMILIES = ("ChIP", "ATAC", "RNA", "sRNA", "mC")
DEFAULT = {"group_by": "mark", "samples": "alphabetical", "marks": "default"}


def _is_name(value):
    return isinstance(value, str) and value.strip() != ""


def plot_order_spec(config):
    """`plot_order` checked and normalized:
    {"group_by": str, "samples": str | [(factor, [level, ...]), ...],
     "marks": str | [name, ...]}. Missing keys take DEFAULT, so a config
    without `plot_order` gives the order plots have always had. Raises
    ValueError naming the key at fault."""
    value = config.get("plot_order")
    if value is None:
        return dict(DEFAULT)
    if not isinstance(value, dict):
        raise ValueError(f"plot_order must be a mapping (group_by, samples, marks); got {value!r}")
    unknown = sorted(set(value) - set(DEFAULT))
    if unknown:
        raise ValueError(f"plot_order: unknown key(s) {', '.join(unknown)}; "
                         f"use {', '.join(DEFAULT)}")
    spec = dict(DEFAULT)

    group_by = value.get("group_by")
    if group_by is not None:
        if group_by not in GROUP_BY:
            raise ValueError(f"plot_order.group_by must be one of {', '.join(GROUP_BY)}; got {group_by!r}")
        spec["group_by"] = group_by

    samples = value.get("samples")
    if samples is not None:
        if isinstance(samples, str):
            if samples not in SAMPLE_MODES:
                raise ValueError(
                    f"plot_order.samples must be {' or '.join(SAMPLE_MODES)}, or a mapping "
                    f"from factor to its levels in order; got {samples!r}")
            spec["samples"] = samples
        elif isinstance(samples, dict):
            factors = []
            for factor, levels in samples.items():
                if not _is_name(factor):
                    raise ValueError(f"plot_order.samples: factor names must be text; got {factor!r}")
                if isinstance(levels, str) or not isinstance(levels, (list, tuple)):
                    raise ValueError(
                        f"plot_order.samples.{factor} must be a list of its levels in order; got {levels!r}")
                # YAML reads 01 as 1, 1.10 as 1.1 and yes as True: such a
                # level would never match the Levels text, so ask for quotes.
                bad = [level for level in levels if not _is_name(level)]
                if bad:
                    raise ValueError(
                        f"plot_order.samples.{factor}: {', '.join(map(repr, bad))} is not text; quote "
                        f"each level as it is written in the sample sheet (e.g. \"01\", \"yes\")")
                levels = [level.strip() for level in levels]
                dup = sorted({lv for lv in levels if levels.count(lv) > 1})
                if dup:
                    raise ValueError(f"plot_order.samples.{factor} lists {', '.join(dup)} more than once")
                factors.append((str(factor).strip(), levels))
            spec["samples"] = factors
        else:
            raise ValueError(
                f"plot_order.samples must be {' or '.join(SAMPLE_MODES)}, or a mapping from "
                f"factor to its levels in order; got {samples!r}")

    marks = value.get("marks")
    if marks is not None:
        if isinstance(marks, str):
            if marks not in MARK_MODES:
                raise ValueError(f"plot_order.marks must be {' or '.join(MARK_MODES)}, "
                                 f"or a list of marks; got {marks!r}")
            spec["marks"] = marks
        elif isinstance(marks, (list, tuple)) and all(_is_name(m) for m in marks):
            names = [m.strip() for m in marks]
            dup = sorted({m for m in names if names.count(m) > 1})
            if dup:
                raise ValueError(f"plot_order.marks lists {', '.join(dup)} more than once")
            spec["marks"] = names
        else:
            raise ValueError(f"plot_order.marks must be {' or '.join(MARK_MODES)}, "
                             f"or a list of marks; got {marks!r}")
    return spec


def plot_order_warnings(spec, factors):
    """Factors `plot_order.samples` names that no sample has (likely a typo:
    they order nothing). `factors` is the sample sheet's factor names."""
    if not isinstance(spec["samples"], list):
        return []
    known = set(factors)
    return [f"plot_order.samples.{f} names no factor of the sample sheet "
            f"({', '.join(sorted(known)) or 'none'}); it is ignored"
            for f, _ in spec["samples"] if f not in known]


def _parse_levels(levels):
    out = {}
    for pair in str(levels or "").split(","):
        if ":" in pair:
            f, v = pair.split(":", 1)
            out[f.strip()] = v.strip()
    return out


def sample_keys(rows, spec):
    """Sort keys of each analysis sample. `rows`: (name, levels, sheet_row) in
    the pipeline's own (alphabetical) order. Returns {name: (levels_key,
    key)}: `key` orders analysis samples (within a mark), `levels_key` orders
    the biological samples, the Levels, which `group_by: sample` keeps
    together. Keys of one spec compare with each other."""
    mode = spec["samples"]
    first_row = {}
    for pos, (_, levels, sheet_row) in enumerate(rows):
        row = sheet_row if sheet_row is not None else pos
        first_row[levels] = min(first_row.get(levels, row), row)
    keys = {}
    for pos, (name, levels, sheet_row) in enumerate(rows):
        if mode == "alphabetical":
            levels_key, key = (levels,), (pos,)
        elif mode == "sheet":
            levels_key = (first_row[levels],)
            key = (sheet_row if sheet_row is not None else pos, pos)
        else:
            parsed = _parse_levels(levels)
            parts = []
            for factor, order in mode:
                level = parsed.get(factor, "")
                parts.append((order.index(level), "") if level in order else (len(order), level))
            levels_key = (tuple(parts), levels)
            key = (tuple(parts), pos)
        keys.setdefault(name, (levels_key, key))
    return keys


def default_mark_key(family, mark):
    return (FAMILIES.index(family) if family in FAMILIES else len(FAMILIES), mark)


def mark_key(family, mark, spec, first_row=None):
    """Sort key of one mark. `family`: ChIP, ATAC, RNA, sRNA or mC.
    `first_row`: {mark: sheet row of its first sample}, for `marks: sheet`."""
    mode = spec["marks"]
    base = default_mark_key(family, mark)
    if mode == "default":
        return (0, base)
    if mode == "sheet":
        row = (first_row or {}).get(mark)
        return (row if row is not None else float("inf"), base)
    if mark in mode:
        return (mode.index(mark), base)
    if family in mode:
        return (mode.index(family), base)
    return (len(mode), base)


def column_key(entry, spec, s_keys, first_row=None):
    """Plot sort key of one plotted column. `entry` carries `name` (its
    analysis sample), `family`, `mark`, `rep` (replicate position) and
    `strand` (0 plus or unstranded, 1 minus). The key does not depend on
    which strand pass built the column, so columns shared by the stranded and
    unstranded matrices sort the same in both."""
    levels_key, s = s_keys[entry["name"]]
    m = mark_key(entry["family"], entry["mark"], spec, first_row)
    if spec["group_by"] == "sample":
        return (levels_key, m, s, entry["rep"], entry["strand"])
    return (m, s, entry["rep"], entry["strand"])


def colour_order(rows, labels, spec, s_keys):
    """levels_label values in the order their palette colours are handed out:
    alphabetical under `samples: alphabetical` (as before), else by the first
    sample of each in plot order. `rows`/`labels`: analysis names and their
    levels_label, for every analysis sample of the genome, so a sample keeps
    one colour in every plot of a run."""
    if spec["samples"] == "alphabetical":
        return sorted(set(labels))
    out = []
    for _, label in sorted(zip(rows, labels), key=lambda nl: s_keys[nl[0]][1]):
        if label not in out:
            out.append(label)
    return out
