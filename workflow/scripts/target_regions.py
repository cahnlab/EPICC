#!/usr/bin/env python3
"""Region groups of a heatmap / profile target, one BED per group and strand pass.

A matrix target is one BED file, or several (`epicc output --plot-type heatmap
--input-file a.bed,b.bed`, a list in `heatmap_target_file`), each of which
becomes one region group of the matrix, in the order given. Comment lines --
`#...`, and the UCSC `track` and `browser` lines -- are dropped wherever they
are: deeptools 4 refuses them ("BED file doesn't have 3, 6 or 12 fields"),
where deeptools 3 read a `#` line as the end of a region group. A first data
line that is not BED (a column header) is dropped too, as has_header says, and
a Windows line ending is read as a plain one.

Groups are named twice. In the matrices of the strand passes, group i is `gi`
(and `gi_nostrand`), so the slow computeMatrix step never takes a name; when
merging_matrix puts the passes together it renames them to their region labels
(`group_labels`: the target's name for a single file, else each file's name,
or `heatmap_target_labels` / `epicc output --region-labels` when given). A
new label then reruns the merge and the plots, not computeMatrix.

making_stranded_matrix_on_targetfile runs computeMatrix once per strand pass
(`passes`): `unstranded` takes every region, `plus` / `minus` the regions of
that strand, `nostrand` the rest ('.', '?', or no strand column), which have
no sense strand. For a pass, `split` writes one BED per group that has
regions in it and prints `path<TAB>label` per file, in group order, for
computeMatrix's -R list and the relabel that follows; the nostrand group of a
file that also has stranded regions is labelled `<label>_nostrand`, so it
stays a group of its own when merging_matrix rbinds the passes (plus and minus
share the label and fold into one group); a file with no stranded region at
all keeps its own label. Every row of a written file has six columns, or
twelve when every region of its target file has twelve (BED12: the exon
blocks a --metagene matrix reads); computeMatrix takes 3, 6 or 12, one count
per file. A strand other than '+', '-' or '.' becomes '.', which
computeMatrix accepts (GFF3's '?' panicked it).

Usage:
  target_regions.py header FILE                 -> yes | no
  target_regions.py strands FILE HEADER         -> plus minus nostrand (present)
  target_regions.py split PASS OUTDIR FILE HEADER LABEL [FILE HEADER LABEL ...]
"""

import gzip
import os
import sys

PASSES = ("unstranded", "plus", "minus", "nostrand")
_EXTENSIONS = (".gz", ".bed", ".txt", ".tsv", ".bed6", ".bed12")


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def is_comment(line):
    """A blank, `#`, `track` or `browser` line."""
    s = line.strip()
    if not s or s.startswith("#"):
        return True
    return s.split(None, 1)[0] in ("track", "browser")


def header_flag(path):
    """"yes" when the first non-comment line is not a BED row (a column header)."""
    with _open(path) as fh:
        for line in fh:
            if is_comment(line):
                continue
            cols = line.rstrip("\r\n").split("\t")
            try:
                return "no" if int(cols[1]) >= 0 and int(cols[2]) >= 0 else "yes"
            except (ValueError, IndexError):
                return "yes"
    return "no"


def data_rows(path, header):
    """The region rows of a target file, split on tabs: comments dropped, and
    the first remaining line when `header` is "yes"."""
    skip = header == "yes"
    with _open(path) as fh:
        for line in fh:
            if is_comment(line):
                continue
            if skip:
                skip = False
                continue
            yield line.rstrip("\r\n").split("\t")


def strand_class(cols):
    s = cols[5] if len(cols) >= 6 else ""
    return "plus" if s == "+" else "minus" if s == "-" else "nostrand"


def strand_classes(path, header):
    """The strand classes (plus, minus, nostrand) a file's regions fall in."""
    found = set()
    for cols in data_rows(path, header):
        found.add(strand_class(cols))
        if len(found) == 3:
            break
    return [c for c in ("plus", "minus", "nostrand") if c in found]


def passes(class_lists, stranded=True):
    """The computeMatrix passes of a target, from the strand classes of each of
    its files: `unstranded` when stranded heatmaps are off or no region has a
    strand; otherwise plus and/or minus, and nostrand when some region (of any
    file) has none. The unstranded pass carries other columns (both strands of
    a stranded track) than the plus/minus ones, so one matrix never mixes them:
    a file with no strand at all joins a stranded target as nostrand regions."""
    found = set().union(*map(set, class_lists)) if class_lists else set()
    unknown = found - {"plus", "minus", "nostrand"}
    if unknown:
        # target_strand_classes (combined_analysis.smk) works the classes out
        # again from a strand check it can't read, so this is a bug.
        raise ValueError("unknown strand class(es) " + ", ".join(sorted(unknown)))
    if not stranded or not found & {"plus", "minus"}:
        return ["unstranded"]
    return [p for p in ("plus", "minus", "nostrand") if p in found]


def group_label(path):
    """A file's group label: its name without directory or extensions."""
    name = os.path.basename(str(path))
    changed = True
    while changed:
        changed = False
        for ext in _EXTENSIONS:
            if name.lower().endswith(ext) and len(name) > len(ext):
                name = name[: -len(ext)]
                changed = True
    return name or "regions"


LABEL_OPTION = "heatmap_target_labels (epicc output --region-labels)"


def check_labels(labels, given=False):
    """Region labels must be non-empty, one line, without a comma (the
    separator of --region-labels and of the builder's field), unique, and none
    may be another's `<label>_nostrand` group (rbind would fold the two).
    `given`: the labels were set (heatmap_target_labels), so the fix is to
    change them; else they are the files' names."""
    fix = ("Give each group its own label." if given
           else f"Rename a file or set {LABEL_OPTION}.")
    for lab in labels:
        if not isinstance(lab, str) or not lab.strip() or any(c in lab for c in "\t\n\r"):
            raise ValueError(f"Region labels must be non-empty text on one line, got {lab!r}.")
        if "," in lab:
            raise ValueError(f"Region labels can't contain a comma, got {lab!r}.")
    dup = sorted({lab for lab in labels if labels.count(lab) > 1})
    if dup:
        raise ValueError("Region groups would share a name: " + ", ".join(dup) + ". " + fix)
    clash = sorted(lab for lab in labels if any(lab == f"{o}_nostrand" for o in labels))
    if clash:
        raise ValueError("Region labels would share a name with another group's "
                         "strandless regions ('<label>_nostrand'): " + ", ".join(clash)
                         + ". " + fix)


def group_labels(paths, target_name, labels=None):
    """One region label per target file: `labels` when given (one per file),
    else the target's name for a single file (the group label every matrix had
    before) and each file's name for several. Checked by check_labels."""
    paths = list(paths)
    given = bool(labels)
    if labels:
        labels = [str(x) for x in labels]
        if len(labels) != len(paths):
            raise ValueError(f"{len(labels)} region label(s) for {len(paths)} target "
                             f"file(s): give one per file ({LABEL_OPTION}).")
    elif len(paths) == 1:
        labels = [target_name]
    else:
        labels = [group_label(p) for p in paths]
    check_labels(labels, given=given)
    return labels


def internal_labels(n):
    """The group names of the per-pass matrices: g1, g2, ... (see the top)."""
    return [f"g{i}" for i in range(1, n + 1)]


def group_order(labels, stranded_passes, class_lists=None):
    """The region groups of the merged matrix, in order: each file's group,
    then its nostrand group when that pass ran. `class_lists` (strand_classes
    per file) marks the files with no stranded region, whose nostrand regions
    keep the file's own label."""
    out = []
    for i, lab in enumerate(labels):
        classes = class_lists[i] if class_lists is not None else ["plus"]
        oriented = bool(set(classes) & {"plus", "minus"})
        if oriented or "nostrand" not in stranded_passes:
            out.append(lab)
        if "nostrand" in stranded_passes:
            out.append(f"{lab}_nostrand" if oriented else lab)
    return out


def group_renames(labels, stranded_passes, class_lists=None):
    """[(internal name, region label)] of the merged matrix's groups, in order."""
    internal = group_order(internal_labels(len(labels)), stranded_passes, class_lists)
    return list(zip(internal, group_order(labels, stranded_passes, class_lists)))


def _bed6(cols, width=6):
    """Six columns: name '.', score '0' and strand '.' where missing; or the
    first twelve (width 12, a BED12 row)."""
    if width == 12:
        cols = cols[:12]
    else:
        cols = cols[:6] + [".", "0", "."][max(len(cols), 3) - 3:]
    if cols[3] == "":
        cols[3] = "."
    return cols


def split(pass_name, outdir, groups, err=sys.stderr):
    """Write one BED per group with regions in this pass; return
    [(path, label)] in group order."""
    if pass_name not in PASSES:
        raise ValueError(f"unknown strand pass {pass_name!r}")
    os.makedirs(outdir, exist_ok=True)
    out = []
    fixed = 0
    for i, (path, header, label) in enumerate(groups, start=1):
        rows = []
        oriented = False
        bed12 = True     # every region of the file has 12 columns
        for cols in data_rows(path, header):
            bed12 = bed12 and len(cols) >= 12
            cls = strand_class(cols)
            oriented = oriented or cls != "nostrand"
            if pass_name != "unstranded" and cls != pass_name:
                continue
            rows.append(cols)
        if not rows:
            continue
        rows = [_bed6(cols, 12 if bed12 else 6) for cols in rows]
        for cols in rows:
            if cols[5] not in ("+", "-", "."):
                cols[5] = "."
                fixed += 1
        bed = os.path.join(outdir, f"group{i}.bed")
        with open(bed, "w") as fh:
            for cols in rows:
                fh.write("\t".join(cols) + "\n")
        out.append((bed, f"{label}_nostrand" if pass_name == "nostrand" and oriented else label))
    if fixed:
        print(f"WARNING: {fixed} region(s) had an unaccepted strand character in "
              "column 6; replaced with a dot", file=err)
    return out


def _read_flag(header):
    """HEADER as given: a has_header output file, or yes/no itself."""
    if header in ("yes", "no"):
        return header
    with open(header) as fh:
        return fh.read().strip()


def main(argv):
    if len(argv) >= 2 and argv[0] == "header":
        print(header_flag(argv[1]))
        return 0
    if len(argv) == 3 and argv[0] == "strands":
        print(" ".join(strand_classes(argv[1], _read_flag(argv[2]))))
        return 0
    if len(argv) >= 6 and argv[0] == "split" and (len(argv) - 3) % 3 == 0:
        triples = [(argv[i], _read_flag(argv[i + 1]), argv[i + 2]) for i in range(3, len(argv), 3)]
        out = split(argv[1], argv[2], triples)
        if not out:
            print(f"ERROR: no region in the {argv[1]} pass of "
                  + ", ".join(t[0] for t in triples), file=sys.stderr)
            return 1
        for bed, label in out:
            print(f"{bed}\t{label}")
        return 0
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
