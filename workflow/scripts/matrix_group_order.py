#!/usr/bin/env python3
"""Put the region groups of a computeMatrix matrix in order and name them.

merging_matrix rbinds the strand passes of a target (plus, minus, nostrand),
whose groups are named g1, g2, ... and g1_nostrand, ... (target_regions.py).
rbind merges groups that share a name and lists them in order of first
appearance, so a group with no plus-strand region would land after the others
(the plus matrix lacks it). This writes the groups in the order the target
files were given (target_regions.group_renames), each group's rows as rbind
left them, and renames each to its region label, so a label change reruns
this step and not computeMatrix. A name not in the matrix is skipped; a
matrix group missing from the order is an error.

Rows are streamed: when the groups are already in order only the header
changes, and otherwise each group is spooled to its own temporary file. A
matrix whose groups and names need no change is copied as it is.

The matrix may have no region at all (computeMatrix --skipZeros can drop
every one), which merging_matrix refuses with the reason.

Usage: matrix_group_order.py IN.gz OUT.gz NAME=LABEL [NAME=LABEL ...]
       matrix_group_order.py --name IN.gz OUT.gz NAME [NAME ...]
           name the groups, in the matrix's order (one matrix of one pass)
       matrix_group_order.py --with-regions IN.gz [IN.gz ...]
           print the matrices that have a region
"""

import gzip
import json
import os
import shutil
import sys
import tempfile


def _header(src):
    with gzip.open(src, "rt") as fh:
        return json.loads(fh.readline().lstrip("@"))


def reorder(src, dst, renames):
    """renames: [(name in the matrix, region label)] in the order wanted."""
    renames = list(renames)
    header = _header(src)
    names = header["group_labels"]
    bounds = header["group_boundaries"]
    wanted = [n for n, _ in renames]
    missing = [n for n in names if n not in wanted]
    if missing:
        raise ValueError("matrix groups not in the target's group order: " + ", ".join(missing))
    label_of = dict(renames)
    new_names = [n for n in wanted if n in names]
    sizes = {n: bounds[i + 1] - bounds[i] for i, n in enumerate(names)}
    new_labels = [label_of[n] for n in new_names]
    if new_names == names and new_labels == names:
        shutil.copyfile(src, dst)
        return
    new_bounds = [0]
    for n in new_names:
        new_bounds.append(new_bounds[-1] + sizes[n])
    header["group_labels"] = new_labels
    header["group_boundaries"] = new_bounds
    with gzip.open(src, "rt") as fh, gzip.open(dst, "wt") as out:
        fh.readline()
        out.write("@" + json.dumps(header, separators=(",", ":")) + "\n")
        if new_names == names:
            shutil.copyfileobj(fh, out)
            return
        with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(dst))) as tmp:
            spool = {}
            for i, n in enumerate(names):
                path = os.path.join(tmp, f"{i}.txt")
                with open(path, "w") as part:
                    for _ in range(sizes[n]):
                        part.write(fh.readline())
                spool[n] = path
            for n in new_names:
                with open(spool[n]) as part:
                    shutil.copyfileobj(part, out)


def name_groups(src, dst, names):
    """`names` for the groups of the matrix, in its order."""
    header = _header(src)
    if len(names) != len(header["group_labels"]):
        raise ValueError(f"{len(names)} names for {len(header['group_labels'])} matrix groups")
    header["group_labels"] = names
    with gzip.open(src, "rt") as fh, gzip.open(dst, "wt") as out:
        fh.readline()
        out.write("@" + json.dumps(header, separators=(",", ":")) + "\n")
        shutil.copyfileobj(fh, out)


def has_regions(src):
    return _header(src)["group_boundaries"][-1] > 0


def main(argv):
    if argv[:1] == ["--name"] and len(argv) >= 4:
        name_groups(argv[1], argv[2], argv[3:])
        return 0
    if argv[:1] == ["--with-regions"]:
        for path in filter(has_regions, argv[1:]):
            print(path)
        return 0
    if len(argv) < 3:
        print(__doc__, file=sys.stderr)
        return 2
    renames = []
    for item in argv[2:]:
        name, eq, label = item.partition("=")
        if not eq:
            print(f"ERROR: expected NAME=LABEL, got {item!r}", file=sys.stderr)
            return 2
        renames.append((name, label))
    if not has_regions(argv[0]):
        print("[X] No region has any signal in these samples (computeMatrix --skipZeros, in base of the "
              "heatmap options, leaves out regions without any), so there is nothing to plot. Check that the "
              "regions are on chromosomes the samples have reads on.", file=sys.stderr)
        return 1
    reorder(argv[0], argv[1], renames)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
