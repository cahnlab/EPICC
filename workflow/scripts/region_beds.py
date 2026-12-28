#!/usr/bin/env python3
"""The six-column BED files EPICC makes from a genome's annotation.

    region_beds.py genes GFF CHROM_SIZES PROTEIN_CODING_OUT ALL_OUT
    region_beds.py tes SOURCE OUT

genes: the genes of the GFF, column 4 holding its attributes, in the order of
chrom.sizes. All: every type with "gene" in it. Protein coding: those with a
coding sequence (a CDS line under them), whatever their type, pseudogenes
aside; in an annotation that gives no gene a CDS, those of type `gene` or
`protein_coding_gene`. Genes on a sequence the genome doesn't have are left
out, with a warning, as bedtools and deeptools refuse them; an annotation with
no gene on the genome is an error.

tes: a BED or GFF3 file (gzipped or not, told by its content) as BED6. Of a
BED, the first six columns, without comment, track and header lines, 0 for a
score that isn't a number and '.' for a strand that isn't + or -. Of a GFF3,
the name is the ID attribute (TE_<line> without one).

Columns are separated by tabs: a source, a name or attributes may hold spaces.
Letters outside ASCII are transliterated (to_ascii.py): deeptools refuses them.
"""

import gzip
import re
import sys

from to_ascii import to_ascii

BED_SKIPPED = re.compile(r"\s*(#|$)|(track|browser)(\s|$)")
# types with "gene" in them that are no protein-coding gene, even with a CDS
# (a V_gene_segment is under its gene, which is one)
NOT_CODING = re.compile(r"pseudogen|gene_group|gene_segment")


def lines_of(path):
    """The lines of a text file, gzipped or not, without their line ends."""
    with open(path, "rb") as fh:
        gzipped = fh.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            yield line.rstrip("\r\n")


def attribute(attributes, key):
    """A GFF3 attribute's value, or None. Not one whose name ends in the key
    (sequence_ID=)."""
    m = re.search(rf"(?:^|;)\s*{key}=([^;]*)", attributes)
    return m.group(1).strip() or None if m else None


def feature(cols):
    """(chrom, start0, end, strand) of a GFF line's columns, or None when it
    has no usable coordinates (a FASTA section, a damaged line)."""
    if len(cols) < 9 or not (cols[3].isdigit() and cols[4].isdigit()):
        return None
    start, end = max(int(cols[3]) - 1, 0), int(cols[4])
    return (cols[0], start, end, cols[6] if cols[6] in ("+", "-") else ".") if start < end else None


def with_a_cds(parents, cds_parents):
    """The IDs of every feature above a CDS. A CDS may name several parents,
    some of them not in the file (TAIR10: a transcript and its protein)."""
    above, todo = set(), list(cds_parents)
    while todo:
        name = todo.pop()
        if name not in above:
            above.add(name)
            todo.extend(parents.get(name, ()))
    return above


def genes(gff, sizes):
    """(rows, missing, coding): rows (chrom, start, end, attributes, strand,
    type, ID) of the genes on the genome, sorted; missing, {sequence: number
    of genes} of those it lacks; coding, the IDs of the protein-coding genes of
    the whole annotation, those the genome lacks included. Lines with the same
    attributes get ";copy=2", ";copy=3", since steps downstream need the
    regions to have different names."""
    rank = {line.split("\t")[0]: i for i, line in enumerate(lines_of(sizes)) if line.strip()}
    rows, missing, copies = [], {}, {}
    parents, cds_parents, gene_ids = {}, set(), set()
    for line in lines_of(gff):
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] == "exon":     # exons have nothing under them
            continue
        above = attribute(cols[8], "Parent")
        if above and cols[2] == "CDS":
            cds_parents.update(above.split(","))
        elif above and (name := attribute(cols[8], "ID")):
            parents.setdefault(name, set()).update(above.split(","))
        if "gene" not in cols[2]:
            continue
        gene_id = attribute(cols[8], "ID")
        if not NOT_CODING.search(cols[2]):
            gene_ids.add(gene_id)
        place = feature(cols)
        if place is None:
            continue
        chrom, start, end, strand = place
        if chrom not in rank:
            missing[chrom] = missing.get(chrom, 0) + 1
            continue
        name = to_ascii(cols[8].strip())
        copies[name] = n = copies.get(name, 0) + 1
        rows.append((chrom, start, end, f"{name.rstrip(';')};copy={n}" if n > 1 else name, strand, cols[2],
                     gene_id))
    rows.sort(key=lambda r: (rank[r[0]], r[1], r[2]))
    return rows, missing, with_a_cds(parents, cds_parents) & gene_ids


def write_genes(gff, sizes, coding_out, all_out):
    rows, missing, coding_ids = genes(gff, sizes)
    if not rows:
        have = ", ".join(line.split("\t")[0] for _, line in zip(range(3), lines_of(sizes)))
        if missing:
            sys.exit(f"[X] No gene of the annotation is on this genome: its genes are on "
                     f"{', '.join(list(missing)[:3])}..., the FASTA has {have}... "
                     "Check that the GFF and the FASTA are of the same assembly.")
        sys.exit("[X] The annotation has no feature of type gene: EPICC needs a GFF file with gene lines.")
    if missing:
        names = ", ".join(list(missing)[:10]) + (", ..." if len(missing) > 10 else "")
        print(f"WARNING: {sum(missing.values())} genes are left out: they are on {len(missing)} "
              f"sequences that the FASTA doesn't have ({names}).")
    coding = [r for r in rows if r[6] in coding_ids]
    if not coding_ids:
        print("WARNING: the annotation gives no gene a coding sequence (CDS): the protein-coding genes "
              "are those of type gene or protein_coding_gene.")
        coding = [r for r in rows if r[5] in ("gene", "protein_coding_gene")]
    for path, kept in ((coding_out, coding), (all_out, rows)):
        with open(path, "w") as out:
            for chrom, start, end, name, strand, *_ in kept:
                out.write(f"{chrom}\t{start}\t{end}\t{name}\t.\t{strand}\n")
        print(f"{len(kept)} genes in {path}")


def te_rows(source):
    """BED6 rows (as strings) of a TE annotation."""
    first = True
    for number, line in enumerate(lines_of(source), 1):
        if BED_SKIPPED.match(line):
            continue
        cols = [c.strip() for c in line.split("\t")]
        if len(cols) >= 9 and cols[3].isdigit() and cols[4].isdigit() and not (
                cols[1].isdigit() and cols[2].isdigit()):
            place = feature(cols)
            if place is None:
                continue
            chrom, start, end, strand = place
            name, score = attribute(cols[8], "ID") or f"TE_{number}", cols[5]
        elif len(cols) >= 3 and cols[1].isdigit() and cols[2].isdigit():
            chrom, start, end = cols[0], int(cols[1]), int(cols[2])
            name = (cols[3] if len(cols) > 3 else "") or f"TE_{number}"
            score = cols[4] if len(cols) > 4 else "0"
            strand = cols[5] if len(cols) > 5 and cols[5] in ("+", "-") else "."
        elif first:       # a header
            first = False
            continue
        else:
            sys.exit(f"[X] Line {number} of the TE file is neither BED nor GFF3 (columns separated "
                     f"by tabs, whole numbers for the coordinates): {line[:100]!r}")
        first = False
        if not re.fullmatch(r"-?\d+(\.\d+)?([eE][-+]?\d+)?", score):
            score = "0"
        yield f"{chrom}\t{start}\t{end}\t{to_ascii(name)}\t{score}\t{strand}\n"


def write_tes(source, out):
    n = 0
    with open(out, "w") as fh:
        for row in te_rows(source):
            fh.write(row)
            n += 1
    if n == 0:
        sys.exit("[X] The TE file has no region.")
    print(f"{n} TEs in {out}")


if __name__ == "__main__":
    if len(sys.argv) == 6 and sys.argv[1] == "genes":
        write_genes(*sys.argv[2:])
    elif len(sys.argv) == 4 and sys.argv[1] == "tes":
        write_tes(*sys.argv[2:])
    else:
        sys.exit(__doc__)
