#!/usr/bin/env python3
"""Make a GTF one that genes can be counted on.

    normalize_gtf.py IN.gtf OUT.gtf     (rule check_gtf)
    normalize_gtf.py --check IN.gtf     (rule make_STAR_indices)

featureCounts counts exon lines by their gene_id. It stops on an exon without
one, after every read has been aligned, and gffread writes such exons when
their parent in the GFF is the gene itself, or a transcript without a gene
(NCBI's annotations have both). This

- gives an exon or CDS line without gene_id the one of its transcript's line;
- removes Ensembl's "gene:" prefix from the gene_ids: the gene BEDs, the GO
  files and the gene lists have the names without it;
- warns when the file has no exon line, or an exon that no gene can be found
  for. Only RNA-seq and RAMPAGE count genes, so this is no error for the other
  data types: --check, before the first RNA alignment, stops on it.

Every other line, and the rest of each line, is written as it is.
"""
import os
import re
import sys

GENE = re.compile(r'(?<![^\s;])gene_id\s+"([^"]*)"')
TRANSCRIPT = re.compile(r'(?<![^\s;])transcript_id\s+"([^"]*)"')
PREFIX = "gene:"


def value(pattern, attributes):
    m = pattern.search(attributes)
    return m.group(1) if m else ""


def transcript_genes(lines):
    """{transcript_id: gene_id} of every line that has both. A transcript
    without a gene is its own gene to gffread; one whose exons are on both
    strands (trans-splicing) has several lines, of which the one naming a real
    gene is kept."""
    genes = {}
    for line in lines:
        fields = line.rstrip("\r\n").split("\t")
        if line.startswith("#") or len(fields) < 9:
            continue
        transcript, gene = value(TRANSCRIPT, fields[8]), value(GENE, fields[8])
        if transcript and gene and genes.get(transcript, transcript) == transcript:
            genes[transcript] = gene
    return genes


def normalize(lines, genes, out):
    """Write the lines to out; (exons, gene_ids filled in, lines of the exons
    left without a gene)."""
    exons, filled, orphans = 0, 0, []
    for number, line in enumerate(lines, 1):
        fields = line.rstrip("\r\n").split("\t")
        if line.startswith("#") or len(fields) < 9:
            out.write(line)
            continue
        attributes = fields[8]
        exons += fields[2] == "exon"
        if fields[2] in ("exon", "CDS") and not value(GENE, attributes):
            gene = genes.get(value(TRANSCRIPT, attributes), "")
            if gene:
                attributes = f'gene_id "{gene}"; ' + GENE.sub("", attributes).lstrip("; ")
                filled += 1
            elif fields[2] == "exon":
                orphans.append(number)
        attributes = GENE.sub(lambda m: m.group(0).replace(f'"{PREFIX}', '"', 1), attributes)
        if attributes == fields[8]:
            out.write(line)
        else:
            fields[8] = attributes
            out.write("\t".join(fields) + "\n")
    return exons, filled, orphans


def main(source, target, check=False):
    with open(source, encoding="utf-8", errors="surrogateescape") as fh:
        genes = transcript_genes(fh)
    with open(source, encoding="utf-8", errors="surrogateescape") as fh, \
            open(target, "w", encoding="utf-8", errors="surrogateescape") as out:
        exons, filled, orphans = normalize(fh, genes, out)
    if filled:
        print(f"{filled} exon or CDS line(s) had no gene_id and took their transcript's")
    problem = ""
    if not exons:
        problem = ("The gene annotation has no exon line in its GTF: genes can't be counted. "
                   "Check the genome's gff_file, or give a gtf_file.")
    elif orphans:
        problem = (f"{len(orphans)} exon line(s) of the GTF have no gene_id, and no transcript "
                   f"that has one (first: line {orphans[0]}): genes can't be counted. "
                   "Give a gtf_file whose exon lines all have a gene_id.")
    if problem and check:
        sys.exit(f"[X] {problem}")
    if problem:
        print(f"WARNING: {problem}")


if __name__ == "__main__":
    if sys.argv[1] == "--check":
        main(sys.argv[2], os.devnull, check=True)
    else:
        main(*sys.argv[1:])
