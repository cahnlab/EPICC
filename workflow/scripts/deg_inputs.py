"""Inputs of the edgeR steps, shared by RNA-seq (prep_files_for_DEGs) and sRNA
(prep_files_for_differential_srna_clusters).

Both write the same two tables:
  samples: Replicate, Sample, Color, one row per library, sorted by Sample
           then Replicate; Replicate is ``{levels_label}__{Replicate_ID}``.
  counts:  the feature ID column, then one column per library named by its
           Replicate, in the samples table's order.
The R scripts (deg_common.R, ``deg_counts``) take the counts columns by those
names, so a column is never matched by position or by pattern.

RNA-seq also writes a gene table from featureCounts' annotation
(``count_rna`` adds Chr, Start, End, Strand and Length to ``counts.tab``):
the coordinates of the FC/DEG tables and the length of RPKM.
"""

import csv
from pathlib import Path

import pandas as pd

# counts.tab columns (count_rna): STAR's ReadsPerGene layout, then the gene
# annotation featureCounts used. N_ rows have "." for the annotation.
COUNTS_TAB_COLUMNS = ["GID", "unstranded", "forward", "reverse",
                      "Chr", "Start", "Stop", "Strand", "Length"]
GENE_COLUMNS = ["GID", "Chr", "Start", "Stop", "Strand", "Length"]
STRAND_COLUMN = {"unstranded": "unstranded", "forward": "forward", "reverse": "reverse"}


def edger_samples(rows):
    """Samples table and the library behind each Replicate.

    ``rows``: one row per library with ``levels_label``, ``Replicate_ID`` and
    ``mapped_name``. Returns (samples, mapped) where mapped is a dict
    Replicate -> mapped_name.
    """
    df = rows[["levels_label", "Replicate_ID", "mapped_name"]].drop_duplicates().copy()
    df["Sample"] = df["levels_label"]
    df["Replicate"] = df["Sample"] + "__" + df["Replicate_ID"].astype(str)
    dup = df["Replicate"][df["Replicate"].duplicated()]
    if len(dup):
        raise ValueError(f"two libraries share the replicate name {dup.iloc[0]!r}")
    df = df.sort_values(by=["Sample", "Replicate"]).reset_index(drop=True)
    df["Color"] = pd.factorize(df["Sample"])[0] + 1
    return df[["Replicate", "Sample", "Color"]], dict(zip(df["Replicate"], df["mapped_name"]))


def comparable(rows):
    """Whether edgeR can compare these libraries (one row each, with
    ``levels_label``), as deg_comparable (deg_common.R): two samples, and a
    replicate of at least one."""
    libraries = rows["levels_label"].value_counts()
    return len(libraries) >= 2 and int(libraries.max()) >= 2


def clear_comparison(output_dir, analysis, genome, target=None):
    """Remove what an earlier comparison left, of the genes of ``genome``, or of
    the sRNA clusters on ``target``: it would read as this run's when its
    samples are not ``comparable``, as no job then writes these files anew.
    Names are taken as text, not as patterns, up to the ``__`` or extension
    after the genome or target, so the files of another genome (G_v2) stay.
    """
    out = Path(output_dir)
    name, short = f"{analysis}__{genome}", f"{analysis}_{genome}"
    if target is None:
        kind, plots = "RNAseq", "RNA/plots"
        files = [f"RNA/DEG/unique_DEGs__{name}.txt", f"RNA/DEG/summary_DEG_stats__{name}.txt",
                 f"RNA/DEG/ReadyToPlot__{name}.RData", f"{plots}/plot_expression__{name}__unique_DEGs.pdf",
                 f"RNA/GO/TopGO__{name}__unique_DEGs.done", f"RNA/chkpts/calling_DEGs__{name}.done"]
        starts = [f"RNA/DEG/DEG_{name}__", f"RNA/DEG/FC_{name}__",
                  *(f"{folder}/topGO__{name}__{way}_in_" for folder in ("RNA/GO", plots) for way in ("UP", "DOWN"))]
    else:
        name, short = f"{name}__on_{target}", f"{short}__on_{target}"
        kind, plots = "sRNA", "sRNA/plots"
        clusters = f"sRNA/clusters/{name}"
        files = [f"{clusters}/unique_DEGs.txt", f"{clusters}/samples_for_edgeR.txt", f"{clusters}/counts_for_edgeR.txt",
                 f"sRNA/reports/summary_DEG_stats__{name}.txt",
                 f"sRNA/chkpts/calling_differential_sRNA_clusters__{name}.done"]
        starts = [f"{clusters}/DEG_", f"{clusters}/FC_"]
    files += [f"combined/plots/{plot}_{kind}_{short}.pdf" for plot in ("MDS", "BCV")]
    files += [f"combined/plots/Heatmap_{kind}_{value}__{name}.pdf" for value in ("cpm", "zscore")]
    for file in files:
        (out / file).unlink(missing_ok=True)
    for start in map(out.joinpath, [*starts, f"{plots}/Volcano__{name}__"]):
        if start.parent.is_dir():
            for file in [f for f in start.parent.iterdir() if f.name.startswith(start.name)]:
                file.unlink()


def read_counts_tab(path):
    # A gene ID is text, whatever it holds: NA, null, a quote.
    return pd.read_csv(path, sep="\t", header=None, names=COUNTS_TAB_COLUMNS,
                       dtype={"GID": str, "Chr": str, "Strand": str},
                       keep_default_na=False, na_values={}, quoting=csv.QUOTE_NONE)


def rna_tables(samples, mapped, path_of, strandedness):
    """(counts, genes) for RNA-seq from each library's counts.tab.

    ``path_of(mapped_name)`` gives a library's counts.tab. The genes, their
    order and annotation must agree between libraries (one GTF per genome).
    """
    if strandedness not in STRAND_COLUMN:
        raise ValueError(f"unknown rna_tracks strandedness {strandedness!r}; "
                         f"use one of {', '.join(STRAND_COLUMN)}")
    column = STRAND_COLUMN[strandedness]
    counts, genes, first = None, None, None
    for rep in samples["Replicate"]:
        tab = read_counts_tab(path_of(mapped[rep]))
        is_gene = ~tab["GID"].str.startswith("N_")
        part = tab.loc[is_gene, ["GID", column]].rename(columns={column: rep})
        ann = tab.loc[is_gene, GENE_COLUMNS].reset_index(drop=True)
        if counts is None:
            counts, genes, first = part.reset_index(drop=True), ann, rep
            n_rows = tab.loc[~is_gene, ["GID", column]].rename(columns={column: rep})
            summary = n_rows.reset_index(drop=True)
            continue
        if not ann.astype(str).equals(genes.astype(str)):
            raise ValueError(f"the genes of {rep} differ from those of {first}: "
                             "their counts were made on different annotations")
        counts[rep] = part[rep].to_numpy()
        summary[rep] = tab.loc[~is_gene, column].to_numpy()
    # N_ rows first, as in counts.tab: the R scripts drop them.
    counts = pd.concat([summary, counts], ignore_index=True)
    genes = genes.astype({"Start": int, "Stop": int, "Length": int})
    return counts, genes


def srna_counts(count_file, samples, mapped):
    """Counts for sRNA clusters from ShortStack's Counts.txt.

    ShortStack names its columns after the merged BAMs, ``clean__{mapped_name}
    _condensed``; they are renamed to the Replicate names.
    """
    # a region's name is text, whatever it holds: quotes, NA
    tab = pd.read_csv(count_file, sep="\t", header=0, keep_default_na=False, na_values={},
                      quoting=csv.QUOTE_NONE, dtype={"Name": str})
    tab = tab.rename(columns=lambda x: x[7:] if x.startswith("clean__") else x)
    tab = tab.rename(columns=lambda x: x[:-10] if x.endswith("_condensed") else x)
    wanted = [mapped[r] for r in samples["Replicate"]]
    missing = [c for c in wanted if c not in tab.columns]
    if missing:
        raise ValueError(f"{count_file} has no column for: {', '.join(missing)}.\n"
                         f"Columns present: {', '.join(map(str, tab.columns))}")
    out = tab[["Name", *wanted]]
    out.columns = ["Name", *samples["Replicate"]]
    return out


def write_table(table, path):
    """Write a table for the R scripts, which read an ID as it is written: a
    quote in one is neither doubled nor put in quotes."""
    table.to_csv(path, sep="\t", index=False, quoting=csv.QUOTE_NONE)
