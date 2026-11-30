"""Summary table of MAnorm differential peaks, one row per compared pair (#123).

For each pair MAnorm writes, beside {s1}_vs_{s2}_all_MAvalues.xls, an
output_filters/ folder with three BEDs named after its own cutoffs:
  *_M_above_<m>_biased_peaks.bed   higher in sample 1 (M = log2 s1/s2)
  *_M_below_-<m>_biased_peaks.bed  higher in sample 2
  *_unbiased_peaks.bed             similar in both
The counts are taken from those files, so they always match the cutoffs
MAnorm used (-m / -p in diffpeaks_params). A pair whose comparison was
skipped or failed (too few peaks; the rule writes a '#' line in place of the
table) is listed with its reason and no counts.
"""

import glob
import os

COLUMNS = ("Sample1", "Sample2", "Higher_in_sample1", "Higher_in_sample2",
           "Unbiased", "Total_peaks", "Status")


def _count(path):
    with open(path) as fh:
        return sum(1 for line in fh if line.strip() and not line.startswith(("#", "track")))


def _newest(pattern):
    """The newest file matching pattern: a rerun with other cutoffs leaves the
    old run's files (named after the old cutoffs) behind."""
    files = glob.glob(pattern)
    return max(files, key=os.path.getmtime) if files else None


def pair_summary(sample1, sample2, mavalues):
    """One summary row (a dict keyed by COLUMNS) for one MAnorm comparison."""
    row: dict = dict(Sample1=sample1, Sample2=sample2, Higher_in_sample1="NA",
               Higher_in_sample2="NA", Unbiased="NA", Total_peaks="NA", Status="ok")
    with open(mavalues) as fh:
        first = fh.readline()
    if first.startswith("#"):
        row["Status"] = first.lstrip("# ").strip()
        return row
    filters = os.path.join(os.path.dirname(mavalues), "output_filters")
    found = {
        "Higher_in_sample1": _newest(os.path.join(filters, "*_M_above_*_biased_peaks.bed")),
        "Higher_in_sample2": _newest(os.path.join(filters, "*_M_below_*_biased_peaks.bed")),
        "Unbiased": _newest(os.path.join(filters, "*_unbiased_peaks.bed")),
    }
    missing = [k for k, v in found.items() if v is None]
    if missing:
        row["Status"] = f"no MAnorm output_filters files in {filters}"
        return row
    for key, path in found.items():
        row[key] = _count(path)
    row["Total_peaks"] = _count(mavalues) - 1  # header line
    return row


def write_summary(pairs, out):
    """pairs: (sample1, sample2, mavalues path) tuples; out: the TSV to write."""
    with open(out, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for s1, s2, path in pairs:
            row = pair_summary(s1, s2, path)
            fh.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
