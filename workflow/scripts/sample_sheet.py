"""Sample-sheet parsing and metadata: column names, assay vocabulary,
environment mappings and the helper functions that use them.
"""

import csv
import io
import os
import re
from collections import Counter, OrderedDict
import pandas as pd

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# The columns a sample sheet carries. Sample_ID is not one of them: it is
# derived from Levels, Assay, IP_target and Replicate_ID (derive_sample_id).
# Columns are read by header name; keep the order in step with COLUMNS in
# tools/epicc-builder.html, which is what the builder exports.
SHEET_COLNAMES = [
    "Assay", "Genome", "Levels", "Replicate_ID",
    "Read_files", "Read_layout", "IP_target", "Control", "Peak_type",
    "Comments",
]

# Columns of the parsed sample frame: the sheet's own, plus the derived
# Sample_ID every downstream lookup keys on.
SAMPLE_COLNAMES = ["Sample_ID", *SHEET_COLNAMES]

# Columns that may be absent from a sheet; filled with "" when missing.
# Comments is the user's free text, which the pipeline never reads.
OPTIONAL_COLNAMES = ("Peak_type", "IP_target", "Control", "Comments")

# Assays that take a Peak_type (broad or narrow), a column of its own: the
# pulldown ones. ATAC's is an option (atac_callpeaks.peaktype).
PEAK_TYPE_ASSAYS = {"ChIP", "CUT_RUN", "CUT_TAG"}
VALID_PEAK_TYPES = {"broad", "narrow"}

# Internal combined tokens, produced from (Assay, Peak_type) by
# combine_assay_peaktype and written back over the Assay column in
# add_derived_columns. Downstream naming and the env/peaktype lookups below key
# on these, so they are part of the internal vocabulary — they are NOT accepted
# in a sample sheet's Assay column.
_COMBINED_PEAK_ASSAYS = [
    "ChIP_broad", "ChIP_narrow",
    "CUT_RUN_broad", "CUT_RUN_narrow",
    "CUT_TAG_broad", "CUT_TAG_narrow",
]

# Accepted in the Assay column. Validation (check_table) runs on this list
# before add_derived_columns folds in the peak type.
VALID_ASSAYS = [
    "ChIP", "CUT_RUN", "CUT_TAG",
    "ATAC",
    "RNAseq", "RAMPAGE",
    "sRNA",
    "WGBS", "WGBS_nd", "PBAT", "EMseq", "dmC",
]

# Assays that pull down a target via antibody and call peaks against an
# (Input/WCE/IgG) control. They share the ChIP env, peak-type machinery, and
# IP_target/Control sample-sheet semantics. Holds the separated and combined
# forms both: add_derived_columns overwrites Assay with the combined token, so
# membership tests run against either form depending on the caller.
IP_PEAK_ASSAYS = {
    "ChIP", "CUT_RUN", "CUT_TAG",
    *_COMBINED_PEAK_ASSAYS,
}

ASSAY_TO_ENV = {
    "ChIP": "ChIP", "CUT_RUN": "ChIP", "CUT_TAG": "ChIP",
    "ChIP_broad": "ChIP", "ChIP_narrow": "ChIP",
    "CUT_RUN_broad": "ChIP", "CUT_RUN_narrow": "ChIP",
    "CUT_TAG_broad": "ChIP", "CUT_TAG_narrow": "ChIP",
    "ATAC": "ATAC",
    "RNAseq": "RNA",
    "RAMPAGE": "RNA",
    "sRNA": "sRNA",
    "WGBS": "mC",
    "WGBS_nd": "mC",
    "PBAT": "mC",
    "EMseq": "mC",
    "dmC": "mC",
}

# Keyed on the internal *combined* token (produced by combine_assay_peaktype).
ASSAY_TO_PEAKTYPE = {
    "ChIP_broad": "broad",
    "ChIP_narrow": "narrow",
    "CUT_RUN_broad": "broad",
    "CUT_RUN_narrow": "narrow",
    "CUT_TAG_broad": "broad",
    "CUT_TAG_narrow": "narrow",
    "ATAC": "narrow",
}


def combine_assay_peaktype(assay, peak_type):
    """Fold a separated (Assay, Peak_type) pair into the internal combined
    assay token used by downstream naming and lookups.

    - Pulldown form ('ChIP' + 'broad')          -> 'ChIP_broad'
    - Non-peak assays / ATAC / missing peak_type -> assay unchanged

    A missing peak type on a pulldown assay is left as the bare assay so
    validation surfaces a clear error rather than silently guessing. Applying
    this to an already-combined token is a no-op, since the combined form is
    not in PEAK_TYPE_ASSAYS.
    """
    assay = (assay or "").strip()
    peak_type = (peak_type or "").strip()
    if assay in PEAK_TYPE_ASSAYS and peak_type:
        return f"{assay}_{peak_type}"
    return assay

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _row_apply(df, func):
    """Like ``df.apply(func, axis=1)`` but safe on an empty DataFrame.

    ``DataFrame.apply(..., axis=1)`` returns an empty *DataFrame* (not a
    Series) when there are no rows, which cannot be assigned back to a single
    column. An empty sheet is a legitimate input (e.g. ``snakemake --unlock``
    parses the workflow without a real sample sheet), so guard against it.
    """
    if len(df) == 0:
        return pd.Series(dtype=object)
    return df.apply(func, axis=1)


# ---------------------------------------------------------------------------
# Levels helpers
# ---------------------------------------------------------------------------

def parse_levels(levels_str):
    """Parse a Levels string into an OrderedDict of factor:level pairs.

    >>> parse_levels("genotype:WT,tissue:root")
    OrderedDict([('genotype', 'WT'), ('tissue', 'root')])
    """
    result = OrderedDict()
    for pair in levels_str.split(","):
        pair = pair.strip()
        if ":" not in pair:
            raise ValueError(
                f"Invalid Levels entry '{pair}' — expected 'factor:level' format"
            )
        factor, level = pair.split(":", 1)
        result[factor.strip()] = level.strip()
    return result


def levels_to_label(levels_str):
    """Convert Levels string to a filesystem-safe label using level values.

    >>> levels_to_label("genotype:WT,tissue:root")
    'WT_root'
    """
    parsed = parse_levels(levels_str)
    return "_".join(parsed.values())


def levels_to_factors(levels_str):
    """Return the list of factor names from a Levels string.

    >>> levels_to_factors("genotype:WT,tissue:root")
    ['genotype', 'tissue']
    """
    return list(parse_levels(levels_str).keys())


# ---------------------------------------------------------------------------
# Sample_ID derivation
# ---------------------------------------------------------------------------

# The middle token of a derived Sample_ID for assays that carry no IP_target.
# Keep in step with ASSAY_SHORT in tools/epicc-builder.html.
ASSAY_SHORT = {
    "ATAC": "ATAC", "RNAseq": "RNA", "RAMPAGE": "RAMPAGE", "sRNA": "sRNA",
    "WGBS": "WGBS", "WGBS_nd": "WGBS_nd", "PBAT": "PBAT", "EMseq": "EMseq",
    "dmC": "dmC",
}

# Every pulldown assay prefixes its IP_target with an assay tag, so a ChIP, a
# CUT&RUN and a CUT&Tag of the same target in the same condition stay distinct
# and each name says which method produced it. This covers control rows too
# (WT_ChIP_Input_rep1).
ASSAY_ID_PREFIX = {"ChIP": "ChIP", "CUT_RUN": "CR", "CUT_TAG": "CT"}


def sample_id_parts(row):
    """The (column, value) pairs a row's Sample_ID is built from, in order.

    Levels contributes one part per level value. Genome, Peak_type, Read_files,
    Read_layout, Control and Comments never contribute: they describe how the
    library is analysed or where its files live, not which library it is. That
    is what lets one row map to several genomes under one name, and keeps the
    name stable when files move. Returns None when a required field is missing
    or Levels is malformed; check_table reports the underlying field.
    """
    def _get(col):
        val = row.get(col, "")
        val = "" if val is None or (isinstance(val, float) and pd.isna(val)) else str(val)
        return val.strip()

    assay = _get("Assay")
    # Accept the internal combined token too ('ChIP_broad' -> 'ChIP'), so the
    # name is the same before and after add_derived_columns folds Peak_type in:
    # peak type is an analysis parameter, not part of the library's name.
    for base in PEAK_TYPE_ASSAYS:
        if assay in (f"{base}_{pt}" for pt in VALID_PEAK_TYPES):
            assay = base
    rep = _get("Replicate_ID")
    try:
        levels = list(parse_levels(_get("Levels")).values()) if _get("Levels") else []
    except ValueError:
        return None
    if not levels or not rep or any(not v for v in levels):
        return None
    if assay in PEAK_TYPE_ASSAYS:
        ip = _get("IP_target")
        if not ip:
            return None
        middle = [("IP_target", ip)]
        if assay in ASSAY_ID_PREFIX:
            middle.insert(0, ("Assay", ASSAY_ID_PREFIX[assay]))
    elif assay in ASSAY_SHORT:
        middle = [("Assay", ASSAY_SHORT[assay])]
    else:
        return None
    return [("Levels", v) for v in levels] + middle + [("Replicate_ID", rep)]


def derive_sample_id(row):
    """Sample_ID for a sheet row: '{level values}_{tag}_{Replicate_ID}'.

    The tag is 'ChIP_'/'CR_'/'CT_' + IP_target for ChIP / CUT&RUN / CUT&Tag,
    and the ASSAY_SHORT token otherwise:

    >>> derive_sample_id({"Assay": "ChIP", "Levels": "genotype:WT",
    ...                   "IP_target": "H3K9me2", "Replicate_ID": "rep1"})
    'WT_ChIP_H3K9me2_rep1'
    >>> derive_sample_id({"Assay": "RNAseq", "Levels": "genotype:WT,tissue:leaf",
    ...                   "Replicate_ID": "rep2"})
    'WT_leaf_RNA_rep2'

    Returns "" when the row lacks what the name needs (see sample_id_parts).
    """
    parts = sample_id_parts(row)
    return "_".join(v for _, v in parts) if parts else ""


# ---------------------------------------------------------------------------
# Read-file helpers
# ---------------------------------------------------------------------------

# An SRA/ENA/DDBJ run accession (SRR/ERR/DRR).
SRA_ACCESSION = re.compile(r"^[SED]RR\d+$")


def parse_read_files(read_files_str, read_layout):
    """Parse the Read_files field into structured information.

    Returns (components, is_sra) where:
    - components: list of individual read-file entries (after splitting on '+')
      Each component is a string (SRA ID or file path, possibly comma-separated for PE)
    - is_sra: True if the entries are SRA accessions

    For SRA with '+' merge: "SRR111+SRR222" → (["SRR111", "SRR222"], True)
    For local PE: "/a/r1.fq,/a/r2.fq" → (["/a/r1.fq,/a/r2.fq"], False)
    For local SE: "/a/reads.fq" → (["/a/reads.fq"], False)
    """
    parts = [p.strip() for p in read_files_str.split("+")]
    # Check if any part looks like an SRA/ENA/DDBJ accession (SRR/ERR/DRR)
    is_sra = bool(SRA_ACCESSION.match(parts[0]))
    return parts, is_sra


_FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")

# Extensions that identify an input's type. Kept next to the FASTQ list so the
# two cannot drift apart.
_KNOWN_EXTENSIONS = (".bam", ".bed.gz", ".bedmethyl.gz") + _FASTQ_EXTENSIONS


def _strip_version_suffix(name):
    """Drop a trailing ``.<digits>`` version component from a filename.

    SRA's "Original Format" objects carry one — the submitted BAM for a run is
    served as e.g. ``Nvec_..._Nanopore.bam.1`` — which hides the real extension
    from the type checks below.

    Deliberately conservative: the suffix is removed ONLY when doing so exposes
    a known extension. So ``reads.bam.1`` -> ``reads.bam``, while a file
    genuinely named ``sample.1`` or ``chunk.12`` is left untouched and still
    reported as unrecognized rather than being silently mistyped.
    """
    base, sep, tail = name.rpartition(".")
    if not sep or not tail.isdigit():
        return name
    return base if base.lower().endswith(_KNOWN_EXTENSIONS) else name


def _is_url(path):
    """Return True if the path looks like an HTTP(S) URL."""
    return path.startswith("http://") or path.startswith("https://")


def _is_s3_uri(path):
    """Return True if the path is an ``s3://bucket/key`` URI."""
    return path.startswith("s3://")


def _is_remote(path):
    """True for anything fetched over the network rather than read from disk.

    HTTP(S) URLs and s3:// URIs. Kept separate from ``_is_url`` so that helper
    keeps its narrower "is literally an http(s) URL" meaning.
    """
    return _is_url(path) or _is_s3_uri(path)


def s3_uri_to_https(uri):
    """Translate ``s3://bucket/key`` to a public HTTPS URL.

    EPICC supports *public* (authentication-free) S3 objects only: no signing,
    no credentials, no aws CLI. Such objects are plain HTTPS GETs, so the whole
    of S3 support is this string transform — every download path already knows
    how to curl an HTTPS URL.

    Region: we emit the region-less global endpoint rather than guessing a
    region. S3 answers it with a 307 redirect to the bucket's real region, and
    every curl in the workflow already passes ``--location``, so buckets in any
    region resolve. Requiring users to spell out a region would be both more
    typing and easy to get wrong.

    Addressing style: virtual-hosted (``https://bucket.s3.amazonaws.com/key``)
    normally, but path-style (``https://s3.amazonaws.com/bucket/key``) when the
    bucket name contains a dot — the wildcard cert for ``*.s3.amazonaws.com``
    does not match a dotted bucket label, so virtual-hosted style would fail
    TLS verification for those buckets.

    A non-s3:// value is returned unchanged, so this is safe to apply blindly.
    """
    if not _is_s3_uri(uri):
        return uri
    remainder = uri[len("s3://"):]
    bucket, sep, key = remainder.partition("/")
    if not bucket or not sep or not key:
        raise ValueError(
            f"Malformed S3 URI '{uri}' — expected 's3://bucket/key'"
        )
    if "." in bucket:
        return f"https://s3.amazonaws.com/{bucket}/{key}"
    return f"https://{bucket}.s3.amazonaws.com/{key}"


def _resolve_remote(token):
    """Map one Read_files token to the URL/path a download rule should use.

    s3:// URIs become their public HTTPS equivalent; everything else is
    unchanged.
    """
    return s3_uri_to_https(token) if _is_s3_uri(token) else token


def _resolve_remote_parts(parts):
    """Apply :func:`_resolve_remote` across '+'-joined, ','-paired components."""
    return "+".join(
        ",".join(_resolve_remote(mate.strip()) for mate in comp.split(","))
        for comp in parts
    )


def _url_basename(url):
    """Extract the filename from a URL, stripping query parameters."""
    path_part = url.split("?")[0].split("#")[0]
    return os.path.basename(path_part)


def get_seq_id_and_path(read_files_str, read_layout):
    """The (seq_id, path) pair the download scripts take, from Read_files.

    fetch_reads.sh (via UID_SOURCE) and the dmC fetch read the input from
    these two values; ``read_source(row)`` gives them for a sample-sheet row.

    Read_files formats handled:
    - SRA accession(s): "SRR111" or "SRR111+SRR222" → seq_id="SRR111,SRR222", path="SRA"
    - BAM file: "/path/to/file.bam" → seq_id="file", path="/path/to/file.bam"
    - BAM URL: "https://host/file.bam" → seq_id="file", path="https://host/file.bam"
    - bedMethyl: "/path/to/file.bed.gz" → seq_id="file", path="/path/to/file.bed.gz"
    - bedMethyl URL: "https://host/file.bed.gz" → seq_id="file", path="https://..."
    - Explicit FASTQ paths: "r1.fq.gz,r2.fq.gz" → seq_id="EXPLICIT", path="r1.fq.gz,r2.fq.gz"
    - FASTQ URL(s): "https://host/r.fq.gz" → seq_id="URL", path="https://host/r.fq.gz"

    Public S3 (``s3://bucket/key``) is treated as a remote URL and translated to
    its public HTTPS endpoint here — the single boundary where the path handed
    to the download rules is produced, so those rules need no S3 awareness.
    """
    parts, is_sra = parse_read_files(read_files_str, read_layout)
    if is_sra:
        # SRA: seq_id is the comma-joined accessions, path is "SRA"
        return ",".join(parts), "SRA"
    else:
        first_file = parts[0].split(",")[0].strip()  # first mate for PE
        # Strip query params for extension checks on remote inputs (URLs and
        # s3:// URIs alike — an S3 key can carry a query string too), then drop
        # any SRA version suffix so the real extension is visible.
        check_name = _url_basename(first_file) if _is_remote(first_file) else first_file
        check_name = _strip_version_suffix(check_name)
        # The extension in any case, as aligned_input.is_bam reads it
        lower = check_name.lower()
        if lower.endswith(".bam"):
            # BAM input (local path or URL): path IS the file/URL
            seq_id = os.path.splitext(os.path.basename(check_name))[0]
            return seq_id, _resolve_remote(first_file)
        elif lower.endswith(".bed.gz") or lower.endswith(".bedmethyl.gz"):
            # bedMethyl input (local path or URL): path IS the file/URL
            base = os.path.basename(check_name)
            for suffix in (".bedmethyl.gz", ".bed.gz"):
                if base.lower().endswith(suffix):
                    seq_id = base[:-len(suffix)]
                    break
            return seq_id, _resolve_remote(first_file)
        elif lower.endswith(_FASTQ_EXTENSIONS):
            # Carry ALL '+'-components so the download rules can merge them
            # (each component is one SE file or a comma-separated R1,R2 pair).
            return ("URL" if _is_remote(first_file) else "EXPLICIT"), _resolve_remote_parts(parts)
        else:
            raise ValueError(
                f"Unrecognized Read_files format: '{read_files_str}'. "
                f"Expected SRA accession, .bam, .bed.gz, or explicit FASTQ "
                f"path ending in .fastq.gz/.fq.gz/.fastq/.fq (as a local path, "
                f"an HTTP(S) URL, or a public s3://bucket/key URI)"
            )


# ---------------------------------------------------------------------------
# Sample sheet I/O
# ---------------------------------------------------------------------------

# A cell in the quotes a spreadsheet program puts around one that holds a comma,
# a quote (doubled) or a line break: the quotes are first and last in the cell.
# A tab never sits in a cell, so a lone quote can't reach into the next one.
_QUOTED_CELL = re.compile(r'(^|\t)"((?:[^"\t]|"")*)"(?=\t|$)', re.MULTILINE)


def sheet_cells(filepath):
    """A sample sheet as (column names, rows), every row a list of texts as long
    as the names, without the spaces around them.

    Lines whose first non-blank character is '#' are comments; a '#' within a
    cell (a URL fragment, a path) is kept. Lines without content are skipped.
    Rows longer than the header give it nameless columns. Raises ValueError on
    a file that isn't there, is a folder, is not UTF-8 text or has no header.
    """
    if os.path.isdir(filepath):
        raise ValueError(f"Sample file {filepath} is a folder, not a file.")
    if not os.path.exists(filepath):
        raise ValueError(f"Sample file not found: {filepath}")
    try:
        with open(filepath, encoding="utf-8-sig") as fh:
            text = fh.read()
    except UnicodeDecodeError:
        raise ValueError(f"{filepath} is not UTF-8 text. Save it as tab-delimited text "
                         "in UTF-8.") from None
    text = _QUOTED_CELL.sub(
        lambda m: m[1] + " ".join(m[2].replace('""', '"').split("\n")), text)
    rows = [line.split("\t") for line in text.split("\n")
            if line.strip() and not line.lstrip().startswith("#")]
    if not rows:
        raise ValueError(f"No header line in {filepath}: every line is blank or starts with '#'.")
    width = max(map(len, rows))
    header, *rows = [[cell.strip() for cell in row] + [""] * (width - len(row)) for row in rows]
    return header, rows


def read_sample_sheet(filepath):
    """Read and validate a sample sheet TSV (`sheet_cells`).

    Sample_ID is derived from each row's metadata (derive_sample_id), never
    read from the sheet. A column that is not in SHEET_COLNAMES is an error,
    but for an empty one without a name (a trailing tab).

    Returns a DataFrame sorted by [Genome, Assay, Levels, Sample_ID].
    """
    header, rows = sheet_cells(filepath)
    keep = [i for i, name in enumerate(header) if name or any(row[i] for row in rows)]
    names = [header[i] for i in keep]
    # read_csv only turns the empty cells into NaN here; NA or None is a text.
    df = pd.read_csv(io.StringIO("".join("\t".join(row) + "\n" for row in rows)), sep="\t",
                     header=None, names=range(len(header)), index_col=False, dtype=str,
                     quoting=csv.QUOTE_NONE, keep_default_na=False, na_values=[""])[keep]
    df.columns = names
    unknown = list(dict.fromkeys(name or f"no. {i + 1} (without a name)"
                                 for i, name in zip(keep, names) if name not in SHEET_COLNAMES))
    if unknown:
        many = len(unknown) > 1
        raise ValueError(
            f"Unknown column{'s' if many else ''} {', '.join(unknown)} in {filepath}. "
            f"Remove {'them or correct their names' if many else 'it or correct its name'}.")
    repeated = list(dict.fromkeys(name for name in names if names.count(name) > 1))
    if repeated:
        raise ValueError(
            f"Column{'s' if len(repeated) > 1 else ''} {', '.join(repeated)} given more than once "
            f"in {filepath}. Keep one of each name.")

    # Fill optional columns with empty strings: Peak_type applies to only the
    # three pulldown assays and Comments to none, so a sheet may omit either
    # column outright (e.g. an all-WGBS sheet needs neither).
    for col in SHEET_COLNAMES:
        if col not in df.columns:
            if col in OPTIONAL_COLNAMES:
                df[col] = ""
            else:
                raise ValueError(f"Required column '{col}' missing from sample sheet")
    if df.empty:
        raise ValueError(f"No sample in {filepath}: every line under its header is blank "
                         "or starts with '#'.")

    # Normalize NaN to empty string for optional columns
    for col in OPTIONAL_COLNAMES:
        df[col] = df[col].fillna("")

    df.insert(0, "Sample_ID", _row_apply(df, derive_sample_id).astype(str))
    # The row's place in the sheet, before the sort below: `plot_order:
    # samples: sheet` and `marks: sheet` order plots by it (plot_order.py).
    df["sheet_row"] = range(len(df))

    df = explode_genomes(df)

    df = df.sort_values(
        by=["Genome", "Assay", "Levels", "Sample_ID"]
    ).reset_index(drop=True)

    return df


def parse_genomes(genome_str):
    """Split a Genome cell into its list of reference genomes.

    ``Genome`` accepts a comma-separated list so one sample can be mapped to
    several references (e.g. ``B73,W22``) — the reads are identical, only the
    alignment target differs. A single genome is just a one-element list.
    """
    return [g.strip() for g in str(genome_str or "").split(",") if g.strip()]


def explode_genomes(df):
    """One input row per sample becomes one internal row per (sample, genome).

    Downstream code — env mapping, analysis keys, every rule — assumes exactly
    one reference genome per row. Exploding here keeps that assumption intact
    while letting the sheet express multi-genome mapping on a single line, so
    the reads are declared (and fetched, and trimmed) only once.

    ``Sample_ID`` is deliberately NOT made unique per genome: it identifies the
    library, not the alignment. Post-alignment paths are disambiguated by the
    separate ``mapped_name`` token (see add_derived_columns).
    """
    if not len(df):
        return df
    if not df["Genome"].astype(str).str.contains(",").any():
        return df  # fast path: nothing to explode
    df = df.copy()
    df["Genome"] = df["Genome"].apply(parse_genomes)
    # Duplicates must be caught here: after the explode they are indistinguishable
    # from two legitimately separate rows, and would silently produce a doubled
    # DAG for the same (sample, genome).
    for _, row in df.iterrows():
        names = row["Genome"]
        if len(set(names)) != len(names):
            raise ValueError(
                f"Sample '{row['Sample_ID']}': Genome lists the same reference "
                f"more than once ({', '.join(names)})"
            )
    return df.explode("Genome", ignore_index=True)


def restrict_to_genome(df, genome):
    """Keep only the rows mapped to ``genome`` (the ``only_genome`` option).

    Runs on the exploded sheet, so a multi-genome row (``B73,W22``) keeps its
    ``B73`` copy and drops the rest. Controls are per-genome rows too, so every
    kept pulldown still finds its control, or check_table, given the whole
    sheet, says it is on other genomes. An empty ``genome`` keeps all rows.

    Raises ValueError when no row is mapped to ``genome``: a typo there would
    otherwise yield an empty sheet and a run that silently does nothing.
    """
    if not genome:
        return df
    present = sorted(set(df["Genome"]))
    if genome not in present:
        raise ValueError(
            f"only_genome '{genome}' matches no sample. Genomes in the sample "
            f"sheet: {', '.join(present) or '(none)'}"
        )
    return df[df["Genome"] == genome].reset_index(drop=True)


# ---------------------------------------------------------------------------
# Analysis key / name building
# ---------------------------------------------------------------------------

def build_analysis_key(row):
    """Build an analysis-level grouping key from a DataFrame row.

    Returns a tuple: (Assay, levels_label, IP_target, Genome)
    """
    levels_label = levels_to_label(row["Levels"])
    ip_target = row.get("IP_target", "") or ""
    return (row["Assay"], levels_label, ip_target, row["Genome"])


def build_analysis_name(row):
    """Build an analysis-level name string from a DataFrame row.

    Components are joined with '__', omitting empty parts (e.g. blank IP_target).
    Examples:
      ChIP: "ChIP_broad__WT_root__H3K9me2__ColCEN"
      RNA:  "RNAseq__WT_root__ColCEN"
    """
    key = build_analysis_key(row)
    return "__".join(part for part in key if part)


def build_control_merge_key(row):
    """Build the merge key of a control sample (Input/WCE/IgG).

    Returns a tuple: (assay, levels_label, IP_target, Genome), the assay
    without its peak type. Control rows with the same key are replicates of
    one control and are merged together. The peak type is left out, so one
    Input serving both broad and narrow ChIP IPs merges even if rep1 is
    labeled broad and rep2 narrow; the assay is kept, so a CUT&RUN IgG and a
    CUT&Tag IgG of the same Levels stay two controls (different experiments).
    """
    levels_label = levels_to_label(row["Levels"])
    ip_target = row.get("IP_target", "") or ""
    assay = _strip_peak_type(str(row.get("Assay", "") or ""))
    return (assay, levels_label, ip_target, row["Genome"])


def build_control_group_name(row):
    """Name of the merge group a control row belongs to.

    The merge key joined with '__' (``ChIP__Col0_leaf__Input__ColCEN``): the assay has
    no peak type, so it never equals the analysis name of a peak-called
    pulldown sample (``ChIP_broad__...``), and it names no replicate, so a
    merged control is never called after one of its replicates.
    """
    return "__".join(part for part in build_control_merge_key(row) if part)


def _pulldown_control_rows(df):
    """Rows some Control column names that are pulldown controls.

    RAMPAGE rows name an RNA-seq row as Control; those are no merge group
    (their group name would be the RNA-seq analysis name).
    """
    controls = identify_control_samples(df)
    rows = df[df["Sample_ID"].isin(controls)]
    if not len(rows):
        return rows
    assays = rows["Assay"].fillna("").astype(str).map(_strip_peak_type)
    return rows[assays.isin(PEAK_TYPE_ASSAYS)]


def control_group_name(control_name, df):
    """Name of the merged control of the control sample ``control_name``.

    ``control_name`` is a Sample_ID or mapped_name some pulldown row names in
    its Control column; None when it names no such control. Usually the merge
    group's name (``build_control_group_name``). For a dual-role control (it
    is peak-called itself) whose analysis group holds the same replicates,
    it is that analysis name, so the merged BAM and its pseudo-replicates
    are made once.
    """
    match = match_sample_rows(_pulldown_control_rows(df), control_name)
    if match.empty:
        return None
    row = match.iloc[0]
    group = build_control_group_name(row)
    if is_peak_call_target(row):
        analysis = build_analysis_name(row)
        if set(get_replicate_sample_ids(analysis, df)) == \
                set(get_replicate_sample_ids(group, df)):
            return analysis
    return group


# Suffix of the merged control of a merged sample whose replicates name a set
# of controls that is no whole merge group: '<analysis name>__controls'.
NAMED_CONTROLS_SUFFIX = "__controls"


def _named_controls(analysis_name, df):
    """The distinct controls the replicates of ``analysis_name`` name, in
    replicate order (mapped names). Raises ValueError when one has no row
    for that replicate's genome."""
    controls = _pulldown_control_rows(df)
    named = []
    for sid in get_replicate_sample_ids(analysis_name, df):
        ctrl = get_control_sample_id(sid, df)
        if not ctrl:
            continue
        match = match_sample_rows(controls, ctrl)
        if match.empty and not match_sample_rows(df, ctrl).empty:
            raise ValueError(
                f"The control of {sid}, {ctrl}, is not a ChIP, CUT&RUN or "
                f"CUT&Tag sample; name an Input, WCE or IgG row of the same "
                f"assay family as its Control.")
        if match.empty:
            raise ValueError(
                f"The control of {sid}, {ctrl}, has no row in the sample sheet "
                f"for that genome; map the control to every genome its samples "
                f"are mapped to.")
        name = match.iloc[0].get("mapped_name", match.iloc[0]["Sample_ID"])
        if name not in named:
            named.append(name)
    return named


def analysis_control_group(analysis_name, df):
    """Name of the merged control of the merged sample ``analysis_name``.

    The merged control holds exactly the controls its replicates name, and
    no other. When they name one control replicate, it is that replicate's
    mapped name: its final BAM is the control, with no merge job or copy.
    When those are one whole merge group, it is that group's
    merged control (``control_group_name``), shared with every sample that
    names the same controls; otherwise (some replicates of a group, or
    controls of several groups) it is ``<owner>__controls``, owner being the
    first, in name order, of the samples whose replicates name that same set,
    so they share one merged control; ``get_replicate_sample_ids`` resolves
    it to those controls. Raises
    ValueError when no replicate has a control, or one has no row for the
    genome.
    """
    named = _named_controls(analysis_name, df)
    if not named:
        raise ValueError(f"No control found for {analysis_name}")
    if len(named) == 1:
        # One control replicate: that replicate itself, no merged copy of it
        return named[0]
    group = build_control_group_name(
        match_sample_rows(_pulldown_control_rows(df), named[0]).iloc[0])
    if set(get_replicate_sample_ids(group, df)) == set(named):
        return control_group_name(named[0], df)
    return _named_controls_owner(analysis_name, set(named), df) + NAMED_CONTROLS_SUFFIX


def rampage_control_bams(name, df):
    """The RNA-seq BAMs the TSS of a RAMPAGE sample are called against, as
    their file names (``final__<mapped_name>``, ``merged__<analysis name>``);
    [] when it has none. ``name`` is a replicate's mapped name or an analysis
    name.

    A replicate's RNA-seq sample is the one its Control names or, without
    a Control, every RNA-seq replicate of its Levels and genome. A merged
    sample has those of its replicates. All the replicates of one RNA-seq
    sample are given as its merged BAM. Raises ValueError when a Control has
    no RNA-seq row for the genome.
    """
    names = get_replicate_sample_ids(name, df) or [name]
    rnaseq = df[df["Assay"] == "RNAseq"]
    found = []
    for _, row in df[df["mapped_name"].isin(names)].iterrows():
        control = get_control_sample_id(row["mapped_name"], df)
        if control:
            match = match_sample_rows(rnaseq, control)
            if match.empty:
                raise ValueError(
                    f"The control of {row['mapped_name']}, {control}, has no RNA-seq row in the "
                    f"sample sheet; map the control to every genome its samples are mapped to.")
        else:
            match = rnaseq[(rnaseq["Genome"] == row["Genome"])
                           & (rnaseq["Levels"].map(levels_to_label) == levels_to_label(row["Levels"]))]
        found += [m for m in match["mapped_name"] if m not in found]
    if len(found) > 1:
        group = build_analysis_name(match_sample_rows(rnaseq, found[0]).iloc[0])
        if set(get_replicate_sample_ids(group, df)) == set(found):
            return [f"merged__{group}"]
    return [f"final__{m}" for m in found]


def _named_controls_owner(analysis_name, named, df):
    """First, in name order, of the pulldown samples whose replicates name
    exactly the controls ``named`` (``analysis_name`` among them)."""
    owners = {analysis_name}
    for _, row in peak_callable_rows(df).iterrows():
        if row.get("Assay") not in IP_PEAK_ASSAYS:
            continue
        other = build_analysis_name(row)
        if other in owners:
            continue
        try:
            if set(_named_controls(other, df)) == named:
                owners.add(other)
        except ValueError:
            continue
    return min(owners)


def build_analysis_to_replicates(df):
    """Build a dict mapping analysis_key → list of Replicate_IDs.

    Includes every row that can be analysed in its own right, i.e. every row
    ``is_peak_call_target`` accepts. A sample that serves as another row's
    control is NOT excluded: as long as it declares a ``Control`` of its own it
    is a legitimate analysis target too (dual-role samples — e.g. an H3 ChIP
    used both as its own target and as the control for H3K9me2).
    """
    non_control = peak_callable_rows(df)
    result = {}
    for _, row in non_control.iterrows():
        key = build_analysis_key(row)
        result.setdefault(key, []).append(row["Replicate_ID"])
    return result


def get_replicate_sample_ids(analysis_name, df):
    """Get the genome-qualified replicate names for an analysis group.

    Returns ``mapped_name`` values ('{Sample_ID}__{Genome}'), not bare
    Sample_IDs: every caller uses these to build post-alignment paths, where the
    reference is part of the file's identity.

    The analysis_name can be:
    - An analysis name like "ChIP_broad__WT_cell__H3K9me2__Spombe"
    - A merged-control name like "ChIP__WT_cell__Input__Spombe"
      (``build_control_group_name``), for merging controls
    - "<analysis name>__controls": the controls that analysis's replicates
      name (``analysis_control_group``)

    Returns [] for any other name.
    """
    # Analysable rows (dual-role samples included — see build_analysis_to_replicates).
    # A dual-role sample is reachable BOTH ways: by its analysis name here, and
    # by its merge-group name below. The analysis name of a peak-called
    # pulldown row carries its peak type and a pulldown merge-group name does
    # not, so the two cannot collide.
    non_control = peak_callable_rows(df)

    result = []
    for _, row in non_control.iterrows():
        if build_analysis_name(row) == analysis_name:
            result.append(row.get("mapped_name", row["Sample_ID"]))
    if result:
        return result

    # Merged control of a merged sample whose replicates name no whole merge
    # group: exactly the controls they name (analysis_control_group).
    if analysis_name.endswith(NAMED_CONTROLS_SUFFIX):
        sample = analysis_name[:-len(NAMED_CONTROLS_SUFFIX)]
        if get_replicate_sample_ids(sample, df):
            return _named_controls(sample, df)

    # Merged control: every pulldown control row (a row some Control column
    # names) of that merge group. The group name includes the Genome, so
    # multi-genome sheets never mix references.
    for _, row in _pulldown_control_rows(df).iterrows():
        if build_control_group_name(row) == analysis_name:
            result.append(row.get("mapped_name", row["Sample_ID"]))

    return result


# ---------------------------------------------------------------------------
# Control handling
# ---------------------------------------------------------------------------

def identify_control_samples(df):
    """Return the set of Sample_IDs that are referenced as controls.

    Note: this only finds controls that some *other* row points at. Use
    ``is_peak_call_target`` to decide whether a row can be peak-called — a
    control that no IP references ("orphan control") is absent from this set.
    """
    controls = set()
    for val in df["Control"]:
        if pd.notna(val) and str(val).strip():
            controls.add(str(val).strip())
    return controls


def match_sample_rows(df, name):
    """Rows for a sample named either bare or genome-qualified.

    Pre-alignment code passes a bare ``Sample_ID``; post-alignment code passes
    the ``mapped_name`` ('{Sample_ID}__{Genome}'). Accepting both here means the
    lookup helpers work on either side of the alignment boundary without every
    caller having to know which token it holds.
    """
    match = df.loc[df["Sample_ID"] == name]
    if match.empty and "mapped_name" in df.columns:
        match = df.loc[df["mapped_name"] == name]
    return match


def is_peak_call_target(row):
    """True if a row may be enumerated as a peak-calling target.

    Peak calling for the pulldown assays (``IP_PEAK_ASSAYS``) requires a
    control, so a pulldown row is a valid target only when it declares a
    non-empty ``Control``. This is a *structural* test, unlike
    ``identify_control_samples`` which only recognizes controls that some
    other row references by Sample_ID. Two cases it catches that the
    reference-based test misses:

    - **Orphan controls**: an Input/WCE/IgG row that no IP points at. It has
      no ``Control`` of its own, so ``assign_chip_input`` cannot resolve one
      and peak calling raises "No control found".
    - **IPs missing a control**: equally un-peak-callable, and they would
      fail in exactly the same way.

    Rows of non-pulldown assays (ATAC, RNAseq, sRNA, mC, ...) return True:
    the ``Control`` column does not apply to them, and their own target
    enumeration handles them (ATAC calls peaks without a control).
    """
    if row.get("Assay") not in IP_PEAK_ASSAYS:
        return True
    control = row.get("Control")
    if control is None or pd.isna(control):
        return False
    return bool(str(control).strip())


def peak_callable_rows(df):
    """Return the subset of ``df`` that ``is_peak_call_target`` accepts.

    Single place for the row-wise mask so every caller agrees on which rows are
    analysable. Note ``.apply(axis=1)`` returns a DataFrame rather than a Series
    on an empty frame, so guard the empty case.
    """
    if not len(df):
        return df.copy()
    return df[_row_apply(df, is_peak_call_target).astype(bool)].copy()


def get_control_sample_id(sample_id, df):
    """Get the control for a given sample.

    The returned name matches the form of the input: asked with a
    genome-qualified name, the control comes back qualified with the SAME
    genome, because the caller is building a post-alignment path (the control's
    BAM) and a control aligned to a different reference would be wrong.
    """
    match = match_sample_rows(df, sample_id)
    if match.empty:
        return None
    row = match.iloc[0]
    control = str(row["Control"]).strip()
    if not control:
        return None
    # Qualify the control iff the caller used a qualified name.
    if "mapped_name" in df.columns and sample_id == row.get("mapped_name"):
        return f"{control}__{row['Genome']}"
    return control


# ---------------------------------------------------------------------------
# Analysis samples (non-control)
# ---------------------------------------------------------------------------

def get_analysis_samples(df):
    """Return a DataFrame of analysis-level samples (controls filtered out).

    Deduplicated by analysis key (one row per unique analysis group).
    When an analysis group has mixed PE/SE replicates, the analysis-level
    Read_layout is forced to SE, and a warning is printed for the assays
    whose peaks are called (PE reads are treated as SE for merged peak calling
    to avoid MACS2 errors).
    """
    import sys

    # Keep every row that can be peak-called: a pulldown row must declare a
    # Control (this drops orphan controls and IPs with no Control, which would
    # otherwise earn selected_peaks/IDR targets they can never satisfy). Being
    # referenced as someone else's control is NOT disqualifying — dual-role
    # samples get the full analysis treatment. See is_peak_call_target.
    non_control = peak_callable_rows(df)

    # Deduplicate by analysis key
    non_control["_analysis_key"] = _row_apply(
        non_control, lambda row: build_analysis_key(row)
    )

    # Detect mixed PE/SE within analysis groups before deduplication
    mixed_groups = []
    for key, group in non_control.groupby("_analysis_key"):
        layouts = group["Read_layout"].unique()
        if len(layouts) > 1:
            name = build_analysis_name(group.iloc[0])
            sids = group["Sample_ID"].tolist()
            mixed_groups.append((key, name, sids))

    deduped = non_control.drop_duplicates(subset=["_analysis_key"]).copy()
    # An analysis sample sits where its first replicate does in the sheet.
    if "sheet_row" in deduped.columns:
        first = non_control.groupby("_analysis_key")["sheet_row"].min()
        deduped["sheet_row"] = deduped["_analysis_key"].map(first)

    # Force SE for mixed groups (PE reads treated as SE for merged analysis)
    if mixed_groups:
        for key, name, sids in mixed_groups:
            mask = deduped["_analysis_key"] == key
            deduped.loc[mask, "Read_layout"] = "SE"
            if ASSAY_TO_ENV.get(key[0]) not in ("ChIP", "ATAC"):
                continue
            sid_list = ", ".join(sids)
            print(
                f"WARNING: Analysis group '{name}' has mixed PE/SE "
                f"replicates ({sid_list}). Merged peak calling will treat "
                f"all reads as SE. Per-replicate peak calls use each "
                f"sample's own layout.",
                file=sys.stderr,
            )

    deduped = deduped.drop(columns=["_analysis_key"])
    return deduped


# ---------------------------------------------------------------------------
# Field lookup
# ---------------------------------------------------------------------------

def get_sample_field(sample_id, df, field):
    """Look up a single field value by bare or genome-qualified sample name."""
    match = match_sample_rows(df, sample_id)
    if match.empty:
        return None
    return match[field].iloc[0]


# ---------------------------------------------------------------------------
# Sets of libraries and trimming settings
# ---------------------------------------------------------------------------

def sample_set_digest(names):
    """A short, stable name for a set of libraries: the first 10 hex digits of
    the SHA-1 of their sorted, de-duplicated names, one per line.

    Keys an output that is computed jointly over several libraries (the
    ShortStack run over every sRNA library of a genome) on what it was
    computed from, rather than on the analysis name, so analyses over the same
    libraries share it and analyses over different ones never overwrite each
    other's.
    """
    import hashlib
    text = "\n".join(sorted(set(str(n) for n in names)))
    return hashlib.sha1(text.encode()).hexdigest()[:10]


def trimming_setting(config, key, assay, env):
    """A fastp setting for one sample: its assay's entry, else its data type's.

    ``config[key]`` maps data types (``ChIP``, ``RNA``, ``mC``, ``sRNA``,
    ``ATAC``) to values and may also name an assay (``CUT_RUN``, ``CUT_TAG``,
    ``PBAT``, ...), which then wins for that assay's samples. ``assay`` may be
    the combined token (``CUT_TAG_broad``); the peak type is ignored. CUT&RUN
    and CUT&Tag share the ChIP data type, so without an entry of their own
    they are trimmed like ChIP -- but CUT&Tag libraries carry Tn5 adapters.
    """
    block = config[key]
    base = _strip_peak_type(assay or "")
    if base and base != env and base in block and block[base] is not None:
        return block[base]
    return block[env]


# ---------------------------------------------------------------------------
# Plot labels
# ---------------------------------------------------------------------------

def _varies(values):
    return len(set(values)) > 1


def _strip_peak_type(assay):
    return re.sub(r"_(broad|narrow)$", "", assay)


def _repeats_mark(token, mark):
    """True when an assay token says nothing the mark doesn't (ATAC/ATAC,
    RNAseq/RNAseq, sRNA/sRNA_24nt)."""
    return bool(mark) and (token == mark or mark.startswith(token + "_"))


def plot_label_parts(entries):
    """Structured plot labels: the components that tell the plotted samples apart.

    ``entries`` are the samples drawn together in one plot, one dict each:

    - ``levels``: the Levels string ('genotype:WT,tissue:root')
    - ``mark``: what was measured -- IP_target, 'mCG', the RNA type,
      'sRNA_24nt' ('' if none)
    - ``assay``: the combined assay token ('ChIP_broad', 'WGBS', ...)
    - ``replicate``: the Replicate_ID, set only where replicates are plotted
      individually ('' otherwise)
    - ``sid``: the sample id, the last-resort tiebreaker
    - ``suffix`` (optional): appended verbatim ('_plus'/'_minus' for the two
      halves of a stranded track)

    A component is shown on every label if its value differs between any of
    the entries, and dropped if it is the same for all of them: each Levels
    factor value, the mark, the assay (without its peak type, or with it when
    only the peak type differs), and the replicate. The assay is left off an
    entry whose mark already names it. Labels still identical after that get
    the full assay token, then the sample id. Returns, per entry, a list of
    ``(kind, text)`` parts in label order; ``build_plot_labels`` joins them.
    """
    n = len(entries)
    parsed = [parse_levels(e["levels"]) for e in entries]
    factors = list(OrderedDict.fromkeys(f for p in parsed for f in p))
    shown_factors = [f for f in factors if _varies(p.get(f, "") for p in parsed)]
    marks = [e.get("mark", "") for e in entries]
    full = [e.get("assay", "") for e in entries]
    base = [_strip_peak_type(a) for a in full]
    assays = base if _varies(base) else full if _varies(full) else None
    reps = [e.get("replicate", "") for e in entries]
    show_mark, show_rep = _varies(marks), _varies(reps)

    parts = []
    for i in range(n):
        row = [("level", parsed[i].get(f, "")) for f in shown_factors]
        if show_mark:
            row.append(("mark", marks[i]))
        if assays and not _repeats_mark(assays[i], marks[i]):
            row.append(("assay", assays[i]))
        if show_rep:
            row.append(("replicate", reps[i]))
        parts.append([(k, t) for k, t in row if t])

    # Two samples can agree on everything shown: ChIP_broad and ChIP_narrow of
    # one mark beside a CUT_TAG (only the base assay was shown), two Inputs of
    # one Levels serving different marks, two rows sharing a Replicate_ID.
    def tiebreak(upgrade):
        labels = _join_parts(entries, parts)
        counts = Counter(labels)
        if all(c == 1 for c in counts.values()):
            return False
        for i, lab in enumerate(labels):
            if counts[lab] > 1:
                upgrade(i)
        return True

    def seeded(i):
        # A label that fell back to its Levels keeps them once it grows a part.
        return parts[i] or [("level", levels_to_label(entries[i]["levels"]))]

    def full_assay(i):
        row = [(k, t) for k, t in seeded(i) if k != "assay"]
        if not _repeats_mark(full[i], marks[i]):
            at = next((j for j, (k, _) in enumerate(row) if k == "replicate"), len(row))
            row.insert(at, ("assay", full[i]))
        parts[i] = row

    if tiebreak(full_assay):
        def sample_id(i):
            parts[i] = seeded(i) + [("sample", entries[i]["sid"])]
        tiebreak(sample_id)
    return parts


def _join_parts(entries, parts, omit=()):
    out = []
    for e, row in zip(entries, parts):
        text = "_".join(t for k, t in row if k not in omit)
        # Never empty: one sample alone, or samples differing only in what is
        # omitted, keep their Levels.
        out.append((text or levels_to_label(e["levels"])) + e.get("suffix", ""))
    return out


def build_plot_labels(entries, omit=()):
    """Plot labels for samples drawn together; see ``plot_label_parts``.

    ``omit`` drops component kinds from the joined text after the labels are
    worked out, e.g. ``("mark",)`` names a line across the methylation-context
    panels of one plot (plot_profile_by_context in plot_profile.R), where every panel shares
    the mark.
    """
    return _join_parts(entries, plot_label_parts(entries), omit)


def legend_labels(entries, by_replicate=False, replicate_dash=False):
    """The two legends of a profile with a line per plotted column
    (Profile_pergroup__, Profile_permark__): colour names the sample, dash the
    mark. Built from the same parts as ``build_plot_labels``:

    - colour: the Levels values that vary (and the replicate, ``by_replicate``,
      when replicates are told apart by shade, plot_colours.py); the full
      Levels label when none varies. Lines of one colour share it.
    - dash: the mark and the assay where they vary, with the strand suffix of a
      stranded track's half ('plus'/'minus' alone when nothing else varies);
      '' when every line is of one mark (all lines solid, no dash legend).
      With ``replicate_dash`` (all-replicates plots whose replicates share
      their sample's colour, no shades), the replicate too, so the lines of
      one sample and mark still differ.

    Returns (colour_labels, dash_labels), one per entry.
    """
    parts = plot_label_parts(entries)
    colour_kinds = ("level", "replicate") if by_replicate else ("level",)
    dash_kinds = ("mark", "assay", "replicate") if replicate_dash else ("mark", "assay")
    colours, dashes = [], []
    for e, row in zip(entries, parts):
        text = "_".join(t for k, t in row if k in colour_kinds)
        colours.append(text or levels_to_label(e["levels"]))
        dash = "_".join(t for k, t in row if k in dash_kinds)
        suffix = e.get("suffix", "")
        dashes.append(dash + suffix if dash else suffix.lstrip("_"))
    return colours, dashes


def check_unique_labels(labels, where):
    """Fail at DAG build if two plotted samples still share a label.

    A duplicate label draws two samples under one name, and in the UpSet
    plots merges them into one set. build_plot_labels should leave none; this
    guards against a builder that bypasses it. Also used on the plot keys,
    which name matrix columns and browser scratch files.
    """
    dups = [lab for lab, c in Counter(labels).items() if c > 1]
    if dups:
        raise ValueError(
            f"Duplicate plot labels in {where}: {', '.join(dups)}. Assay and "
            "Sample_ID did not tell these samples apart; please report this."
        )


# ---------------------------------------------------------------------------
# Columns derived from the sample sheet
# ---------------------------------------------------------------------------

def read_source(row):
    """(seq_id, path) of a sample-sheet row's input (get_seq_id_and_path)."""
    return get_seq_id_and_path(row["Read_files"], row["Read_layout"])


def source_present(path):
    """False when a local file of a read_source path ("SRA", a file or URL,
    or files joined by '+' and ',') is missing; remote inputs count as there."""
    if path == "SRA":
        return True
    return all(_is_remote(p) or os.path.exists(p)
               for p in re.split(r"[+,]", path) if p)


def add_derived_columns(df):
    """Fold Peak_type into Assay and add the columns the rules key on.

    Assay becomes the combined token (``ChIP_broad``); adds line (the first
    Levels value, the Group column of the stats tables), sample_type (the mark:
    IP_target for a pulldown, else the Assay), levels_label, env and
    mapped_name.
    """
    df = df.copy()

    # Fold (Assay, Peak_type) into the internal *combined* assay token (e.g.
    # 'ChIP' + 'broad' -> 'ChIP_broad') that every downstream rule, analysis
    # name, and env/peaktype lookup keys on. check_table runs on the separated
    # form BEFORE this, so bad Peak_type values are reported there rather than
    # silently combined here.
    df["Assay"] = _row_apply(
        df, lambda r: combine_assay_peaktype(r["Assay"], r["Peak_type"])
    ) if len(df) else df["Assay"]

    # line: the first Levels value
    def _first_level(levels_str):
        vals = list(parse_levels(levels_str).values())
        return vals[0] if vals else ""

    df["line"] = df["Levels"].apply(_first_level)

    # sample_type: IP_target for IP-with-peaks assays, else Assay
    def _derive_sample_type(row):
        if row["Assay"] in IP_PEAK_ASSAYS:
            return row["IP_target"] if row["IP_target"] else row["Assay"]
        return row["Assay"]

    df["sample_type"] = _row_apply(df, _derive_sample_type)

    df["levels_label"] = df["Levels"].apply(levels_to_label)
    df["env"] = df["Assay"].map(ASSAY_TO_ENV)

    # Pre-alignment paths use the bare Sample_ID (one download and trim
    # serves every reference); alignment onward uses mapped_name, so two
    # genomes never share a file name. Neither half may hold '__', so
    # rsplit('__', 1) gives the pair back.
    df["mapped_name"] = df["Sample_ID"].astype(str) + "__" + df["Genome"].astype(str)

    return df
