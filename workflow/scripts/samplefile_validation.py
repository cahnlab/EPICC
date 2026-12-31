"""Validation of sample sheets.

Implements the rules defined in dev/docs/sample-sheet-spec.md.
"""

import difflib
import gzip
import os
import re
import zlib

import pandas as pd

from scripts.aligned_input import bare_path
from scripts.browser_extra_tracks import normalize_extra_tracks
from scripts.config_validation import go_name_problem, name_problem
from scripts.rfam_classes import depletion_enabled
from scripts.sample_sheet import (
    VALID_ASSAYS, ASSAY_TO_ENV, IP_PEAK_ASSAYS,
    PEAK_TYPE_ASSAYS, VALID_PEAK_TYPES, _strip_version_suffix, sample_id_parts,
)

_SRA_REGEX = re.compile(r'^[SDE]RR\d+$')


def _file_kind(name):
    """'sra', 'fastq', 'bam', 'sam', 'bedmethyl' or 'other', from the name."""
    base = _strip_version_suffix(bare_path(name)).lower()
    if _SRA_REGEX.match(name):
        return "sra"
    if base.endswith(".bam"):
        return "bam"
    if base.endswith(".sam"):
        return "sam"
    if base.endswith((".bed.gz", ".bedmethyl.gz")):
        return "bedmethyl"
    if base.endswith((".fastq.gz", ".fq.gz", ".fastq", ".fq")):
        return "fastq"
    return "other"


# Assays that may declare a Control sample. RAMPAGE is normalized against
# an RNA-seq Control rather than an IP-style Input/IgG, but the Control
# field semantics (Sample_ID reference, chains at most two deep) are the same.
_CONTROL_ASSAYS = IP_PEAK_ASSAYS | {"RAMPAGE"}

# IP_target values that mark a row as a control rather than an IP. Used only to
# soften warnings (a control row having no Control of its own is expected);
# never to decide pipeline behavior, since IP_target is freetext.
_CONTROL_IP_TARGETS = {"input", "wce", "igg", "control", "mock"}


def _is_url(path):
    """Return True if the path looks like an HTTP(S) URL."""
    return path.startswith("http://") or path.startswith("https://")


def resolve_data_path(path, repo_folder=None):
    """Resolve a possibly-relative path to a bundled data file.

    Absolute paths, URLs, and paths that already exist relative to the working
    directory are returned unchanged (git-clone runs and user-supplied files).
    Otherwise, when ``repo_folder`` is given and the path exists under it,
    return that — this is how bundled defaults (e.g. ``data/...``) are found in
    installed mode, where the pipeline ships at ``$PREFIX/share/epicc/`` and
    jobs do not run from the repo root. Generic by design: any path under
    ``repo_folder`` resolves, so new files dropped into ``data/`` need no
    special-casing. Falls back to the original path so a missing file reports
    what the user actually set.
    """
    if not path:
        return path
    p = str(path)
    if _is_url(p) or os.path.isabs(p) or os.path.exists(p):
        return p
    if repo_folder:
        bundled = os.path.join(repo_folder, p)
        if os.path.exists(bundled):
            return bundled
    return p


def _is_s3_uri(path):
    """Return True if the path is an ``s3://bucket/key`` URI."""
    return path.startswith("s3://")


def _is_local_path(token):
    """True if a Read_files component entry is a local filesystem path.

    Excludes empty strings, SRA-style accessions, HTTP(S) URLs, and s3:// URIs.
    Remote inputs are never probed at validation time — we do not touch the
    network to check whether they exist.
    """
    if not token:
        return False
    if _SRA_REGEX.match(token):
        return False
    if _is_url(token) or _is_s3_uri(token):
        return False
    return True


def _cell(row, column):
    """The text of a cell, "" when it is empty."""
    value = row.get(column, "")
    return "" if pd.isna(value) else str(value).strip()


def _not_one_of(column, value, allowed):
    words = ", ".join(allowed)
    return f"{column} is empty; it must be one of {words}" if not value else \
        f"{column} must be one of {words}, got '{value}'"


def _reads_of(read_files):
    """The reads of a Read_files cell, whatever its spaces and the order of its
    '+'-joined runs."""
    return sorted(tuple(f.strip() for f in comp.split(",")) for comp in read_files.split("+"))


def _row_number(row):
    """A row's place in the sheet, from 1."""
    return int(row["sheet_row"]) + 1


def check_table(tab, check_paths=True, sheet=None):
    """Validate a sample sheet DataFrame.

    When ``check_paths`` is True (default), local Read_files paths are checked
    for existence on disk. Pass ``check_paths=False`` for dry-run-style
    validation where the inputs may not yet be staged.

    ``sheet`` is the whole sheet when ``tab`` holds its rows for one genome
    only (``restrict_to_genome``): a Control that is in the sheet, on other
    genomes, is reported as such.

    Raises ValueError with all collected error messages if validation fails.
    """
    errors = []
    warnings = []
    # (number, row): a row's place in the sheet, from 1. read_sample_sheet sorts
    # the rows, and repeats one that lists several genomes.
    rows = [(_row_number(row) if "sheet_row" in tab else i, row)
            for i, (_, row) in enumerate(tab.iterrows(), start=1)]
    rows.sort(key=lambda numbered: numbered[0])

    # --- Sample_ID: derived, unique, filesystem-safe ---
    # read_sample_sheet derives Sample_ID from Levels/Assay/IP_target/
    # Replicate_ID (derive_sample_id), so every problem with it is really a
    # problem with one of those fields, and is reported against that field.
    # The checks on the joined ID stay as a backstop for frames built in code.
    sample_ids = set()
    first_row_for = {}  # (Sample_ID, Genome) -> row number
    first_row = {}  # Sample_ID -> (row number, row)
    for i, row in rows:
        sid = _cell(row, "Sample_ID")
        if not sid:
            errors.append(
                f"[X] Row #{i}: Sample_ID could not be derived — it needs "
                f"Levels, Replicate_ID, a known Assay and, for "
                f"{'/'.join(sorted(PEAK_TYPE_ASSAYS))}, IP_target"
            )
            continue
        part_errors = []
        for col, val in sample_id_parts(row) or []:
            problem = name_problem(val)
            if problem:
                part_errors.append(f"[X] Row #{i} '{sid}': {col} value '{val}' {problem}")
        errors.extend(part_errors)
        if not part_errors and name_problem(sid):
            errors.append(f"[X] Row #{i} '{sid}': Sample_ID {name_problem(sid)}")
        # Keyed on (Sample_ID, Genome): one sheet row mapped to several
        # references is exploded into one row per reference upstream, and those
        # legitimately share a Sample_ID. Two rows with the same ID AND the same
        # genome are still a genuine duplicate.
        genome_key = _cell(row, "Genome")
        if (sid, genome_key) in first_row_for:
            errors.append(
                f"[X] Row #{i} '{sid}': same Sample_ID as row "
                f"#{first_row_for[(sid, genome_key)]} for genome '{genome_key}'. "
                f"Sample_ID is derived from Levels, Assay, IP_target and "
                f"Replicate_ID, so the two rows must differ in one of them. "
                f"Several sequencing runs of one library belong in a single "
                f"row, their Read_files joined with '+'."
            )
        else:
            first_row_for[(sid, genome_key)] = i
            # The reads are downloaded and trimmed once for every genome.
            j, other = first_row.setdefault(sid, (i, row))
            for column, reads in (("Read_files", _reads_of), ("Read_layout", str)):
                mine, theirs = _cell(row, column), _cell(other, column)
                if mine and theirs and reads(mine) != reads(theirs):
                    errors.append(
                        f"[X] Row #{i} '{sid}': {column} '{mine}' is not that of row "
                        f"#{j}, the same sample on another genome. A sample has the "
                        f"same reads on every genome; other reads need another "
                        f"Replicate_ID."
                    )
        sample_ids.add(sid)

    # --- Assay: controlled vocabulary ---
    for i, row in rows:
        assay = _cell(row, "Assay")
        if assay not in VALID_ASSAYS:
            errors.append(
                f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': "
                f"{_not_one_of('Assay', assay, sorted(VALID_ASSAYS))}"
            )

    # --- Genome: required; may be a comma-separated list of references ---
    # A sample mapped to several genomes is one row with one set of reads, so
    # the reads are fetched and trimmed once. Each name becomes part of file
    # names, '{Sample_ID}__{Genome}', which are split on the last '__'.
    for i, row in rows:
        raw = _cell(row, "Genome")
        sid = _cell(row, "Sample_ID")
        if not raw:
            errors.append(f"[X] Row #{i} '{sid}': Genome is required")
            continue
        names = [g.strip() for g in raw.split(",") if g.strip()]
        if not names:
            errors.append(f"[X] Row #{i} '{sid}': Genome is required")
            continue
        # `names` is normally a single entry: read_sample_sheet explodes
        # multi-genome rows before this runs. The list handling covers frames
        # built directly, e.g. in tests. Duplicates are caught in
        # explode_genomes, the only place that sees the unexploded list.
        for g in names:
            problem = name_problem(g)
            if problem:
                errors.append(f"[X] Row #{i} '{sid}': Genome '{g}' {problem}")

    # --- Levels: required, consistent factors ---
    all_factors = []
    first_of_label = {}  # the levels joined with '_' -> (row number, levels)
    for i, row in rows:
        levels = _cell(row, "Levels")
        if not levels:
            errors.append(f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': Levels is required")
            continue
        pairs = levels.split(",")
        factor_names = []
        for pair in pairs:
            pair = pair.strip()
            if ":" not in pair:
                errors.append(
                    f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': "
                    f"Levels entry '{pair}' must be 'factor:level' format"
                )
            else:
                factor, level = pair.split(":", 1)
                if not factor.strip() or not level.strip():
                    errors.append(
                        f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': "
                        f"empty factor name or level in Levels"
                    )
                # Labels built from levels reach the UpSet scripts as
                # label=type pairs, so '=' is reserved.
                if "=" in pair:
                    errors.append(
                        f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': "
                        f"Levels entry '{pair}' must not contain '='"
                    )
                # the second level would take the first one's place, and
                # samples that differ in the first would merge as replicates
                if factor.strip() and factor.strip() in factor_names:
                    errors.append(
                        f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': "
                        f"factor '{factor.strip()}' is given twice in Levels"
                    )
                factor_names.append(factor.strip())
        # Samples with one label are replicates of one another, in every file
        # name and plot
        values = [p.split(":", 1)[1].strip() for p in pairs if ":" in p]
        first, same_label = first_of_label.setdefault("_".join(values), (i, values))
        if values != same_label:
            errors.append(
                f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': its Levels ({', '.join(values)}) and "
                f"those of row #{first} ({', '.join(same_label)}) give one name, "
                f"'{'_'.join(values)}', so the two samples would be merged; change a level"
            )
        # Store the sheet row number alongside the factors: rows with blank
        # Levels are skipped above, so a positional index would misreport
        # which row mismatched.
        all_factors.append((i, factor_names))

    # Check consistent factor count and names
    if all_factors:
        ref_row, ref_factors = all_factors[0]
        for row_num, factors in all_factors[1:]:
            if len(factors) != len(ref_factors):
                errors.append(
                    f"[X] Row #{row_num}: Levels has {len(factors)} factors, "
                    f"expected {len(ref_factors)} (matching row {ref_row})"
                )
            elif factors != ref_factors:
                errors.append(
                    f"[X] Row #{row_num}: Levels factor names {factors} "
                    f"don't match row {ref_row} {ref_factors}"
                )

    # --- Replicate_ID: required ---
    for i, row in rows:
        rep = _cell(row, "Replicate_ID")
        if not rep:
            errors.append(f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': Replicate_ID is required")

    # --- Read_layout: SE or PE ---
    for i, row in rows:
        layout = _cell(row, "Read_layout")
        if layout not in ("SE", "PE"):
            errors.append(
                f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': "
                f"{_not_one_of('Read_layout', layout, ('SE', 'PE'))}"
            )
        elif layout == "PE" and _cell(row, "Assay") == "sRNA":
            # The sRNA steps take one read file (trim__R0): a pair would be
            # downloaded and trimmed as single-end, keeping R1 alone.
            errors.append(
                f"[X] Row #{i} '{_cell(row, 'Sample_ID')}': Small RNA libraries "
                "are single-end by nature (inserts are shorter than a single read), "
                "so paired-end is not supported; set Read_layout to SE"
            )

    # --- Read_files: required, SRA or paths ---
    for i, row in rows:
        read_files = _cell(row, "Read_files")
        layout = _cell(row, "Read_layout")
        assay = _cell(row, "Assay")
        sid = _cell(row, "Sample_ID")
        if not read_files:
            errors.append(f"[X] Row #{i} '{sid}': Read_files is required")
            continue

        components = [c.strip() for c in read_files.split("+")]
        if len(components) > 1:
            # '+'-merge concatenates components after download. Supported for
            # SRA accessions and FASTQ files; BAM (needs samtools merge) and
            # bedMethyl (counts must be summed, not concatenated) are not, and
            # components of different types may not be mixed.
            kinds = {_file_kind(c.split(",")[0].strip()) for c in components}
            unmergeable = kinds & {"bam", "bedmethyl", "other"}
            if len(kinds) > 1:
                errors.append(
                    f"[X] Row #{i} '{sid}': '+'-merge components must all be the "
                    f"same type (got {sorted(kinds)})"
                )
            elif unmergeable:
                bad = sorted(unmergeable)[0]
                errors.append(
                    f"[X] Row #{i} '{sid}': '+'-merge is not supported for {bad} "
                    f"inputs (only SRA accessions and FASTQ files); merge upstream instead"
                )
        takes = ("bam", "bedmethyl") if assay == "dmC" else ("sra", "fastq", "bam")
        for comp in components:
            # Each component is an SRA run, or a file or a pair of files
            files_in_comp = [f.strip() for f in comp.split(",")]
            # s3:// URIs must name both a bucket and a key. Caught here so a
            # typo reports as a validation error rather than raising from
            # s3_uri_to_https midway through DAG construction.
            malformed = [f for f in files_in_comp if _is_s3_uri(f)
                         and not all(f[len("s3://"):].partition("/"))]
            if malformed:
                errors.append(f"[X] Row #{i} '{sid}': malformed S3 URI '{malformed[0]}' — "
                              f"expected 's3://bucket/key'")
                continue
            kinds = [_file_kind(f) for f in files_in_comp]
            if "sam" in kinds:
                # Alignments come as BAM only (any assay; dmC's modBAM)
                errors.append(
                    f"[X] Row #{i} '{sid}': SAM files are not accepted; convert "
                    f"to BAM (samtools view -b -o file.bam file.sam)"
                )
                continue
            if any(kind not in takes for kind in kinds):
                wanted = ("a BAM with modified bases (.bam) or a bedMethyl file (.bed.gz, .bedmethyl.gz)"
                          if assay == "dmC" else
                          "an SRA run, FASTQ files (.fastq.gz, .fq.gz, .fastq, .fq) or a BAM (.bam)")
                errors.append(f"[X] Row #{i} '{sid}': Read_files '{comp}' must be {wanted}")
                continue
            if len(set(kinds)) > 1:
                errors.append(f"[X] Row #{i} '{sid}': Read_files '{comp}' mixes files of different types")
            elif kinds[0] == "sra" and len(kinds) > 1:
                errors.append(f"[X] Row #{i} '{sid}': Read_files '{comp}': join the SRA runs of one "
                              f"library with '+', not ','")
            elif kinds[0] == "fastq" and layout == "PE" and len(kinds) == 1:
                errors.append(
                    f"[X] Row #{i} '{sid}': Read_layout is PE but Read_files "
                    f"has only one path (expected comma-separated pair)"
                )
            elif kinds[0] == "fastq" and layout == "PE" and len(kinds) > 2:
                errors.append(f"[X] Row #{i} '{sid}': Read_layout is PE but Read_files '{comp}' "
                              f"has {len(kinds)} comma-separated paths (expected R1,R2)")
            elif len(kinds) > 1 and (layout == "SE" or assay == "dmC"):
                errors.append(
                    f"[X] Row #{i} '{sid}': "
                    + ("dmC takes a single file but" if assay == "dmC" else "Read_layout is SE but")
                    + " Read_files has multiple comma-separated paths"
                )

    # --- Read_files: each run or file once ---
    seen_inputs = {}  # path/accession -> Sample_ID
    for i, row in rows:
        read_files = _cell(row, "Read_files")
        sid = _cell(row, "Sample_ID")
        if not read_files:
            continue
        entries = [f.strip() for comp in read_files.split("+") for f in comp.split(",")]
        for f in dict.fromkeys(entries):
            if f and entries.count(f) > 1:
                errors.append(
                    f"[X] Row #{i} '{sid}': Read_files names '{f}' more than once; "
                    f"give each run or file once"
                )
            if f:
                if f in seen_inputs and seen_inputs[f] != sid:
                    errors.append(
                        f"[X] Row #{i} '{sid}': Read_files entry '{f}' is also "
                        f"used by '{seen_inputs[f]}'"
                    )
                else:
                    # Same Sample_ID reusing its own reads is the multi-genome
                    # case (one library, several references), not a clash.
                    seen_inputs[f] = sid

    # --- Read_files: local path existence check ---
    # For SRA accessions and HTTP(S) URLs we can't (or won't) probe ahead of
    # time; for local paths, fail fast if they don't exist on disk.
    if check_paths:
        for i, row in rows:
            read_files = _cell(row, "Read_files")
            sid = _cell(row, "Sample_ID")
            if not read_files:
                continue
            for comp in (c.strip() for c in read_files.split("+")):
                for f in (x.strip() for x in comp.split(",")):
                    if _is_local_path(f) and not os.path.exists(f):
                        errors.append(
                            f"[X] Row #{i} '{sid}': Read_files path '{f}' does not exist"
                        )

    # --- IP_target: required for ChIP, blank for others ---
    for i, row in rows:
        assay = _cell(row, "Assay")
        ip_target = _cell(row, "IP_target")
        sid = _cell(row, "Sample_ID")
        if assay in IP_PEAK_ASSAYS:
            if not ip_target:
                errors.append(
                    f"[X] Row #{i} '{sid}': IP_target is required for {assay}"
                )
        else:
            if ip_target:
                errors.append(
                    f"[X] Row #{i} '{sid}': IP_target must be blank for {assay}"
                )

    # --- Control: warn when a pulldown IP has none (it can't be peak-called) ---
    # Peak calling needs a control, so such a sample is silently dropped from
    # the peak-target set (see is_peak_call_target). Control rows themselves
    # (Input/WCE/IgG) legitimately have no Control, so they are not flagged.
    for i, row in rows:
        assay = _cell(row, "Assay")
        if assay not in IP_PEAK_ASSAYS:
            continue
        ip_target = _cell(row, "IP_target")
        control = _cell(row, "Control")
        sid = _cell(row, "Sample_ID")
        if not control and ip_target.lower() not in _CONTROL_IP_TARGETS:
            warnings.append(
                f"[!] Row #{i} '{sid}': {assay} sample with IP_target "
                f"'{ip_target}' has no Control — it will not be peak-called. "
                f"Set Control to the (derived) Sample_ID of its Input/WCE/IgG, or leave "
                f"it out if this row is itself a control."
            )

    # --- Control: reference validation ---
    for i, row in rows:
        assay = _cell(row, "Assay")
        control = _cell(row, "Control")
        sid = _cell(row, "Sample_ID")
        if control:
            if assay not in _CONTROL_ASSAYS:
                errors.append(
                    f"[X] Row #{i} '{sid}': Control is not allowed for {assay}"
                )
            elsewhere = [] if sheet is None else [
                _row_number(r) for _, r in sheet[sheet["Sample_ID"] == control].iterrows()]
            if control not in sample_ids and not elsewhere:
                close = difflib.get_close_matches(control, sorted(sample_ids), n=3)
                hint = (f" — did you mean {', '.join(repr(c) for c in close)}?"
                        if close else "")
                errors.append(
                    f"[X] Row #{i} '{sid}': Control '{control}' does not match "
                    f"any Sample_ID in the sheet{hint} (Sample_IDs are derived: "
                    f"'{{level values}}_ChIP_{{IP_target}}_{{Replicate_ID}}' for ChIP)"
                )
            else:
                # Peaks and TSS are called against the control's BAM on the
                # sample's own genome.
                genome = _cell(row, "Genome")
                if genome and (control, genome) not in first_row_for:
                    errors.append(
                        f"[X] Row #{i} '{sid}': Control '{control}' (row "
                        f"#{first_row[control][0] if control in first_row else min(elsewhere)}) "
                        f"is not mapped to genome "
                        f"'{genome}'; add '{genome}' to its Genome, or choose "
                        f"another Control"
                    )
            # A sample cannot be its own control.
            if control == sid:
                errors.append(
                    f"[X] Row #{i} '{sid}': Control refers to the sample itself"
                )
            # Control depth: at most one extra level. X -> Y is always fine, and
            # Y may declare its own Control Z — that is the *dual-role* case: a
            # sample serving as another row's control while also being analysed
            # in its own right (e.g. an H3 ChIP that is both H3K9me2's control
            # and normalized against Input). But Z must not have a Control of
            # its own. Peak calling only ever resolves one step, so depth 2 is
            # all the pipeline can express; bounding it here also makes cycles
            # impossible, since any loop forces some row to be its own
            # grandparent-with-a-Control and trips this check.
            ctrl_row = tab[tab["Sample_ID"] == control]
            if not ctrl_row.empty:
                ctrl_ctrl = _cell(ctrl_row.iloc[0], "Control")
                if ctrl_ctrl:
                    gp_row = tab[tab["Sample_ID"] == ctrl_ctrl]
                    if not gp_row.empty:
                        gp_ctrl = _cell(gp_row.iloc[0], "Control")
                        if gp_ctrl:
                            errors.append(
                                f"[X] Row #{i} '{sid}': control chain is too "
                                f"deep — '{control}' -> '{ctrl_ctrl}' -> "
                                f"'{gp_ctrl}'. A control may have its own "
                                f"Control (dual-role), but that one must not."
                            )

    # --- Peak_type: analytical parameter (broad/narrow) ---
    # Required only where peaks are called: a pulldown row with a Control (the
    # same test as is_peak_call_target). Optional on a control-only row, which
    # calls no peaks. Blank for every other assay.
    for i, row in rows:
        assay = _cell(row, "Assay")
        peak_type = _cell(row, "Peak_type")
        control = _cell(row, "Control")
        sid = _cell(row, "Sample_ID")
        if assay in PEAK_TYPE_ASSAYS:
            if peak_type and peak_type not in VALID_PEAK_TYPES:
                errors.append(
                    f"[X] Row #{i} '{sid}': Peak_type '{peak_type}' not in "
                    f"{sorted(VALID_PEAK_TYPES)}"
                )
            elif not peak_type and control:
                errors.append(
                    f"[X] Row #{i} '{sid}': Peak_type is required for {assay} "
                    f"rows that call peaks (one of {sorted(VALID_PEAK_TYPES)}). "
                    f"Leave it blank only for a control-only row, which declares "
                    f"no Control of its own."
                )
        elif peak_type:
            errors.append(
                f"[X] Row #{i} '{sid}': Peak_type must be blank for {assay}"
            )

    # A row that lists several genomes repeats what it is told.
    for w in dict.fromkeys(warnings):
        print(w)

    if errors:
        full_message = "\n".join(dict.fromkeys(errors))
        raise ValueError(
            f"The sample sheet has errors. Fix them and run again (rows are numbered "
            f"without the header and comment lines).\n{full_message}"
        )


def check_genome_config(tab, config, check_paths=True, repo_folder=None):
    """Validate that config['genomes'] has required fields for all genomes in the sample sheet.

    When ``check_paths`` is True (default), local genome-config file paths
    (``fasta_file``, ``gff_file``, ``gtf_file``, ``te_file``,
    ``structural_rna_fafile``, ``gaf_file``, ``gene_info_file``) are checked
    for existence on disk. URLs are skipped, except that
    ``structural_rna_fafile`` can't be one.
    ``repo_folder``, when given, lets relative paths resolve against the
    install tree (bundled data) the same way the workflow resolves them at
    run time — so installed-mode defaults like ``data/...`` validate correctly.

    Raises ValueError with all collected error messages if validation fails.
    """
    errors = []
    genomes_cfg = config.get("genomes", {})

    # Collect which envs are used per genome
    genome_envs = {}
    for _, row in tab.iterrows():
        genome = str(row.get("Genome", "")).strip()
        assay = str(row.get("Assay", "")).strip()
        env = ASSAY_TO_ENV.get(assay)
        if genome:
            genome_envs.setdefault(genome, set())
            if env:
                genome_envs[genome].add(env)

    for genome, envs in genome_envs.items():
        if genome not in genomes_cfg:
            errors.append(
                f"[X] Genome '{genome}': no entry in config['genomes']. "
                f"Add it to the genomes: section of your options file."
            )
            continue

        gcfg = genomes_cfg[genome]

        # Always required
        for field in ("fasta_file", "gff_file"):
            if not gcfg.get(field):
                errors.append(f"[X] Genome '{genome}': missing required field '{field}'")

        # Local path existence checks (URLs are skipped). gtf_file (derived
        # from gff_file), te_file and alt_te_file (epicc --te-file) are
        # optional. fasta_file and gff_file are required above.
        if check_paths:
            for field in ("fasta_file", "gff_file", "gtf_file", "te_file", "alt_te_file"):
                val = gcfg.get(field)
                if val and not _is_url(val) \
                        and not os.path.exists(resolve_data_path(val, repo_folder)):
                    errors.append(
                        f"[X] Genome '{genome}': {field} '{val}' does not exist"
                    )

        # structural_rna_fafile is optional: auto-derived via Infernal when absent
        if check_paths and "sRNA" in envs and depletion_enabled(config):
            srna_fa = gcfg.get("structural_rna_fafile")
            if srna_fa and _is_url(srna_fa):
                errors.append(
                    f"[X] Genome '{genome}': structural_rna_fafile '{srna_fa}' "
                    f"must be a file on this machine: download it first"
                )
            elif srna_fa and not os.path.exists(resolve_data_path(srna_fa, repo_folder)):
                errors.append(
                    f"[X] Genome '{genome}': structural_rna_fafile '{srna_fa}' "
                    f"does not exist"
                )

        # GO fields when GO: true
        if config.get("GO", False) and "RNA" in envs:
            for field in ("genus", "species", "gaf_file", "gene_info_file"):
                if not gcfg.get(field):
                    errors.append(
                        f"[X] Genome '{genome}': missing '{field}' (required when GO: true)"
                    )
                elif field in ("genus", "species") and go_name_problem(str(gcfg[field])):
                    errors.append(f"[X] Genome '{genome}': {field} '{gcfg[field]}' "
                                  f"{go_name_problem(str(gcfg[field]))}")
            # Existence check for the GO annotation files
            if check_paths:
                for field in ("gaf_file", "gene_info_file"):
                    val = gcfg.get(field)
                    if val and not _is_url(val) \
                            and not os.path.exists(resolve_data_path(val, repo_folder)):
                        errors.append(
                            f"[X] Genome '{genome}': {field} '{val}' does not exist"
                        )

        # te_analysis builds TE heatmaps/profiles for every genome (and sRNA
        # counts on TEs), so each one needs a TE annotation.
        if config.get("te_analysis", False) \
                and not gcfg.get("te_file") and not gcfg.get("alt_te_file"):
            errors.append(
                f"[X] Genome '{genome}': te_analysis is on but no TE annotation "
                f"is set. Add te_file under genomes: {genome}: in the options "
                f"file, pass --te-file PATH (with --ref-genome {genome} if the "
                f"sample sheet has several genomes), or turn TE analyses off "
                f"with --no-te-analysis (te_analysis: false)."
            )

    # motif_ref_genome must reference a valid genome when motifs are enabled
    if config.get("motifs", False):
        motif_genome = config.get("motif_ref_genome", "")
        if motif_genome and motif_genome not in genomes_cfg:
            errors.append(
                f"[X] motif_ref_genome '{motif_genome}' not found in config['genomes']"
            )

    if errors:
        full_message = "\n".join(errors)
        raise ValueError(
            f"The genomes of the options file have errors. Fix them and run again.\n{full_message}"
        )


# ---------------------------------------------------------------------------
# Extra output target file format validation (Snakefile-driven analyses)
# ---------------------------------------------------------------------------

def _iter_data_lines(path):
    """Yield (line_number, columns) for non-comment, non-blank rows in a TSV,
    gzipped or not.

    The first non-blank line is yielded even if it looks like a header — the
    caller decides whether to treat it as one based on column-1 content.
    Raises ValueError on a file that can't be read as text.
    """
    try:
        with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
            for i, line in enumerate(fh, start=1):
                line = line.rstrip("\n")
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                yield i, line.split("\t")
    except (OSError, EOFError, UnicodeDecodeError, zlib.error) as e:
        raise ValueError(f"can't read {path} as text ({e})") from None


def _looks_like_header(cols):
    """Heuristic: a BED first row is a header if cols[1]/cols[2] aren't ints."""
    if len(cols) < 3:
        return False
    try:
        int(cols[1]); int(cols[2])
        return False
    except (ValueError, IndexError):
        return True


def browser_region_lines(path):
    """The line numbers of the regions of a browser target file: its lines
    without the comments, the blank ones and a header. Raises ValueError on a
    file with errors."""
    errors = []
    _validate_browser_target_file(path, errors)
    if errors:
        raise ValueError("\n".join(errors))
    lines = list(_iter_data_lines(path))
    return [number for number, cols in (lines[1:] if lines and _looks_like_header(lines[0][1]) else lines)]


def _validate_browser_target_file(path, errors):
    """Validate the browser_target_file's extended-BED schema.

    Each data row must be:
        chrom \t start \t end \t label \t binsize [\t htstart \t htwidth]

    where label is a non-empty string not beginning with '-' (so deeptools
    doesn't mis-parse it as a flag), binsize is an integer >= 1, and the
    optional htstart/htwidth columns are comma-separated coordinates and
    widths. The first row may be a header (column 2/3 non-integer).
    """
    first, saw_data = True, False
    for lineno, cols in _iter_data_lines(path):
        header, first = first and _looks_like_header(cols), False
        if header:
            continue
        saw_data = True
        if len(cols) < 5:
            errors.append(
                f"[X] browser_target_file '{path}' line {lineno}: expected "
                f"at least 5 tab-separated columns "
                f"(chrom, start, end, label, binsize), got {len(cols)}"
            )
            continue
        chrom, start_s, end_s, label, binsize_s = cols[:5]
        try:
            start, end = int(start_s), int(end_s)
            if start < 0 or end <= start:
                errors.append(
                    f"[X] browser_target_file '{path}' line {lineno}: "
                    f"invalid coordinates start={start_s} end={end_s}"
                )
        except ValueError:
            errors.append(
                f"[X] browser_target_file '{path}' line {lineno}: "
                f"start/end not integers (start={start_s!r}, end={end_s!r})"
            )
        if not label or label.startswith("-"):
            errors.append(
                f"[X] browser_target_file '{path}' line {lineno}: label "
                f"{label!r} must be non-empty and must not start with '-' "
                f"(would be misinterpreted as a CLI flag downstream)"
            )
        try:
            bs = int(binsize_s)
            if bs < 1:
                errors.append(
                    f"[X] browser_target_file '{path}' line {lineno}: "
                    f"binsize must be >= 1, got {bs}"
                )
            elif start_s.isdigit() and end_s.isdigit() and bs > int(end_s) - int(start_s) > 0:
                errors.append(
                    f"[X] browser_target_file '{path}' line {lineno}: the bin size "
                    f"({bs}) is larger than the region ({int(end_s) - int(start_s)} bp)"
                )
        except ValueError:
            errors.append(
                f"[X] browser_target_file '{path}' line {lineno}: binsize "
                f"{binsize_s!r} is not an integer"
            )
        # Optional htstart/htwidth: pair-or-neither, comma-separated ints
        ht_start = cols[5] if len(cols) > 5 else ""
        ht_width = cols[6] if len(cols) > 6 else ""
        if (ht_start and not ht_width) or (ht_width and not ht_start):
            errors.append(
                f"[X] browser_target_file '{path}' line {lineno}: htstart "
                f"and htwidth must both be present or both absent"
            )
        for label_, val in (("htstart", ht_start), ("htwidth", ht_width)):
            if not val:
                continue
            for tok in val.split(","):
                try:
                    v = int(tok)
                    if v < 0:
                        raise ValueError
                except ValueError:
                    errors.append(
                        f"[X] browser_target_file '{path}' line {lineno}: "
                        f"{label_} entry {tok!r} is not a non-negative integer"
                    )
    if not saw_data:
        errors.append(
            f"[X] browser_target_file '{path}' has no data rows"
        )


def _srna_region(ext, number, cols):
    """(name, place) of the region a line of srna_target_file gives, as
    ShortStack reads it (the format told by the file's extension), or None for
    a line it leaves out. Raises ValueError with what is wrong."""
    if ext == ".bed":
        if len(cols) < 3 or not (cols[1].isdigit() and cols[2].strip().isdigit()):
            raise ValueError("a BED line needs at least three columns separated by tabs, with whole "
                             "numbers in columns 2 and 3 (start a header with '#')")
        name = cols[3] if len(cols) > 3 else None
        place = f"{cols[0]}:{int(cols[1]) + 1}-{cols[2].strip()}"
    elif ext in (".gff", ".gff3"):
        if len(cols) != 9:
            raise ValueError(f"a GFF line needs nine columns separated by tabs, got {len(cols)}")
        found = re.search("ID=([^;]+)", cols[8]) or re.search("Name=([^;]+)", cols[8])
        name, place = found.group(1) if found else None, f"{cols[0]}:{cols[3]}-{cols[4]}"
    else:
        place = cols[0].strip()
        if not re.fullmatch(r"\S+:\d+-\d+", place):
            return None
        name = cols[1] if len(cols) > 1 else None
    return (f"User_locus_{number}" if name is None else name), place


def _validate_srna_target_file(path, errors):
    """The regions of srna_target_file, which ShortStack reads: at least one,
    each with a name of its own, which its counts are kept under."""
    ext = os.path.splitext(path[:-3] if path.endswith(".gz") else path)[1]
    named = {}   # name -> (line number, place)
    number = 0
    for lineno, cols in _iter_data_lines(path):
        if cols[0].split(None, 1)[0:1] in (["track"], ["browser"]):
            continue
        number += 1
        try:
            region = _srna_region(ext, number, cols)
        except ValueError as e:
            errors.append(f"[X] srna_target_file '{path}' line {lineno}: {e}")
            continue
        if region is None:
            continue
        name, place = region
        first, same = named.setdefault(name, (lineno, place))
        if place != same:
            errors.append(f"[X] srna_target_file '{path}' line {lineno}: the name {name!r} is "
                          f"also on line {first}; each region needs a name of its own")
    if not named and not errors:
        errors.append(f"[X] srna_target_file '{path}' has no region: ShortStack reads BED (.bed), "
                      "GFF3 (.gff3) or, with any other extension, chromosome:start-stop in column 1 "
                      "and a name in column 2")


def _validate_bed_target_file(path, key, errors):
    """Validate a BED-format target file (chrom, start, end[, name[, score, strand]])."""
    first, saw_data = True, False
    for lineno, cols in _iter_data_lines(path):
        # UCSC 'track' / 'browser' lines are comments to EPICC, as '#' ones.
        if cols[0].split(None, 1)[0:1] in (["track"], ["browser"]):
            continue
        header, first = first and _looks_like_header(cols), False
        if header:
            continue
        saw_data = True
        if len(cols) < 3:
            errors.append(
                f"[X] {key} '{path}' line {lineno}: expected ≥3 "
                f"tab-separated columns, got {len(cols)}"
            )
            continue
        try:
            start, end = int(cols[1]), int(cols[2])
            if start < 0 or end <= start:
                errors.append(
                    f"[X] {key} '{path}' line {lineno}: invalid "
                    f"coordinates start={cols[1]} end={cols[2]}"
                )
        except ValueError:
            errors.append(
                f"[X] {key} '{path}' line {lineno}: start/end not integers"
            )
    if not saw_data:
        errors.append(f"[X] {key} '{path}' has no data rows")


def _validate_geneid_target_file(path, key, errors):
    """Validate a TSV gene-id list (col 1 = gene id, optional col 2 = label)."""
    saw_data = False
    for lineno, cols in _iter_data_lines(path):
        saw_data = True
        if not cols[0].strip():
            errors.append(
                f"[X] {key} '{path}' line {lineno}: first column "
                f"(gene ID) is empty"
            )
    if not saw_data:
        errors.append(f"[X] {key} '{path}' has no data rows")


def check_extra_output_files(config, check_paths=True, repo_folder=None):
    """Validate optional 'extra output' target files referenced in the options.

    The pipeline supports several optional inputs that drive add-on outputs
    (motif scans, gene-expression plots, GO enrichment, sRNA cluster
    analysis, heatmaps, browser plots). Each is gated by an analysis flag
    in the options file; we only validate when the relevant analysis is
    enabled and the configured path exists. Missing-file errors are
    surfaced too, so users learn at startup rather than mid-run that a
    referenced file isn't where they said it was.

    Pass ``check_paths=False`` to skip on-disk existence (mirrors the
    other validators' behavior).
    """
    errors = []

    def check(key, validator, path):
        try:
            validator(path, errors)
        except ValueError as e:
            errors.append(f"[X] {key}: {e}")

    full_analysis = config.get("full_analysis", False)
    motifs_on = config.get("motifs", False)
    go_on = config.get("GO", False)

    # (key, gate, validator)
    checks = [
        ("browser_target_file", full_analysis, _validate_browser_target_file),
        ("heatmap_target_file", full_analysis, lambda p, e: _validate_bed_target_file(p, "heatmap_target_file", e)),
        ("motif_target_file", motifs_on, lambda p, e: _validate_bed_target_file(p, "motif_target_file", e)),
        ("rnaseq_target_file", True, lambda p, e: _validate_geneid_target_file(p, "rnaseq_target_file", e)),
        ("srna_target_file", True, _validate_srna_target_file),
    ]

    entries = []
    for key, gated_on, validator in checks:
        val = config.get(key)
        # heatmap_target_file may list several files, one region group each
        # (`epicc output --input-file a.bed,b.bed`).
        if key == "heatmap_target_file" and isinstance(val, (list, tuple)):
            entries.extend((key, gated_on, validator, str(v)) for v in val)
        else:
            entries.append((key, gated_on, validator, val))

    for key, gated_on, validator, val in entries:
        if not gated_on:
            continue
        if not val:
            continue
        if not check_paths:
            continue
        rpath = resolve_data_path(val, repo_folder)
        if not os.path.exists(rpath):
            errors.append(f"[X] {key}: '{val}' does not exist")
            continue
        check(key, validator, rpath)

    # Background file for GO enrichment is optional; "default" is a sentinel
    if go_on:
        bg = config.get("rnaseq_background_file", "")
        if bg and bg != "default":
            rpath = resolve_data_path(bg, repo_folder)
            if check_paths and not os.path.exists(rpath):
                errors.append(
                    f"[X] rnaseq_background_file: '{bg}' does not exist"
                )
            elif check_paths:
                check("rnaseq_background_file",
                      lambda p, e: _validate_geneid_target_file(p, "rnaseq_background_file", e), rpath)

    # Extra BED tracks for browser plots. The structure (labels, colours) is
    # checked whatever the analysis flags say: a bad entry is a config error
    # even before any browser runs.
    try:
        extra_tracks = normalize_extra_tracks(config.get("browser_extra_tracks"))
    except ValueError as e:
        errors.append(f"[X] {e}")
        extra_tracks = []
    if check_paths:
        for i, track in enumerate(extra_tracks):
            key = f"browser_extra_tracks[{i}]"
            rpath = resolve_data_path(track["file"], repo_folder)
            if not os.path.exists(rpath):
                errors.append(f"[X] {key}: '{track['file']}' does not exist")
            else:
                check(key, lambda p, e: _validate_bed_target_file(p, key, e), rpath)

    if errors:
        full_message = "\n".join(errors)
        raise ValueError(
            f"The target files of the options file have errors. Fix them and run again.\n{full_message}"
        )
