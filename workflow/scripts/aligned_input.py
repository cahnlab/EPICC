#!/usr/bin/env python3
"""Aligned BAM input (aligned_bams: true): the checks EPICC makes on it.

Under aligned_bams every ChIP, CUT&RUN, CUT&Tag, ATAC, RNA-seq, RAMPAGE,
sRNA and bisulfite mC row takes one aligned BAM in Read_files (a local path,
an HTTP(S) URL or a public s3:// URI) instead of reads; dmC keeps its own
modBAM/bedMethyl route. Without aligned_bams those rows take reads only. A
SAM file is refused for every assay (samplefile_validation.check_table).
The sample cache imports the file (import_bam, import_bismark_bam in
sample_tree.smk) and every later step reads the imported BAM.

The checks, from the earliest place that can make them:

- at startup, on the sheet (``sheet_errors``): every row agrees with
  aligned_bams, one file per row, no '+'-merge;
- at startup, on a local file's header (``header_errors`` without an
  index): it has @SQ lines (an unaligned BAM has none);
- in the import job, for every input (remote ones included): @SQ lines that
  name exactly the reference's sequences and lengths, against the genome's
  FASTA index as prepared for the run (never at startup, where an index made
  from an earlier fasta_file would refuse BAMs of the new one before the
  genome could be prepared again), at least one mapped read, mates where
  Read_layout says PE and none where it says SE, and Bismark's XM/XR/XG tags
  for mC (the methylation extractor reads nothing else).

Stdlib only: the Snakefile imports it, and the import jobs run it as

    aligned_input.py header FAI LABEL < header text      (samtools view -H)
    aligned_input.py records LAYOUT KIND LABEL BAM

each printing what it found and exiting 1 with the reason on a failure.
`records` runs samtools itself and stops it once it has the records it
checks: a `samtools view | head` pipe made samtools die of SIGPIPE, which
pipefail took for a failure wherever SIGPIPE was ignored (samtools then
exits 1 on EPIPE, not 141).
"""

import gzip
import os
import struct
import subprocess
import sys
import tempfile

# Kinds of import, by env: what the import job checks and writes.
IMPORT_KIND = {"ChIP": "coverage", "ATAC": "coverage", "RNA": "rna",
               "sRNA": "srna", "mC": "bismark"}
BISMARK_TAGS = ("XM:Z:", "XR:Z:", "XG:Z:")
RECORD_SAMPLE = 1000   # mapped primary records the import checks


def _strip_version(name):
    """reads.bam.1 -> reads.bam (SRA's "Original Format" objects), as
    sample_sheet._strip_version_suffix does."""
    base, sep, tail = name.rpartition(".")
    if sep and tail.isdigit() and base.lower().endswith(".bam"):
        return base
    return name


def is_bam(read_files):
    """Whether Read_files names a BAM file (local, URL or s3://)."""
    first = str(read_files).split("+")[0].split(",")[0].strip()
    return _strip_version(first.split("?")[0].split("#")[0]).lower().endswith(".bam")


def is_remote(path):
    return str(path).startswith(("http://", "https://", "s3://"))


def sheet_errors(rows, aligned_bams, direct_assays):
    """The rows that disagree with aligned_bams, as error lines. `rows` are
    dicts with Sample_ID, Assay, Read_files and Genome, one per genome (a
    sheet row naming several genomes is one row per genome here)."""
    errors = []
    aside = ", ".join(sorted(direct_assays))
    genomes = {}   # (Sample_ID, BAM) -> the genomes it is given for
    for row in rows:
        if row["Assay"] not in direct_assays and is_bam(row["Read_files"]):
            key = (row["Sample_ID"], str(row["Read_files"]).strip())
            genomes.setdefault(key, set()).add(str(row.get("Genome", "")))
    for (sid, _), names in genomes.items():
        if len(names) > 1:
            errors.append(f"{sid}: an aligned BAM is aligned to one reference, so its row "
                          f"must name one Genome, not {', '.join(sorted(names))}; give "
                          "each genome's alignment a row of its own.")
    for row in rows:
        if row["Assay"] in direct_assays:
            continue
        sid, files = row["Sample_ID"], str(row["Read_files"]).strip()
        bam = is_bam(files)
        if aligned_bams and not bam:
            errors.append(f"{sid}: aligned_bams is true, so Read_files must be one aligned "
                          f"BAM file, not '{files}'. Set aligned_bams: false to start from "
                          "reads; a run takes either reads or alignments for every "
                          f"sample ({aside} aside).")
        elif not aligned_bams and bam:
            errors.append(f"{sid}: Read_files is a BAM file ('{files}'), which EPICC reads "
                          f"only with aligned_bams: true (then every sample, {aside} aside, "
                          "takes an aligned BAM). For an unaligned BAM, give the reads as "
                          "FASTQ (samtools fastq).")
        elif bam and ("+" in files or "," in files):
            errors.append(f"{sid}: Read_files must be a single BAM file under aligned_bams "
                          "('+'-merge and comma-separated files are for reads); merge the "
                          "alignments upstream (samtools merge).")
    return errors


def read_local_header(path):
    """The header text of a local BAM file. Raises ValueError on a file that
    is not one (a SAM file named .bam included)."""
    try:
        with gzip.open(path, "rb") as fh:
            magic = fh.read(4)
            if magic == b"BAM\x01":
                (l_text,) = struct.unpack("<i", fh.read(4))
                return fh.read(l_text).split(b"\0", 1)[0].decode("utf-8", "replace")
    except (OSError, EOFError, struct.error):
        pass
    raise ValueError("not a BAM file (convert a SAM file with samtools view -b)")


def header_references(text):
    """{sequence name: length} from a SAM header's @SQ lines, in order."""
    refs = {}
    for line in text.splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = dict(f.split(":", 1) for f in line.rstrip("\n").split("\t")[1:] if ":" in f)
        if "SN" in fields:
            refs[fields["SN"]] = int(fields.get("LN", -1))
    return refs


def fai_references(fai):
    refs = {}
    with open(fai) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                refs[parts[0]] = int(parts[1])
    return refs


def header_errors(text, label, fai=None):
    """Why an alignment header can't be used, as error lines: no @SQ line
    (an unaligned BAM), or (given the reference's FASTA index) sequences that
    differ from the reference's, by name or length, either way."""
    refs = header_references(text)
    if not refs:
        return [f"{label} has no @SQ line, so it is not aligned (an unaligned BAM?). "
                "Under aligned_bams EPICC takes alignments to the sample's genome; "
                "give unaligned reads as FASTQ (samtools fastq) with aligned_bams: false."]
    if fai is None:
        return []
    ref = fai_references(fai)
    problems = []
    missing = [n for n in refs if n not in ref]
    absent = [n for n in ref if n not in refs]
    lengths = [n for n in refs if n in ref and refs[n] != ref[n]]
    if missing:
        problems.append(f"{len(missing)} sequence(s) not in the reference ({_few(missing)})")
    if absent:
        problems.append(f"{len(absent)} reference sequence(s) missing ({_few(absent)})")
    if lengths:
        problems.append("other lengths for " + _few(
            [f"{n} ({refs[n]} vs {ref[n]})" for n in lengths]))
    if problems:
        return [f"{label} was not aligned to this genome's reference "
                f"({os.path.basename(fai)[:-len('.fa.fai')] or fai}): its @SQ lines must name "
                "exactly the reference's sequences, with their lengths; "
                + "; ".join(problems) + "."]
    return []


def _few(names, n=3):
    return ", ".join(names[:n]) + (", ..." if len(names) > n else "")


def record_errors(lines, layout, kind, label):
    """Checks on the first mapped primary records of an alignment (samtools
    view -F 0x904, so none at all means no read is mapped), as error lines:
    at least one, mates where the layout says PE and none where it says SE,
    and Bismark's tags for mC."""
    mapped = paired = 0
    untagged = None
    for line in lines:
        if not line or line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            return [f"{label} has a malformed record: {line[:80]!r}"]
        flag = int(fields[1])
        if flag & 0x904:        # unmapped, secondary, supplementary
            continue
        if flag & 0x1:
            paired += 1
        mapped += 1
        if kind == "bismark" and untagged is None:
            tags = fields[11:]
            lacking = [t[:2] for t in BISMARK_TAGS if not any(f.startswith(t) for f in tags)]
            if lacking:
                untagged = lacking
    if not mapped:
        return [f"{label} has no mapped read (an unaligned BAM?). "
                "Under aligned_bams EPICC takes alignments; give unaligned reads as "
                "FASTQ (samtools fastq) with aligned_bams: false."]
    errors = []
    if layout == "PE" and paired < mapped:
        errors.append(f"{label}: Read_layout is PE but its reads are not paired; set SE.")
    if layout == "SE" and paired:
        errors.append(f"{label}: Read_layout is SE but its reads are paired; set PE.")
    if untagged:
        errors.append(f"{label} lacks Bismark's {', '.join(untagged)} tags, which the "
                      "methylation extractor reads: mC alignments must come from Bismark.")
    return errors


def first_records(bam, n=RECORD_SAMPLE):
    """The first `n` mapped primary records of a BAM (samtools view -F
    0x904), samtools stopped once they are read. Raises RuntimeError when
    samtools ends on its own with an error (a corrupt file). Its stderr goes
    to a file, never a pipe that nobody reads while samtools writes records
    (a full pipe would stop it); the text is read leniently, since only flags
    and tag names are looked at."""
    with tempfile.TemporaryFile() as err:
        proc = subprocess.Popen(["samtools", "view", "-F", "0x904", bam],
                                stdout=subprocess.PIPE, stderr=err,
                                text=True, errors="replace")
        lines = []
        for line in proc.stdout:
            lines.append(line)
            if len(lines) >= n:
                break
        stopped = len(lines) >= n and proc.poll() is None
        if stopped:
            proc.kill()
        proc.stdout.close()
        rc = proc.wait()
        if not stopped and rc != 0:
            err.seek(0)
            message = err.read().decode("utf-8", "replace").strip()
            raise RuntimeError(f"samtools view failed on {bam} (exit {rc}): {message}")
    return lines


def _main(argv):
    if len(argv) == 4 and argv[1] == "header":
        fai, label = argv[2], argv[3]
        text = sys.stdin.read()
        errors = header_errors(text, label, fai)
        if not errors:
            print(f"{label}: {len(header_references(text))} reference sequences, "
                  "all matching the reference")
    elif len(argv) == 6 and argv[1] == "records":
        layout, kind, label, bam = argv[2:]
        try:
            errors = record_errors(first_records(bam), layout, kind, label)
        except RuntimeError as e:
            errors = [str(e)]
        if not errors:
            print(f"{label}: mapped reads, layout {layout}"
                  + (", Bismark tags" if kind == "bismark" else ""))
    else:
        sys.exit(__doc__)
    for e in errors:
        print(f"ERROR: {e}", file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(_main(sys.argv))
