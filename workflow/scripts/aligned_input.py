#!/usr/bin/env python3
"""BAM input: which route a BAM sample takes, and the checks EPICC makes.

Read_files of any row but dmC's may be a BAM (a local path, an HTTP(S) URL
or a public s3:// URI), and a sheet may mix BAMs with FASTQs and SRA runs.
dmC keeps its own modBAM/bedMethyl route. A SAM file is refused for every
assay (samplefile_validation.check_table). A BAM sample takes one of two
routes (``bam_route``), decided once:

- "import": its alignment is used as it is. The sample cache imports the
  file (import_bam, import_bismark_bam in sample_tree.smk) and every later
  step reads the imported BAM.
- "reads": its reads are taken out of the BAM (fetch_reads.sh) and go
  through every step, as FASTQs would: trimming, NEXTflex deduplication and
  structural-RNA depletion for sRNA, alignment, FastQC, mapping stats.

A sample already run in this output directory keeps the route its sample
cache shows (``cache_route``: an import's flagstat.txt, or a trimming
report), whatever force_bam_realign says now. A new sample takes "reads"
when its BAM is unaligned (no @SQ line) or force_bam_realign is on, else
"import". Whether a BAM is aligned is read from its header by the main
process (``read_local_header``, ``read_remote_header``) and recorded in
<output_dir>/.epicc/bam_inputs.json, which cluster jobs read rather than
probing a remote file again.

The checks, from the earliest place that can make them:

- at startup, on the sheet (``sheet_errors``): one BAM per row, no '+'-merge;
- at startup, once routes are known (``genome_errors``): an imported BAM
  names one genome, its alignment's;
- in the import job, for every imported input: @SQ lines that name exactly
  the reference's sequences and lengths, against the genome's FASTA index as
  prepared for the run (never at startup, where an index made from an
  earlier fasta_file would refuse BAMs of the new one before the genome
  could be prepared again), at least one mapped read, mates where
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

import glob
import gzip
import json
import os
import struct
import subprocess
import sys
import tempfile
import urllib.request
import zlib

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


def is_remote(path):
    return str(path).startswith(("http://", "https://", "s3://"))


def bare_path(path):
    """A URL or s3:// address without its ?query and #fragment, to read the type
    of the file from; a local path whole, since both characters may be in it."""
    return path.split("?")[0].split("#")[0] if is_remote(path) else path


def is_bam(read_files):
    """Whether Read_files names a BAM file (local, URL or s3://)."""
    first = str(read_files).split("+")[0].split(",")[0].strip()
    return _strip_version(bare_path(first)).lower().endswith(".bam")


def sheet_errors(rows, direct_assays):
    """BAM rows that name more than one file, as error lines. `rows` are dicts
    with Sample_ID, Assay and Read_files."""
    errors = []
    for row in rows:
        if row["Assay"] in direct_assays:
            continue
        sid, files = row["Sample_ID"], str(row["Read_files"]).strip()
        if is_bam(files) and ("+" in files or "," in files):
            errors.append(f"{sid}: Read_files must be a single BAM file ('+'-merge and "
                          "comma-separated files are for reads); merge the BAMs upstream "
                          "(samtools merge).")
    return list(dict.fromkeys(errors))


def cache_route(samples_dir, uid):
    """The route a BAM sample took in an earlier run, from its sample cache:
    "import" when an import finished (its flagstat.txt, which stays when
    keep_final_bams: false releases the BAM), "reads" when trimming did (its
    report), None for a sample not run yet. A run that failed before either
    leaves no route."""
    base = os.path.join(samples_dir, uid)
    if glob.glob(os.path.join(glob.escape(base), "*", "[ge]*", "flagstat.txt")):
        return "import"
    if glob.glob(os.path.join(glob.escape(base), "t*", "trim_[ps]e.json")):
        return "reads"
    return None


def bam_route(previous, aligned, force):
    """A BAM sample's route: the one it took before, else "reads" when its
    BAM is unaligned or force_bam_realign is on, else "import". `aligned` is
    None when the header could not be read (a remote BAM planned without the
    network): it is taken as aligned, and the import checks it."""
    if previous:
        return previous
    if force or aligned is False:
        return "reads"
    return "import"


def genome_errors(rows, routes, direct_assays):
    """Imported BAMs given for several genomes, as error lines. `rows` are
    dicts with Sample_ID, Assay, Read_files, Genome and uid, one per genome;
    `routes` maps a uid to (route, previous)."""
    genomes = {}   # (Sample_ID, BAM) -> (uid, the genomes it is given for)
    for row in rows:
        if row["Assay"] in direct_assays or not is_bam(row["Read_files"]):
            continue
        if routes.get(row["uid"], (None, None))[0] != "import":
            continue
        key = (row["Sample_ID"], str(row["Read_files"]).strip())
        genomes.setdefault(key, (row["uid"], set()))[1].add(str(row.get("Genome", "")))
    errors = []
    for (sid, _), (uid, names) in genomes.items():
        if len(names) < 2:
            continue
        given = ", ".join(sorted(names))
        if routes[uid][1]:
            errors.append(f"{sid}: its BAM was used as it is in an earlier run, and an "
                          f"alignment is to one reference, so its row must name one Genome, "
                          f"not {given}. To align its reads to several genomes, delete its "
                          f"sample cache folder ({uid}) and run with --force-bam-realign.")
        else:
            errors.append(f"{sid}: its BAM is used as it is, and an alignment is to one "
                          f"reference, so its row must name one Genome, not {given}. Set "
                          "--force-bam-realign (force_bam_realign: true) to align its reads "
                          "to each genome instead.")
    return errors


def load_kinds(path):
    """{uid: aligned (bool)} recorded by an earlier main process."""
    try:
        with open(path) as fh:
            return {k: bool(v) for k, v in json.load(fh).items()}
    except (OSError, ValueError):
        return {}


def save_kinds(path, kinds):
    """Write {uid: aligned} atomically (cluster jobs read it)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(kinds, fh, indent=1, sort_keys=True)
    os.replace(tmp, path)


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


def _header_from(fh):
    """The header text of a BAM read from a (decompressed) binary stream."""
    if fh.read(4) != b"BAM\x01":
        raise ValueError("not a BAM file")
    (l_text,) = struct.unpack("<i", fh.read(4))
    return fh.read(l_text).split(b"\0", 1)[0].decode("utf-8", "replace")


def read_remote_header(url, timeout=60):
    """The header text of a BAM at an HTTP(S) URL, read from the start of the
    download only (the gzip stream is decompressed as it arrives; the rest is
    never fetched). Raises OSError or ValueError."""
    req = urllib.request.Request(url, headers={"User-Agent": "EPICC"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        with gzip.GzipFile(fileobj=resp) as fh:
            try:
                return _header_from(fh)
            except (EOFError, struct.error, zlib.error) as e:
                raise ValueError(f"not a BAM file ({e})")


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
        return [f"{label} has no @SQ line, so it is not aligned and its alignment can't be "
                "used. EPICC starts an unaligned BAM from its reads when it can read the "
                "header at startup (a remote BAM needs sample_registration: on); run again, "
                "or set --force-bam-realign."]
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
        return [f"{label} has no mapped read, so its alignment can't be used. Set "
                "--force-bam-realign to align its reads instead (for a sample not run yet "
                "in this output directory)."]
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
