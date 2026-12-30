"""Which server the reads of SRA runs come from first: ENA or SRA (option
sra_source).

ENA has the FASTQ files ready made. SRA has one file per run, which
fasterq-dump turns into FASTQ, then compressed: more CPU and disk, but its
servers can be many times faster, depending on the day, the place and the
network. Under sra_source: auto the main process times both when a run starts
that has SRA reads to download (the Snakefile's onstart), and writes the one to
try first in <output_dir>/.epicc/sra_source. The jobs read that file
(fetch_reads.sh), and take the other server when the first one fails. The
choice is in no param, input or digest: it never makes a job rerun.

Standard library only.
"""

import os
import time
import urllib.error
import urllib.request

SOURCES = ("ena", "sra")
SOURCE_FILE = "sra_source"          # in <output_dir>/.epicc
ENA_HOST = "https://ftp.sra.ebi.ac.uk"
SRA_HOST = "https://sra-pub-run-odp.s3.amazonaws.com"

SECONDS = 10                        # of transfer, for each server
CONNECT_SECONDS = 30                # ENA refuses connections in bursts
MAX_BYTES = 500_000_000             # enough to time a very fast server
MAX_RUNS = 3                        # runs tried until both servers have one
SRA_ADVANTAGE = 3                   # times faster, to be worth the extraction


def ena_url(accession, paired):
    """The run's (first) FASTQ at ENA, as ena_download.sh builds it."""
    digits = accession.lstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    folder = {7: "00" + digits[-1:], 8: "0" + digits[-2:], 9: digits[-3:]}.get(len(digits))
    parts = [ENA_HOST, "vol1/fastq", accession[:6], folder, accession,
             f"{accession}{'_1' if paired else ''}.fastq.gz"]
    return "/".join(p for p in parts if p)


def sra_url(accession):
    """The run at Amazon, where prefetch gets most runs from. The others
    are at NCBI only, and can't be timed."""
    return f"{SRA_HOST}/sra/{accession}/{accession}"


def measure(url, seconds=SECONDS, connect_seconds=CONNECT_SECONDS):
    """Bytes per second of the start of a download; 0 when the server can't be
    reached, None when it doesn't have the file. Refused connections are tried
    again, and the time they take isn't counted. What came before a cut counts
    over the whole test: a burst of data, then a cut, is no fast server."""
    deadline = time.monotonic() + connect_seconds
    while True:
        try:
            response = urllib.request.urlopen(url, timeout=seconds)
            break
        except urllib.error.HTTPError as e:
            if e.code in (403, 404, 410):
                return None
        except OSError:
            pass
        if time.monotonic() + 2 > deadline:
            return 0
        time.sleep(2)
    got, start = 0, time.monotonic()
    size = response.length or 0
    with response:
        try:
            while got < MAX_BYTES and time.monotonic() - start < seconds:
                chunk = response.read1(1 << 20)
                if not chunk:
                    break
                got += len(chunk)
        except OSError:             # cut or stalled: what came until then
            pass
    spent = time.monotonic() - start
    if got < min(size, MAX_BYTES):
        spent = max(spent, seconds)
    return got / max(spent, 1e-3)


def _speed(rate):
    return f"{rate / 1e6:.1f} MB/s" if rate else "no answer"


def compare(runs, measure=measure):
    """(source, message) from timing both servers on one of the runs,
    [(accession, paired), ...]: a run only one of them has says nothing about
    the other's speed, so the next one is tried. An ENA that never answers goes
    second even when SRA can't be timed: each job would wait for it."""
    answered = False
    for accession, paired in runs[:MAX_RUNS]:
        ena = measure(ena_url(accession, paired))
        answered = answered or ena != 0
        sra = None if ena is None else measure(sra_url(accession))
        if sra is not None:
            break
    else:
        if not answered:
            return "sra", "ENA no answer, SRA's Amazon server lacks these runs: SRA first"
        return "ena", "nothing to time that both ENA and SRA's Amazon server have: ENA first"
    source = "sra" if sra > SRA_ADVANTAGE * ena else "ena"
    note = ""
    if source == "ena" and sra > ena:
        note = f" (SRA's files must be extracted, so SRA goes first when over {SRA_ADVANTAGE} times faster)"
    return source, f"ENA {_speed(ena)}, SRA {_speed(sra)}: {source.upper()} first{note}"


def write_source(epicc_dir, source):
    """Written whole, as jobs of another run may be reading it."""
    os.makedirs(epicc_dir, exist_ok=True)
    path = os.path.join(epicc_dir, SOURCE_FILE)
    with open(f"{path}.tmp", "w") as fh:
        fh.write(source + "\n")
    os.replace(f"{path}.tmp", path)


def choose_source(setting, runs, epicc_dir, log, compare=compare):
    """Record the server to try first for a run about to download these
    [(accession, paired), ...], and return it (None: nothing to time). A
    setting that names one is recorded even with no such runs, for downloads
    not known yet. No failure here stops the run."""
    source = setting
    if setting not in SOURCES:
        if not runs:
            return None
        log(f"timing ENA and SRA, for the reads to download (about {2 * SECONDS} seconds)")
        try:
            source, message = compare(runs)
        except Exception as e:
            source, message = "ena", f"could not time ENA and SRA ({e}): ENA first"
        log(message)
    try:
        write_source(epicc_dir, source)
    except OSError as e:
        log(f"could not record {source.upper()} as the server to try first: {e}")
    return source
