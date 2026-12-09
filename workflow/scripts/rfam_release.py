"""The Rfam release that structural-RNA depletion annotates genomes with.

``download_rfam`` (covariance models, clan file) and
``download_rfam_family_table`` (family classes) read one Rfam release, from
its own folder on EBI's FTP (``{RFAM_FTP}/<release>/``, never ``CURRENT/``),
into ``{genome_dir}/rfam/<release>/``. The release is pinned
(:data:`PINNED_RELEASE`) unless ``rfam_pin_release`` is false, in which case
the main process reads the current one from Rfam's ``CURRENT/README`` at
startup (never older than the pin, and only once its three files are there)
and records it in ``{output_dir}/.epicc/rfam_release.json`` for the cluster
jobs, which never query. While another run holds a lock the record is left as
it is, so a validate or dry-run started beside a run never changes the
release under its jobs. The release is part of the download paths and of the
sRNA depletion digest, so a new one reruns the downloads, cmscan
(``build_structural_rna_db``) and what depends on them: class selection, the
structural-RNA index, depletion and ShortStack.

Stdlib only: imported by the Snakefile's rule files and the tests.
"""

import json
import os
import re
import time
import urllib.error
import urllib.request

PINNED_RELEASE = "15.1"
RFAM_FTP = "https://ftp.ebi.ac.uk/pub/databases/Rfam"
# The files the download rules take from a release folder.
RELEASE_FILES = ("Rfam.cm.gz", "Rfam.clanin", "database_files/family.txt.gz")
RECORD_NAME = "rfam_release.json"

_RELEASE_RE = re.compile(r"\d+\.\d+")


def release_key(release):
    """Sort key of a release: 14.10 comes after 14.9."""
    return tuple(int(p) for p in release.split("."))


def is_release(value):
    return bool(_RELEASE_RE.fullmatch(str(value)))


def release_url(release, name):
    return f"{RFAM_FTP}/{release}/{name}"


def release_from_readme(text):
    """The release a ``CURRENT/README`` names on its ``Release X.Y`` line."""
    m = re.search(r"^\s*Release\s+(\d+\.\d+)\s*$", text, re.M)
    if not m:
        raise ValueError("Rfam's CURRENT/README names no release")
    return m.group(1)


# EBI's HTTPS server refuses connections in bursts: a few tries, some
# seconds apart, before falling back to the recorded or pinned release.
TRIES = 4
RETRY_DELAY = 5


def _retried(call, tries=TRIES, delay=RETRY_DELAY, sleep=time.sleep):
    for attempt in range(tries):
        try:
            return call()
        except urllib.error.HTTPError:
            raise  # an answer (404, ...), not a refused connection
        except OSError:
            if attempt == tries - 1:
                raise
            sleep(delay)


def _fetch_text(url, timeout=20):
    def get():
        req = urllib.request.Request(url, headers={"User-Agent": "epicc"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read(1 << 16).decode("utf-8", "replace")
    return _retried(get)


def _url_exists(url, timeout=20):
    def head():
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "epicc"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return 200 <= r.status < 300
    try:
        return _retried(head)
    except Exception:
        return False


def pin_setting(config):
    """``rfam_pin_release`` as a bool (default true)."""
    pin = config.get("rfam_pin_release", True)
    if pin is None:
        return True
    if isinstance(pin, bool):
        return pin
    text = str(pin).strip().lower()
    if isinstance(pin, (str, int)) and text in ("true", "false", "yes", "no", "on", "off", "1", "0"):
        return text in ("true", "yes", "on", "1")
    raise ValueError(f"rfam_pin_release must be true or false; got {pin!r}")


def _read_record(record):
    try:
        with open(record) as fh:
            release = str(json.load(fh)["release"])
    except (OSError, ValueError, KeyError, TypeError):
        return None
    return release if is_release(release) else None


def _write_record(record, release):
    os.makedirs(os.path.dirname(record), exist_ok=True)
    tmp = f"{record}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump({"release": release}, fh)
        fh.write("\n")
    os.replace(tmp, record)


def release_settings(config, record_dir, main=True, needed=True, frozen=False,
                     fetch=None, exists=None):
    """(release, warnings) for this run.

    Pinned (default): PINNED_RELEASE. Unpinned: the main process reads the
    current release from Rfam's CURRENT/README and records it in
    {record_dir}/rfam_release.json once its files are all there; cluster jobs
    (main=False) read that file and never query. ``frozen`` (another run
    holds a lock) leaves the record alone: its jobs re-read it, so changing it
    would hand them files they never planned. If Rfam can't be reached, or
    the current release lacks a file, the recorded release is used, else the
    pinned one. A current release older than the record or the pin is not
    taken. Not ``needed`` (no sRNA sample depleted against Rfam): no query and
    no warning, the recorded release if any.
    """
    if pin_setting(config):
        return PINNED_RELEASE, []
    record = os.path.join(record_dir, RECORD_NAME)
    recorded = _read_record(record)
    fallback = recorded or PINNED_RELEASE
    if not main or not needed:
        return fallback, []
    warnings = [
        "rfam_pin_release is false: a new Rfam release changes the covariance "
        "models and reruns cmscan (build_structural_rna_db) for every genome "
        "depleted against Rfam, then structural-RNA depletion and ShortStack "
        "for its sRNA samples."]
    if frozen:
        # The record is per output directory and the lock per working
        # directory: plan with exactly what this run's jobs will read.
        warnings.append(f"Another run holds a lock here: keeping the recorded Rfam "
                        f"release, {fallback}.")
        return fallback, warnings
    fetch = fetch or _fetch_text
    exists = exists or _url_exists
    try:
        current = release_from_readme(fetch(f"{RFAM_FTP}/CURRENT/README"))
    except Exception as e:  # network, decoding, no Release line: fall back
        warnings.append(f"Could not read the current Rfam release ({e}); using {fallback}.")
        return fallback, warnings
    if release_key(current) <= release_key(fallback):
        release = fallback
    else:
        missing = [n for n in RELEASE_FILES if not exists(release_url(current, n))]
        if missing:
            warnings.append(
                f"Rfam {current} is current but its folder lacks {', '.join(missing)}; "
                f"using {fallback}.")
            return fallback, warnings
        release = current
    if release != recorded:
        _write_record(record, release)
    return release, warnings
