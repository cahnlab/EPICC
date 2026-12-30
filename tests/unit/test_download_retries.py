"""Retries of the downloads from EBI's HTTPS server.

EBI refuses connections in bursts (curl exit 7) and cuts long transfers
(exit 56). curl's --retry covers neither, so ena_download.sh retries refused
connections with --retry-connrefused and resumes a cut transfer with -C -,
from a little before the cut (ENA writes an error message there), while a 404
(no FASTQ at ENA) must still fail at once so fetch_reads.sh goes straight to
fasterq-dump. ena_download.sh runs here against a local server,
with its host, delays and stall time swapped for the test's. The downloads
with no fallback (Rfam, genome FASTA/GFF, dmC and read URLs) share CURL_RETRY,
which retries every error: safe only when curl writes to a file, as a retried
transfer into a pipe would send the first bytes twice.
"""

import gzip
import http.server
import random
import re
import socket
import subprocess
import threading
import time
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
ENA_SCRIPT = REPO / "workflow" / "scripts" / "ena_download.sh"
ENV_SETUP = (REPO / "workflow" / "rules" / "environment_setup.smk").read_text()
SAMPLE_TREE = (REPO / "workflow" / "rules" / "sample_tree.smk").read_text()
FETCH_READS = (REPO / "workflow" / "scripts" / "fetch_reads.sh").read_text()

ACC = "SRR1234545"            # 7 digits: ENA's folder is SRR123/005/
# What ENA wrote inside a file, before cutting it, on 2026-12-29
ENA_ERROR = (b"<Error><Code>ConnectionClosedException</Code><Message>Premature end of Content-Length delimited "
             b"message body</Message><ErrorMessage/><RequestId/></Error>")
REDO = 100_000               # for ena_download.sh's redo_bytes, on files of 1 MB
FILE_PATH = f"/vol1/fastq/SRR123/005/{ACC}/{ACC}.fastq.gz"


class _Server:
    """Serves one gzip file with byte ranges. The first full transfer can be
    cut halfway (``first="cut"``), cut halfway after 3 s (``"late_cut"``),
    stall after half its body (``"stall"``) or stall before any body
    (``"stall_empty"``); the server can also start late, so the first
    connections are refused."""

    def __init__(self, data, first=None):
        self.data = data
        self.first = first
        self.requests = []
        with socket.socket() as s:
            s.bind(("127.0.0.1", 0))
            self.port = s.getsockname()[1]
        self.httpd = None

    def start(self, delay=0.0):
        def run():
            time.sleep(delay)
            outer = self

            class Handler(http.server.BaseHTTPRequestHandler):
                def log_message(self, *args):
                    pass

                def do_GET(self):
                    outer.requests.append((self.path, self.headers.get("Range")))
                    if self.path != FILE_PATH:
                        self.send_response(404)
                        self.end_headers()
                        return
                    start = 0
                    rng = self.headers.get("Range")
                    if rng:
                        start = int(rng.split("=")[1].split("-")[0])
                        self.send_response(206)
                        self.send_header("Content-Range", f"bytes {start}-{len(outer.data) - 1}/{len(outer.data)}")
                    else:
                        self.send_response(200)
                    body = outer.data[start:]
                    self.send_header("Content-Length", str(len(body)))
                    self.end_headers()
                    if outer.first and start == 0:
                        mode, outer.first = outer.first, None
                        if mode != "stall_empty":
                            self.wfile.write(body[: len(body) // 2])
                            if mode == "error_text":
                                self.wfile.write(ENA_ERROR)
                            self.wfile.flush()
                        if mode == "late_cut":
                            time.sleep(3)          # past a scaled 2 s --retry-max-time window
                        elif mode not in ("cut", "error_text"):
                            time.sleep(20)         # well past the test's 2 s stall time and curl's speed window
                        self.connection.close()
                        return
                    self.wfile.write(body)

            self.httpd = http.server.ThreadingHTTPServer(("127.0.0.1", self.port), Handler)
            self.httpd.serve_forever()

        threading.Thread(target=run, daemon=True).start()

    def stop(self):
        if self.httpd:
            self.httpd.shutdown()


def _script_for(tmp_path, port, retry_max_time=120):
    """ena_download.sh pointed at the local server, with 1 s retry delays, a
    2 s stall time and, to reach the resume loop on a stall, optionally a
    shorter window for curl's own retries."""
    text = ENA_SCRIPT.read_text()
    for s in ("https://ftp.sra.ebi.ac.uk", "--retry-delay 10", "sleep 10",
              "--speed-time 120", "--retry-max-time 120", "redo_bytes=1000000\n"):
        assert s in text, s
    text = (text.replace("https://ftp.sra.ebi.ac.uk", f"http://127.0.0.1:{port}")
                .replace("--retry-delay 10", "--retry-delay 1")
                .replace("sleep 10", "sleep 1")
                .replace("--speed-time 120", "--speed-time 2")
                .replace("redo_bytes=1000000\n", f"redo_bytes={REDO}\n")
                .replace("--retry-max-time 120", f"--retry-max-time {retry_max_time}"))
    script = tmp_path / "ena_download.sh"
    script.write_text(text)
    return script


@pytest.fixture
def payload():
    # incompressible, so the gzip file is ~1 MB and a cut lands mid-stream
    return gzip.compress(random.Random(0).randbytes(1_000_000))


def _run(script, out, acc=ACC):
    return subprocess.run(["bash", str(script), acc, str(out), "SE"],
                          capture_output=True, text=True, timeout=120)


def test_refused_then_cut_transfer_is_resumed(tmp_path, payload):
    srv = _Server(payload, first="cut")
    srv.start(delay=2.5)             # refused for the first attempts
    try:
        res = _run(_script_for(tmp_path, srv.port), tmp_path / "out")
    finally:
        srv.stop()
    assert res.returncode == 0, res.stdout + res.stderr
    assert (tmp_path / "out" / f"{ACC}.fastq.gz").read_bytes() == payload
    assert "Failed to connect" in res.stderr               # refused, then retried
    assert "curl exit 18), resuming, attempt 2" in res.stdout
    ranges = [r for _, r in srv.requests]
    assert ranges[0] is None and ranges[1] == f"bytes={len(payload) // 2 - REDO}-"


@pytest.mark.parametrize("size", [1_000_000, 1000])       # and one shorter than what is redone
def test_error_text_in_a_cut_file_is_not_kept(tmp_path, size):
    """ENA writes its error in the file, then cuts it: a download resumed after
    that text has the right size and wrong bytes."""
    data = gzip.compress(random.Random(0).randbytes(size))
    srv = _Server(data, first="error_text")
    srv.start()
    time.sleep(0.3)
    try:
        res = _run(_script_for(tmp_path, srv.port), tmp_path / "out")
    finally:
        srv.stop()
    assert res.returncode == 0, res.stdout + res.stderr
    assert "resuming, attempt 2" in res.stdout
    assert (tmp_path / "out" / f"{ACC}.fastq.gz").read_bytes() == data


def test_stalled_transfer_with_data_is_resumed(tmp_path, payload):
    """A stall past curl's retry window (a late stall in a long transfer)
    times out (exit 28) with data on disk: the loop resumes it."""
    srv = _Server(payload, first="stall")
    srv.start()
    time.sleep(0.3)
    try:
        res = _run(_script_for(tmp_path, srv.port, retry_max_time=1), tmp_path / "out")
    finally:
        srv.stop()
    assert res.returncode == 0, res.stdout + res.stderr
    assert (tmp_path / "out" / f"{ACC}.fastq.gz").read_bytes() == payload
    assert "curl exit 28), resuming" in res.stdout
    ranges = [r for _, r in srv.requests]
    assert ranges[0] is None and ranges[1] == f"bytes={len(payload) // 2 - REDO}-"


def test_stall_before_any_data_goes_to_the_fallback(tmp_path, payload):
    """A timeout with nothing received is a dead route: no resume loop."""
    srv = _Server(payload, first="stall_empty")
    srv.start()
    time.sleep(0.3)
    try:
        res = _run(_script_for(tmp_path, srv.port, retry_max_time=1), tmp_path / "out")
    finally:
        srv.stop()
    assert res.returncode == 1
    assert "curl exit 28" in res.stderr and "resuming" not in res.stdout
    assert len(srv.requests) == 1


def test_missing_file_fails_at_once(tmp_path, payload):
    srv = _Server(payload)
    srv.start()
    time.sleep(0.3)
    try:
        t0 = time.monotonic()
        res = _run(_script_for(tmp_path, srv.port), tmp_path / "out", acc="SRR1234546")
        elapsed = time.monotonic() - t0
    finally:
        srv.stop()
    assert res.returncode == 1
    assert "curl exit 22" in res.stderr
    assert len(srv.requests) == 1 and elapsed < 5
    assert not (tmp_path / "out" / "SRR1234546.fastq.gz").exists()


def _rule_shell(name):
    m = re.search(rf"^rule {name}:\n(.*?)(?=^rule |\Z)", ENV_SETUP, re.S | re.M)
    assert m, name
    return m.group(1)


CURL_RETRY = re.search(r'^CURL_RETRY = \((.*?)\)$', ENV_SETUP, re.M | re.S).group(1)
CURL_RETRY = "".join(re.findall(r'"([^"]*)"', CURL_RETRY)).split()


def test_curl_retry_flags():
    for flag in ("--retry-connrefused", "--retry-all-errors", "--speed-limit", "--speed-time"):
        assert flag in CURL_RETRY, flag
    # curl makes no retry once --retry-max-time has passed since the first
    # attempt began, so it would leave a late cut or a stall unretried
    assert "--retry-max-time" not in CURL_RETRY


def _scaled_curl_retry():
    """CURL_RETRY with its times divided by 60 (10 s delay -> 1 s, 120 s ->
    2 s), so a test server can act past them in seconds."""
    out, flags = [], list(CURL_RETRY)
    for i, f in enumerate(flags):
        if i and flags[i - 1] in ("--retry-delay", "--speed-time"):
            f = str(max(1, int(f) // 60))
        out.append(f)
    return out


@pytest.mark.parametrize("mode", ["late_cut", "stall"])
def test_curl_retry_retries_a_late_cut_or_stall(tmp_path, payload, mode):
    """A transfer cut, or stalled, after the first scaled two minutes is
    retried and completes (curl restarts it and truncates the file)."""
    srv = _Server(payload, first=mode)
    srv.start()
    time.sleep(0.3)
    dest = tmp_path / "download.gz"
    try:
        res = subprocess.run(
            ["curl", "-fsSL", "--connect-timeout", "30", *_scaled_curl_retry(),
             "-o", str(dest), f"http://127.0.0.1:{srv.port}{FILE_PATH}"],
            capture_output=True, text=True, timeout=120)
    finally:
        srv.stop()
    assert res.returncode == 0, res.stderr
    assert dest.read_bytes() == payload
    assert len(srv.requests) == 2


@pytest.mark.parametrize("rule", ["download_rfam", "download_rfam_family_table"])
def test_rfam_downloads_retry_into_files(rule):
    body = _rule_shell(rule)
    calls = re.findall(r"^\s*(\{RFAM_CURL\}|curl\b)(.*)$", body, re.M)
    assert calls, f"{rule} downloads nothing"
    for tool, rest in calls:
        assert tool == "{RFAM_CURL}", f"{rule}: plain curl, without the retries"
        assert rest.startswith(" -o ") and "|" not in rest, f"{rule}: retried curl must write to a file"
    assert re.search(r'^RFAM_CURL = f"curl -fsSL --connect-timeout 30 \{CURL_RETRY\}"$', ENV_SETUP, re.M)


@pytest.mark.parametrize("text,rule", [(ENV_SETUP, "check_fasta"), (ENV_SETUP, "check_gff"),
                                       (ENV_SETUP, "check_gtf"),
                                       (SAMPLE_TREE, "fetch_dmc_input"),
                                       (SAMPLE_TREE, "fetch_aligned_input")])
def test_url_downloads_use_curl_retry(text, rule):
    m = re.search(rf"^rule {rule}:\n(.*?)(?=^rule |\Z)", text, re.S | re.M)
    body = m.group(1)
    assert "{CURL_RETRY}" in body and "--retry 3" not in body, rule
    # curl retries a --max-time expiry, restarting a long download ten times
    assert "--max-time" not in body, rule
    assert re.search(r'-o "[^"]+"', body), rule


def test_fetch_reads_url_flags_match_curl_retry():
    body = re.search(r"^fetch_url\(\) \{(.*?)^\}", FETCH_READS, re.S | re.M).group(1)
    flags = re.sub(r"\\\n", " ", body).split()
    i = flags.index("--retry")
    assert flags[i:i + len(CURL_RETRY)] == CURL_RETRY
    assert "--max-time" not in flags


def test_ena_download_does_not_retry_all_errors():
    """A 404 at ENA must reach the fasterq-dump fallback at once."""
    text = ENA_SCRIPT.read_text()
    assert "--retry-all-errors" not in text.split("curl_opts=(", 1)[1].split(")", 1)[0]
