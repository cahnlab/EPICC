"""Which of ENA and SRA the reads of SRA runs come from first (read_source.py),
and the fallback from each to the other (fetch_reads.sh)."""

import gzip
import http.server
import os
import re
import shutil
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace as NS

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

import read_source as rs  # noqa: E402

RUNS = [("SRR1", True), ("SRR2", False), ("SRR3", True), ("SRR4", True)]


# --- URLs -------------------------------------------------------------------

@pytest.mark.parametrize("acc", ["SRR123456", "SRR1234567", "ERR12345678", "DRR123456789"])
def test_ena_url_is_the_one_the_jobs_download(tmp_path, acc):
    """curl stands in for the download, and prints its address."""
    curl = tmp_path / "curl"
    curl.write_text('#!/bin/bash\necho "URL ${@: -1}"\nexit 22\n')
    curl.chmod(0o755)
    for layout in ("PE", "SE"):
        out = subprocess.run(["bash", str(SCRIPTS / "ena_download.sh"), acc, str(tmp_path), layout],
                             capture_output=True, text=True,
                             env={"PATH": f"{tmp_path}:{os.environ['PATH']}"}).stdout
        assert f"URL {rs.ena_url(acc, layout == 'PE')}\n" in out


# --- timing -----------------------------------------------------------------

class _Handler(http.server.BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_GET(self):
        if self.path == "/missing":
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Length", str(100_000 if self.path == "/small" else 10 ** 9))
        self.end_headers()
        try:
            if self.path in ("/cut", "/small"):
                self.wfile.write(b"x" * 100_000)
                return
            while True:
                self.wfile.write(b"x" * 100_000)
                time.sleep(0.1 if self.path == "/slow" else 0.002)
        except OSError:
            pass


@pytest.fixture
def server():
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Handler)
    httpd.daemon_threads = True
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{httpd.server_port}"
    httpd.shutdown()


def test_speeds_of_a_fast_and_a_slow_server(server):
    start = time.monotonic()
    slow, fast = rs.measure(server + "/slow", seconds=1), rs.measure(server + "/fast", seconds=1)
    assert time.monotonic() - start < 5          # stops by itself in an endless download
    assert 3e5 < slow < 2e6 and fast > 3 * slow


def test_a_missing_file_is_not_a_slow_server(server):
    assert rs.measure(server + "/missing", seconds=1) is None


def test_a_cut_transfer_is_not_a_fast_server(server):
    """100 kB at once, then a cut: 100 kB in the whole second of the test."""
    assert 0 < rs.measure(server + "/cut", seconds=1) <= 100_000


def test_a_file_smaller_than_the_test_is_timed_as_it_came(server):
    assert rs.measure(server + "/small", seconds=5) > 100_000        # not over the 5 seconds


def test_refused_connections_are_tried_again_then_given_up():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    url = f"http://127.0.0.1:{port}/fast"
    assert rs.measure(url, seconds=1, connect_seconds=1) == 0
    httpd = []

    def late():
        time.sleep(1)
        httpd.append(http.server.ThreadingHTTPServer(("127.0.0.1", port), _Handler))
        httpd[0].daemon_threads = True
        httpd[0].serve_forever()
    threading.Thread(target=late, daemon=True).start()
    assert rs.measure(url, seconds=1, connect_seconds=10) > 0
    httpd[0].shutdown()


# --- the choice -------------------------------------------------------------

def _measure(ena, sra, seen=None):
    def measure(url):
        if seen is not None:
            seen.append(url)
        rate = ena if url.startswith(rs.ENA_HOST) else sra
        return rate(url) if callable(rate) else rate
    return measure


@pytest.mark.parametrize("ena,sra,first", [
    (1.5e6, 48e6, "sra"), (20e6, 48e6, "ena"), (48e6, 1e6, "ena"),
    (0, 5e6, "sra"), (5e6, 0, "ena"), (0, 0, "ena")])
def test_sra_first_only_when_much_faster(ena, sra, first):
    source, message = rs.compare(RUNS, _measure(ena, sra))
    assert source == first and message.count(f"{first.upper()} first") == 1
    assert ("must be extracted" in message) == (first == "ena" and sra > ena)
    assert ("no answer" in message) == (0 in (ena, sra))


def test_a_run_only_one_server_has_is_passed_over():
    seen = []
    missing_first = lambda url: None if "SRR1" in url else 1e6  # noqa: E731
    assert rs.compare(RUNS, _measure(missing_first, 9e6, seen))[0] == "sra"
    assert not any("SRR1/SRR1" in u and u.startswith(rs.SRA_HOST) for u in seen)
    seen.clear()
    assert rs.compare(RUNS, _measure(None, 9e6, seen))[0] == "ena"
    assert len(seen) == rs.MAX_RUNS


def test_an_ena_that_never_answers_goes_second_when_sra_cannot_be_timed():
    source, message = rs.compare(RUNS, _measure(0, None))
    assert source == "sra" and "ENA no answer" in message and "SRA first" in message
    once = lambda url: 1e6 if "SRR2" in url else 0  # noqa: E731
    assert rs.compare(RUNS, _measure(once, None))[0] == "ena"


def test_choice_is_recorded_for_the_jobs(tmp_path):
    epicc_dir, log = tmp_path / "results" / ".epicc", []
    path = epicc_dir / rs.SOURCE_FILE

    def never(runs):
        raise AssertionError("timed")
    assert rs.choose_source("auto", [], epicc_dir, log.append, never) is None
    assert not path.exists() and not log         # nothing to download
    assert rs.choose_source("sra", RUNS, epicc_dir, log.append, never) == "sra"
    assert path.read_text() == "sra\n" and not log
    # The option counts for downloads not known yet, over an earlier run's choice
    assert rs.choose_source("ena", [], epicc_dir, log.append, never) == "ena"
    assert path.read_text() == "ena\n" and not log
    assert rs.choose_source("auto", RUNS, epicc_dir, log.append, lambda r: ("ena", "why")) == "ena"
    assert path.read_text() == "ena\n" and log[-1] == "why"
    path.write_text("sra\n")                     # of an earlier run
    assert rs.choose_source("auto", RUNS, epicc_dir, log.append, never) == "ena"
    assert path.read_text() == "ena\n" and "could not time" in log[-1]
    assert os.listdir(epicc_dir) == [rs.SOURCE_FILE]


def test_the_run_goes_on_when_the_choice_cannot_be_recorded(tmp_path):
    (tmp_path / "file").write_text("")
    log = []
    assert rs.choose_source("sra", RUNS, tmp_path / "file", log.append) == "sra"
    assert "could not record" in log[-1]


# --- the rules --------------------------------------------------------------

SAMPLE_TREE = (REPO / "workflow" / "rules" / "sample_tree.smk").read_text()


def test_only_sra_runs_left_to_fetch_are_timed(tmp_path):
    body = SAMPLE_TREE[SAMPLE_TREE.index("def sra_runs_to_fetch"):]
    (tmp_path / "trimmed").mkdir()
    # Sample_ID, uid, layout, trim folder (None: a sample with no trimming)
    sheet = [("A", "a", "PE", "no"), ("B", "b", "SE", "no"), ("C", "c", "SE", "no"),
             ("D", "d", "PE", "trimmed"), ("E", "e", "SE", None)]
    ns = {"UID_SOURCE": {"a": ("SRR1,SRR2", "SRA"), "b": ("URL", "https://x/y.gz"), "c": ("SRR3", "SRA"),
                         "d": ("SRR4", "SRA"), "e": ("x", "/x.bam")},
          "os": os, "TREE_TRIM": {s[0]: str(tmp_path / s[3]) for s in sheet if s[3]},
          "samples": pd.DataFrame([s[:3] for s in sheet], columns=["Sample_ID", "uid", "Read_layout"])}
    exec(body[:body.index("\n# ")], ns)

    def job(rule, uid="", checkpoint=False):
        return NS(rule=NS(name=rule), wildcards=NS(uid=uid), is_checkpoint=checkpoint)
    fetch = ns["sra_runs_to_fetch"]
    strands, trim = job("is_stranded", checkpoint=True), job("trim_reads_pe", "d")
    assert fetch(iter([job("fetch_reads_pe", "a"), job("fetch_reads_se", "b"), trim, strands])) == [
        ("SRR1", True), ("SRR2", True)]
    assert fetch([trim]) == []
    # No SRA run to download yet, but a checkpoint may add some
    assert fetch([job("fetch_reads_se", "b"), strands]) == [("SRR1", True), ("SRR2", True), ("SRR3", False)]
    assert fetch([job("fetch_reads_se", "b")]) == []
    assert fetch([trim, strands]) == [("SRR1", True), ("SRR2", True), ("SRR3", False)]


def test_the_choice_is_in_the_shell_text_only():
    """In a param or an input, a run on another day would download again."""
    rules = re.findall(r"^rule fetch_reads_(?:pe|se):\n(.*?)(?=^rule )", SAMPLE_TREE, re.M | re.S)
    assert len(rules) == 2
    for body in rules:
        head, shell = body.split("    shell:")
        assert "SRA_SOURCE_FILE" not in head and 'SRA_SOURCE_FILE="{SRA_SOURCE_FILE}"' in shell


@pytest.mark.parametrize("layout", ["pe", "se"])
@pytest.mark.parametrize("ok", [True, False])
def test_downloaded_files_stay_out_of_a_nodes_tmpdir_and_are_removed(tmp_path, layout, ok):
    """The rule's shell, with use_node_tmpdir: true: the files go under the
    results' .tmp/, TMPDIR with it, and both folders are gone after."""
    from tmpdir_prefix import shell_prefix
    body = re.search(rf"^rule fetch_reads_{layout}:\n(.*?)(?=^rule )", SAMPLE_TREE, re.M | re.S)[1]
    text = body.split('shell:\n        """')[1].split('"""')[0].replace("\\\\", "\\")
    results, node = tmp_path / "results", tmp_path / "node"
    node.mkdir()
    (tmp_path / "fetch.sh").write_text(
        'echo "scratch $5"; echo "tmpdir $TMPDIR"; echo "source $SRA_SOURCE_FILE"; touch "$5/big" "$TMPDIR/small"\n'
        f'echo reads > "$8"; [[ -z "${{9:-}}" ]] || echo reads > "$9"; exit {0 if ok else 3}\n')
    outs = {f"fastq{n}": str(tmp_path / f"R{n}") for n in ((1, 2) if layout == "pe" else (0,))}
    prefix = shell_prefix(str(results), use_node_tmpdir=True).format()
    cmd = prefix + text.format(
        FETCH_SCRATCH=shell_prefix(str(results)).format(), FETCH_READS=tmp_path / "fetch.sh", ENA_SCRIPT="ena.sh",
        SRA_SOURCE_FILE="choice", resources=NS(seq_id="SRR1", fastq_path="SRA"), threads=2,
        wildcards=NS(uid="u"), output=NS(**outs), log=tmp_path / "log")
    res = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, env={**os.environ, "TMPDIR": str(node)})
    assert res.returncode == (0 if ok else 3), res.stdout + res.stderr
    said = dict(line.split(" ", 1) for line in (tmp_path / "log").read_text().splitlines())
    assert said["scratch"].startswith(f"{results}/.tmp/") and said["tmpdir"] == said["scratch"]
    assert said["source"] == "choice" and all(os.path.exists(p) for p in outs.values())
    assert not list((results / ".tmp").iterdir()) and not list(node.iterdir())


# --- fetch_reads.sh ---------------------------------------------------------

PIGZ = shutil.which("pigz")

ENA_TOOL = """echo "ENA $1" >> "$CALLS"
find "$2/.." -type f | sed 's|.*/||' | sort | tr '\n' ' ' >> "$CALLS.disk"; echo >> "$CALLS.disk"
[[ "$ENA" == ok ]] || { echo part > "$2/$1_1.fastq.gz"; exit 1; }
if [[ "$3" == PE ]]; then for m in 1 2; do echo "ena $1 $m" | gzip > "$2/$1_$m.fastq.gz"; done
else echo "ena $1" | gzip > "$2/$1.fastq.gz"; fi
"""
# SRA: what the accession has (PE, SE, none), or how its download goes wrong. As
# in sra-tools, the command starts a second program, whose id goes in $PIDS.
PREFETCH = """#!/bin/bash
acc="${@: -1}"
[[ " $* " == *" --max-size u "* ]] || { echo "runs above 20 GB would be left out"; exit 9; }
while [[ $# -gt 1 ]]; do [[ "$1" == --output-directory ]] && out="$2"; shift; done
echo "SRA $acc" >> "$CALLS"
find "$out/.." -type f | sed 's|.*/||' | sort | tr '\n' ' ' >> "$CALLS.disk"; echo >> "$CALLS.disk"
silent() { sleep 300 & echo $! >> "$PIDS"; wait; }
# As the real one while its server is silent: a TERM doesn't stop it
deaf() { trap '' TERM; echo $$ >> "$PIDS"; while true; do sleep 1; done; }
case "$SRA" in
  fail) exit 3 ;;
  silent) silent ;;
  deaf) deaf ;;
  cut) mkdir "$out/$acc"; echo part > "$out/$acc/$acc.sra.tmp"; silent ;;
  refs) mkdir "$out/$acc"; echo run > "$out/$acc/$acc.sra"; echo part > "$out/$acc/CM1.tmp"; silent ;;
  verify) mkdir "$out/$acc"; echo run > "$out/$acc/$acc.sra"; sleep 6 ;;
  slow) mkdir "$out/$acc"; for i in 1 2 3 4 5 6; do echo part >> "$out/$acc/$acc.sra.tmp"; sleep 1; done ;;
esac
mkdir -p "$out/$acc"; echo run > "$out/$acc/$acc.sra"
"""
FASTERQ_DUMP = """#!/bin/bash
run="${@: -1}"; acc=$(basename "$run")
[[ -s "$run/$acc.sra" ]] || { echo "not the downloaded file: $run"; exit 9; }
while [[ $# -gt 1 ]]; do [[ "$1" == --outdir ]] && out="$2"; [[ "$1" == --temp ]] && tmp="$2"; shift; done
echo big > "$tmp/fasterq.tmp"
case "$SRA" in
  convert) sleep 300 & echo $! >> "$PIDS"; wait ;;
  PE|slow|verify) for m in 1 2; do echo "sra $acc $m" > "$out/${acc}_$m.fastq"; done ;;
  SE) echo "sra $acc" > "$out/$acc.fastq" ;;
esac
"""


def _fetch(tmp_path, layout, first, ena, sra):
    bindir, tmp = tmp_path / "bin", tmp_path / "tmp"
    bindir.mkdir()
    tmp.mkdir()
    for name, text in (("prefetch", PREFETCH), ("fasterq-dump", FASTERQ_DUMP)):
        (bindir / name).write_text(text)
        (bindir / name).chmod(0o755)
    for name in ("setsid", "du"):                 # macOS has no setsid, and a du without GNU's options
        (bindir / name).write_text("#!/bin/bash\nexit 127\n")
        (bindir / name).chmod(0o755)
    (tmp_path / "ena.sh").write_text(ENA_TOOL)
    if first is not None:
        (tmp_path / "source").write_text(first)
    outs = [tmp_path / f"R{n}.gz" for n in ((1, 2) if layout == "PE" else (0,))]
    env = {"PATH": f"{bindir}:{Path(PIGZ).parent}:/usr/bin:/bin", "TMPDIR": str(tmp), "ENA": ena, "SRA": sra,
           "SRA_STALL": "3", "SRA_LOCAL_STALL": "3" if sra == "convert" else "60", "PIDS": str(tmp_path / "pids"),
           "CALLS": str(tmp_path / "calls"), "SRA_SOURCE_FILE": str(tmp_path / "source")}
    res = subprocess.run(["bash", str(SCRIPTS / "fetch_reads.sh"), layout, "SRR1,SRR2", "SRA", "2",
                          str(tmp_path / "scratch"), str(tmp_path / "ena.sh"), "S", *map(str, outs)],
                         capture_output=True, text=True, env=env, cwd=tmp_path)
    assert not list(tmp.iterdir())                # every file goes in the scratch folder
    reads = [gzip.decompress(p.read_bytes()).decode().split("\n")[:-1] for p in outs] if res.returncode == 0 else None
    return res, reads, (tmp_path / "calls").read_text().split("\n")[:-1]


need_pigz = pytest.mark.skipif(PIGZ is None, reason="pigz not on PATH")


@need_pigz
@pytest.mark.parametrize("layout", ["PE", "SE"])
@pytest.mark.parametrize("first,ena,sra_ok,servers,used", [
    (None, "ok", True, ["ENA"], "ena"), ("ena\n", "ok", True, ["ENA"], "ena"),
    ("sra\n", "ok", True, ["SRA"], "sra"),
    ("ena\n", "fail", True, ["ENA", "SRA"], "sra"), ("sra\n", "ok", False, ["SRA", "ENA"], "ena")])
def test_first_server_then_the_other(tmp_path, layout, first, ena, sra_ok, servers, used):
    res, reads, calls = _fetch(tmp_path, layout, first, ena, layout if sra_ok else "fail")
    assert res.returncode == 0, res.stdout + res.stderr
    assert reads == ([[f"{used} SRR{n} {m}" for n in (1, 2)] for m in (1, 2)] if layout == "PE"
                     else [[f"{used} SRR{n}" for n in (1, 2)]])
    assert list(dict.fromkeys(c.split()[0] for c in calls)) == servers
    assert ("falling back" in res.stdout) == (len(servers) == 2)
    assert f"{used.upper()} download complete for S" in res.stdout


@need_pigz
@pytest.mark.parametrize("first", ["ena\n", "sra\n"])
def test_both_servers_failing_fails_the_job(tmp_path, first):
    res, _, calls = _fetch(tmp_path, "PE", first, "fail", "fail")
    assert res.returncode == 1 and "neither ENA nor SRA" in res.stdout and len(calls) == 2


@need_pigz
def test_a_paired_run_declared_se_stops_at_once(tmp_path):
    """ENA's SE file of a paired run holds only the reads without a mate."""
    res, _, calls = _fetch(tmp_path, "SE", "sra\n", "ok", "PE")
    assert res.returncode == 1 and "SRR1 is a paired-end run" in res.stdout and calls == ["SRA SRR1"]


@need_pigz
@pytest.mark.parametrize("layout,sra,message", [
    ("PE", "SE", "SRR1 is a single-end run but S is declared PE"), ("PE", "none", "no paired reads for SRR1"),
    ("SE", "none", "no reads for SRR1")])
def test_ena_is_tried_when_sra_lacks_the_reads(tmp_path, layout, sra, message):
    """And when ENA has none either, the error says what SRA's files showed."""
    for ena in ("ok", "fail"):
        (tmp_path / ena).mkdir()
        res, reads, calls = _fetch(tmp_path / ena, layout, "sra\n", ena, sra)
        assert calls[:2] == ["SRA SRR1", "ENA SRR1"]
        assert res.returncode == (0 if ena == "ok" else 1), res.stdout + res.stderr
        assert (message in res.stdout) == (ena == "fail") and ("ERROR" in res.stdout) == (ena == "fail")
        assert ena == "fail" or reads[0][0].startswith("ena SRR1")


def _alive(pid):
    try:
        return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0] != "Z"
    except FileNotFoundError:
        return False


@need_pigz
@pytest.mark.parametrize("sra,tool", [("silent", "prefetch"), ("cut", "prefetch"), ("refs", "prefetch"),
                                      ("convert", "fasterq-dump")])
def test_a_silent_sra_is_left_for_ena(tmp_path, sra, tool):
    """Silent from the start, after some data, or on the reference sequences of
    an aligned run; or a conversion that hangs: the tool is stopped, with the
    program it started, and ENA takes over."""
    res, reads, calls = _fetch(tmp_path, "PE", "sra\n", "ok", sra)
    assert res.returncode == 0, res.stdout + res.stderr
    assert f"{tool} stopped: no progress for 3 s" in res.stdout and "falling back to ENA" in res.stdout
    assert reads[0] == ["ena SRR1 1", "ena SRR2 1"] and calls == ["SRA SRR1", "ENA SRR1", "ENA SRR2"]
    pids = (tmp_path / "pids").read_text().split()
    assert pids and not any(map(_alive, pids))


@need_pigz
@pytest.mark.parametrize("sra", ["slow", "verify"])
def test_a_slow_sra_is_not_stopped(tmp_path, sra):
    """Longer than the limit in all, but never without data for that long; or
    a complete file that prefetch reads back to check, writing nothing."""
    res, reads, calls = _fetch(tmp_path, "PE", "sra\n", "ok", sra)
    assert res.returncode == 0 and "stopped" not in res.stdout, res.stdout + res.stderr
    assert reads[0] == ["sra SRR1 1", "sra SRR2 1"] and calls == ["SRA SRR1", "SRA SRR2"]


@need_pigz
def test_files_no_longer_needed_are_removed_on_the_way(tmp_path):
    """What is on disk when each download starts: no converted .sra file of the
    run before, and nothing of the server that failed."""
    for name, first, sra in (("ena", "ena\n", "PE"), ("sra", "sra\n", "cut")):
        (tmp_path / name).mkdir()
        res, _, calls = _fetch(tmp_path / name, "PE", first, "ok" if name == "sra" else "fail", sra)
        assert res.returncode == 0, res.stdout + res.stderr
        disk = [line.split() for line in (tmp_path / name / "calls.disk").read_text().splitlines()]
        assert len(disk) == len(calls) == 3 and disk[0] == disk[1] == []
        assert "fasterq.tmp" in disk[2] or name == "sra"
        assert [f for f in disk[2] if f != "fasterq.tmp"] == [
            f"SRR1_{m}.fastq{'.gz' if name == 'sra' else ''}" for m in (1, 2)]


@pytest.mark.parametrize("sra", ["silent", "deaf"])
def test_a_cancelled_job_stops_the_sra_download(tmp_path, sra):
    """The tool has a process group of its own, which a signal to the script's
    doesn't reach."""
    for name, text in (("prefetch", PREFETCH), ("source", "sra\n")):
        (tmp_path / name).write_text(text)
    (tmp_path / "prefetch").chmod(0o755)
    env = {"PATH": f"{tmp_path}:/usr/bin:/bin", "SRA": sra, "SRA_SOURCE_FILE": str(tmp_path / "source"),
           "PIDS": str(tmp_path / "pids"), "CALLS": str(tmp_path / "calls")}
    job = subprocess.Popen(["bash", str(SCRIPTS / "fetch_reads.sh"), "SE", "SRR1", "SRA", "2",
                            str(tmp_path / "scratch"), "ena.sh", "S", str(tmp_path / "R0.gz")],
                           env=env, stdout=subprocess.DEVNULL)
    pids = tmp_path / "pids"
    for _ in range(100):
        if pids.exists() and pids.read_text().strip():
            break
        time.sleep(0.1)
    pid = pids.read_text().strip()
    assert _alive(pid)
    job.terminate()
    job.wait(timeout=20)
    for _ in range(50):
        if not _alive(pid):
            break
        time.sleep(0.1)
    assert not _alive(pid)
