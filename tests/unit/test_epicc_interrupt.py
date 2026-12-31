"""Ctrl-C reaches Snakemake too, which stops its jobs and unlocks the folder:
epicc waits for it instead of killing it."""

import os
import signal
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

# Stands for Snakemake: takes a second to clean up after an interrupt.
CHILD = """
import signal, sys, time
def stop(*_):
    time.sleep(1)
    open("cleaned", "w").close()
    sys.exit(3)
signal.signal(signal.SIGINT, stop)
open("ready", "w").close()
time.sleep(30)
"""
DRIVER = """
import importlib.util, signal, sys
# a test run started in the background (&) ignores the interrupt, and so would this
signal.signal(signal.SIGINT, signal.default_int_handler)
from importlib.machinery import SourceFileLoader
loader = SourceFileLoader("epicc_cli_interrupt", sys.argv[1])
mod = importlib.util.module_from_spec(importlib.util.spec_from_loader("epicc_cli_interrupt", loader))
loader.exec_module(mod)
sys.exit(mod._run_snakemake([sys.executable, "child.py"]))
"""


def test_epicc_waits_for_snakemake(tmp_path):
    (tmp_path / "child.py").write_text(CHILD)
    (tmp_path / "driver.py").write_text(DRIVER)
    proc = subprocess.Popen([sys.executable, "driver.py", str(REPO / "epicc")], cwd=tmp_path,
                            stderr=subprocess.PIPE, text=True, start_new_session=True)
    deadline = time.time() + 20
    while not (tmp_path / "ready").exists() and time.time() < deadline:
        time.sleep(0.05)
    os.killpg(proc.pid, signal.SIGINT)         # as the terminal does
    err = proc.communicate(timeout=20)[1]
    assert (tmp_path / "cleaned").exists(), err
    assert proc.returncode == 3 and "Waiting for Snakemake" in err and "Traceback" not in err
