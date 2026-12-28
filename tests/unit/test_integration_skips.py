"""Without Snakemake on PATH every integration test that needs it skips: none
fails or stops on an error."""

import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def test_no_integration_test_fails_without_snakemake(tmp_path):
    path = [d for d in os.environ["PATH"].split(os.pathsep) if not os.access(os.path.join(d, "snakemake"), os.X_OK)]
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "tests/integration", "-q", "-p", "no:cacheprovider",
         f"--basetemp={tmp_path / 'inner'}"],
        cwd=REPO, env={**os.environ, "PATH": os.pathsep.join(path)}, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout[-3000:]
    assert re.search(r"\d+ skipped", proc.stdout)
