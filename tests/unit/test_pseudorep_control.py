"""pseudorep_control: the option, epicc's flag, and match_control_depth.sh.

The script samples a control BAM to the IP's fragment count (single-end
reads and first mates, as MACS2 counts tags; mates kept together), and uses
the control whole when it has no more fragments than the IP.
"""

import importlib.util
import os
import shutil
import subprocess
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from config_validation import pseudorep_control_mode  # noqa: E402

SCRIPT = REPO / "workflow" / "scripts" / "match_control_depth.sh"
SAMTOOLS = shutil.which("samtools")


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_pseudorep", str(REPO / "epicc"))
    spec = importlib.util.spec_from_loader("epicc_cli_pseudorep", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_pseudorep", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


# --- the option -------------------------------------------------------------

@pytest.mark.parametrize("config, mode", [
    ({}, "matched"),
    ({"pseudorep_control": None}, "matched"),
    ({"pseudorep_control": "matched"}, "matched"),
    ({"pseudorep_control": "halves"}, "halves"),
    ({"pseudorep_control": " Full "}, "full"),
])
def test_modes(config, mode):
    assert pseudorep_control_mode(config) == mode


def test_unknown_mode_is_refused():
    with pytest.raises(ValueError, match="pseudorep_control must be one of matched, halves, full"):
        pseudorep_control_mode({"pseudorep_control": "merged"})


def test_shipped_default_is_matched():
    import yaml
    opts = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
    assert opts["pseudorep_control"] == "matched"
    html = (REPO / "tools" / "epicc-builder.html").read_text()
    assert 'pseudorep_control: "matched",' in html


def _override(*flags):
    args = epicc.build_parser().parse_args(["run", "--samples", "s.tsv", *flags])
    return [o for o in epicc._collect_config_overrides(args)
            if o.startswith("pseudorep_control")]


@pytest.mark.parametrize("flags, expected", [
    ((), []),
    (("--pseudorep-control", "halves"), ["pseudorep_control=halves"]),
    (("--pseudorep-control", "full"), ["pseudorep_control=full"]),
    (("--pseudorep-control", "matched"), ["pseudorep_control=matched"]),
])
def test_cli_flag(flags, expected):
    assert _override(*flags) == expected


def test_cli_rejects_unknown_mode():
    with pytest.raises(SystemExit):
        _override("--pseudorep-control", "merged")


# --- match_control_depth.sh -------------------------------------------------

needs_samtools = pytest.mark.skipif(SAMTOOLS is None, reason="samtools not found")

HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000\n"


def _bam(path, n, paired=False, prefix="r", n_pairs=0):
    """A coordinate-sorted BAM of n reads (n pairs when paired), plus n_pairs
    more pairs (a mixed-layout merged BAM), and one unmapped and one secondary
    record, which the counts must skip."""
    lines = []
    for i in range(n + n_pairs):
        pos = 1 + (i * 37) % 900000
        if paired or i >= n:
            lines.append(f"{prefix}{i}\t99\tchr1\t{pos}\t60\t50M\t=\t{pos + 100}\t150\t{'A' * 50}\t{'I' * 50}")
            lines.append(f"{prefix}{i}\t147\tchr1\t{pos + 100}\t60\t50M\t=\t{pos}\t-150\t{'A' * 50}\t{'I' * 50}")
        else:
            lines.append(f"{prefix}{i}\t0\tchr1\t{pos}\t60\t50M\t*\t0\t0\t{'A' * 50}\t{'I' * 50}")
    lines.append(f"{prefix}sec\t256\tchr1\t10\t0\t50M\t*\t0\t0\t*\t*")
    lines.append(f"{prefix}unm\t4\t*\t0\t0\t*\t*\t0\t0\t{'A' * 50}\t{'I' * 50}")
    sam = path.with_suffix(".sam")
    sam.write_text(HEADER + "\n".join(lines) + "\n")
    subprocess.run([SAMTOOLS, "sort", "-o", str(path), str(sam)], check=True)
    return path


def _count(path):
    out = subprocess.run([SAMTOOLS, "view", "-c", "-F", "0x984", str(path)],
                         check=True, capture_output=True, text=True).stdout
    return int(out)


def _run(ip, ctrl, out, seed=11):
    return subprocess.run(["bash", str(SCRIPT), str(ip), str(ctrl), str(out), str(seed), "1"],
                          capture_output=True, text=True)


@needs_samtools
def test_control_is_sampled_to_the_ip_depth(tmp_path):
    ip = _bam(tmp_path / "ip.bam", 2000, prefix="ip")
    ctrl = _bam(tmp_path / "ctrl.bam", 8000, prefix="c")
    out = tmp_path / "out.bam"
    r = _run(ip, ctrl, out)
    assert r.returncode == 0, r.stderr
    n = _count(out)
    # a binomial sample of 8000 at p = 0.25: sd ~39
    assert 1800 < n < 2200, n
    assert "Sampling a fraction 0.2500000000" in r.stdout


@needs_samtools
def test_mixed_layouts_are_matched_by_fragments(tmp_path):
    # A merged sample of a PE and an SE replicate, against a control whose PE
    # share differs (Evan's stomach CTCF case on PR 174): IP 600 pairs + 400
    # SE reads = 1000 fragments; control 300 pairs + 2700 SE reads = 3000.
    # Counting every mate gave 1600 / 3300 = 0.485 and a control half again
    # too deep; MACS2 keeps one tag per fragment, so the fraction is 1/3.
    ip = _bam(tmp_path / "ip.bam", 400, prefix="ip", n_pairs=600)
    ctrl = _bam(tmp_path / "ctrl.bam", 2700, prefix="c", n_pairs=300)
    assert _count(ip) == 1000 and _count(ctrl) == 3000
    out = tmp_path / "out.bam"
    r = _run(ip, ctrl, out)
    assert r.returncode == 0, r.stderr
    assert "Sampling a fraction 0.3333333333" in r.stdout
    # binomial, 3000 fragments at p = 1/3: sd ~26
    assert 880 < _count(out) < 1120, _count(out)


@needs_samtools
def test_sampling_keeps_mates_together(tmp_path):
    ip = _bam(tmp_path / "ip.bam", 1000, paired=True, prefix="ip")
    ctrl = _bam(tmp_path / "ctrl.bam", 3000, paired=True, prefix="c")
    out = tmp_path / "out.bam"
    assert _run(ip, ctrl, out).returncode == 0
    names = subprocess.run([SAMTOOLS, "view", "-F", "0x904", str(out)], check=True,
                           capture_output=True, text=True).stdout.split("\n")
    counts = {}
    for line in filter(None, names):
        counts[line.split("\t")[0]] = counts.get(line.split("\t")[0], 0) + 1
    assert counts and set(counts.values()) == {2}
    assert 1700 < 2 * len(counts) < 2300


@needs_samtools
def test_seed_makes_it_reproducible_and_seeds_differ(tmp_path):
    ip = _bam(tmp_path / "ip.bam", 1000, prefix="ip")
    ctrl = _bam(tmp_path / "ctrl.bam", 5000, prefix="c")

    def names(seed, name):
        out = tmp_path / name
        assert _run(ip, ctrl, out, seed).returncode == 0
        return subprocess.run([SAMTOOLS, "view", str(out)], check=True,
                              capture_output=True, text=True).stdout

    assert names(11, "a.bam") == names(11, "b.bam")
    assert names(11, "a.bam") != names(12, "c.bam")


@needs_samtools
@pytest.mark.parametrize("n_ctrl", [500, 1000])
def test_a_control_no_deeper_than_the_ip_is_used_whole(tmp_path, n_ctrl):
    ip = _bam(tmp_path / "ip.bam", 1000, prefix="ip")
    ctrl = _bam(tmp_path / "ctrl.bam", n_ctrl, prefix="c")
    out = tmp_path / "out.bam"
    r = _run(ip, ctrl, out)
    assert r.returncode == 0, r.stderr
    assert "using all of it" in r.stdout
    assert out.read_bytes() == ctrl.read_bytes()
    # a hard link: removing the control (a temp merged BAM) keeps the output
    os.remove(ctrl)
    assert _count(out) == n_ctrl


@needs_samtools
def test_an_ip_without_reads_stops(tmp_path):
    ip = _bam(tmp_path / "ip.bam", 0, prefix="ip")
    ctrl = _bam(tmp_path / "ctrl.bam", 100, prefix="c")
    r = _run(ip, ctrl, tmp_path / "out.bam")
    assert r.returncode == 1 and "has no mapped fragments" in r.stderr


def test_usage_error_without_arguments():
    r = subprocess.run(["bash", str(SCRIPT)], capture_output=True, text=True)
    assert r.returncode == 2 and "Usage" in r.stderr
