"""align_chip's sort plan: threads x -m stays within what the aligner leaves."""

import re
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow"))

from scripts.sort_memory import (  # noqa: E402
    CHROMAP_FIXED_MB, CHROMAP_THREAD_MB, MB_PER_MIB, MIN_THREAD_MIB, PIPE_MB,
    SORT_OVERHEAD, align_sort_plan, path_mb, sort_note, sort_plan,
)


@pytest.mark.parametrize("mem_mb, threads, aligner_mb", [
    (32000, 8, 0), (32000, 8, 7500), (32000, 32, 1000), (16000, 16, 1000),
    (8000, 8, 5000), (64000, 4, 20000), (32000, 1, 1000),
])
def test_sort_fits_what_the_aligner_leaves(mem_mb, threads, aligner_mb):
    n, per = sort_plan(mem_mb, threads, aligner_mb)
    assert 1 <= n <= threads
    assert per >= MIN_THREAD_MIB
    if n * MIN_THREAD_MIB * SORT_OVERHEAD <= mem_mb - aligner_mb:
        assert n * per * MB_PER_MIB * SORT_OVERHEAD <= mem_mb - aligner_mb


def test_uses_every_thread_when_memory_allows():
    assert sort_plan(32000, 8, 1000)[0] == 8


def test_fewer_threads_rather_than_less_than_the_floor():
    # 32 threads in 32 GB: 768M each would be 24.6 GB plus overhead.
    n, per = sort_plan(32000, 32, 1000)
    assert n < 32 and per >= MIN_THREAD_MIB
    assert n * per * MB_PER_MIB * SORT_OVERHEAD <= 31000


def test_one_thread_when_the_aligner_takes_everything():
    assert sort_plan(32000, 8, 40000) == (1, MIN_THREAD_MIB)


def test_index_and_chromap_fasta_count_against_the_sort(tmp_path):
    index = tmp_path / "bt2_index"
    index.mkdir()
    (index / "g.1.bt2").write_bytes(b"\0" * 3_000_000)
    (index / "g.rev.1.bt2").write_bytes(b"\0" * 2_000_000)
    assert path_mb(index) == pytest.approx(5.0)
    fasta = tmp_path / "g.fa"
    fasta.write_bytes(b"\0" * 1_000_000)
    assert path_mb(fasta) == pytest.approx(1.0)
    assert path_mb(tmp_path / "missing") == 0
    bt2 = align_sort_plan(10000, 4, str(index))
    chromap = align_sort_plan(10000, 4, str(index), str(fasta))
    assert bt2 == sort_plan(10000, 4, 1.5 * 5.0 + PIPE_MB)
    assert chromap == sort_plan(
        10000, 4, 6.0 + CHROMAP_FIXED_MB + 4 * CHROMAP_THREAD_MB + PIPE_MB)


def test_hg38_chromap_at_the_default_32_gb():
    # chromap's hg38 index and FASTA came to 15.8 GB and peaked at 23 GB on
    # 4.2M pairs with --low-mem; the sort still gets several threads.
    n, per = sort_plan(32000, 8, 15800 + CHROMAP_FIXED_MB
                       + 8 * CHROMAP_THREAD_MB + PIPE_MB)
    assert n >= 4 and per >= MIN_THREAD_MIB


def test_sort_note(tmp_path):
    index = tmp_path / "g.index"
    index.write_bytes(b"\0" * 2_000_000)
    note = sort_note(32000, 8, str(index))
    assert note.startswith("samtools sort: 8 threads x ")
    assert "mem_mb 32000" in note and "WARNING" not in note
    low = sort_note(4000, 8, str(index), str(index))
    assert low.startswith(f"samtools sort: 1 threads x {MIN_THREAD_MIB}M")
    assert "WARNING: align_chip's mem_mb (4000)" in low
    assert "a cluster profile" in low and "set-resources" in low
    # The size it asks for is enough for one thread at the floor.
    need = int(low.split("at least ")[1].split()[0])
    assert sort_plan(need, 8, 4 + CHROMAP_FIXED_MB + 8 * CHROMAP_THREAD_MB
                     + PIPE_MB) == (1, MIN_THREAD_MIB)
    assert "WARNING" not in sort_note(need, 8, str(index), str(index))


def test_align_chip_uses_the_plan_and_uncompressed_pipes():
    text = (REPO / "workflow/rules/sample_tree.smk").read_text()
    body = text[text.index("rule align_chip:"):text.index("rule align_rna")]
    sorts = re.findall(r"samtools sort (-@ \S+) -m (\S+)", body)
    assert sorts == [("-@ {params.sort_threads}", "{params.sort_mem}")] * 2
    # In-pipe stages hand on uncompressed BAM, with no fixed thread count.
    pipe = [l for l in body.splitlines()
            if re.search(r"\|\s*samtools (view|fixmate)", l)]
    assert len(pipe) == 4
    assert all(" -u " in l and "-@" not in l and "-b" not in l for l in pipe)
    assert 'printf "%s\\n" "{params.sort_note}"' in body


def test_chromap_runs_low_mem_in_its_own_folder():
    text = (REPO / "workflow/rules/sample_tree.smk").read_text()
    body = text[text.index("rule align_chip:"):text.index("rule align_rna")]
    call = body[body.index("(cd \"$TMPDIR/chromap\""):]
    call = call[:call.index("}}")]
    assert "exec chromap" in call and "--low-mem" in call
    # Inside the folder every path must be absolute.
    assert '-r "$fasta" -x "$index"' in call
    assert 'fasta=$(realpath "{input.fasta}")' in body
    assert 'index=$(realpath "{input.index}")' in body
    assert 'fastqs[i]=$(realpath' in body
