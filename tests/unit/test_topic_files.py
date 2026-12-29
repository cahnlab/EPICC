"""Every source file has a topic file in .claude/rules/, and every path in one exists.

Claude Code loads a topic file when a file matching its `paths:` is opened. A
source file no topic lists gets no notes, and a pattern that matches nothing
(a renamed or removed file) loads nothing, both without a word.
"""

import glob
import os
import re
import subprocess

import pytest
import yaml

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_TOPICS = sorted(glob.glob(os.path.join(_REPO, ".claude", "rules", "*.md")))
_SOURCES = ("epicc", "workflow/", "tools/", "profiles/")


def _expand(pattern):
    """The patterns a `{a,b}` pattern stands for."""
    m = re.search(r"\{([^{}]*)\}", pattern)
    if not m:
        return [pattern]
    return [p for word in m[1].split(",")
            for p in _expand(pattern[:m.start()] + word + pattern[m.end():])]


def _regex(pattern):
    parts = {"**/": "(?:.*/)?", "**": ".*", "*": "[^/]*"}
    return re.compile("".join(
        parts.get(p) or re.escape(p)
        for p in re.split(r"(\*\*/|\*\*|\*)", pattern.lstrip("/"))))


def _paths(topic):
    with open(topic, encoding="utf-8") as f:
        return yaml.safe_load(f.read().split("---\n")[1])["paths"]


def _patterns():
    return [(os.path.basename(t), p) for t in _TOPICS
            for whole in _paths(t) for p in _expand(whole)]


@pytest.fixture(scope="module")
def repo_files():
    """Tracked files, and new ones not added yet; not the ignored ones."""
    out = subprocess.run(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard"],
        cwd=_REPO, capture_output=True, text=True)
    if out.returncode:
        pytest.skip("needs a git checkout")
    return [f for f in out.stdout.splitlines()
            if os.path.exists(os.path.join(_REPO, f))]


def test_every_pattern_matches_a_file(repo_files):
    assert _TOPICS
    dead = [(t, p) for t, p in _patterns()
            if not any(_regex(p).fullmatch(f) for f in repo_files)]
    assert not dead, f"match no file: {dead}"


def test_every_source_file_has_a_topic(repo_files):
    regexes = [_regex(p) for _, p in _patterns()]
    alone = [f for f in repo_files if f.startswith(_SOURCES)
             and not any(r.fullmatch(f) for r in regexes)]
    assert not alone, f"add to the paths: of a topic in .claude/rules/: {alone}"
