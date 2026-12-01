"""No rm/cp in a per-sample rule may glob on a sample name left open.

Sample outputs share directories (mC/mapped/, mC/tracks/, RNA/tracks/), and one
sample's name can be the start of another's: a second genome (`X__ColCEN`,
`X__ColCEN_v2`) or a merged name that contains a replicate's. A pattern like
`PE__{name}*` or `*"$sname"*bedGraph*` then deletes or copies the other
sample's files, possibly while its own job is still writing them. Names have
to be exact, or the glob anchored on the delimiter that follows the name.
"""

import glob
import os
import re
import subprocess

import pytest

_REPO = os.path.join(os.path.dirname(__file__), "..", "..")
_RULES = sorted(glob.glob(os.path.join(_REPO, "workflow", "rules", "*.smk")))

# The sample name in a rule's shell: the param, or a shell variable holding it.
_NAME = r'(?:\{params\.sample_name\}|\{params\.sname\}|\$\{?\{?sname\}?\}?)'
# Open on the right: name, optional closing quote, then '*' or '_*'.
_OPEN_RIGHT = re.compile(_NAME + r'"?_?\*')
# Open on the left: '*' straight before the name.
_OPEN_LEFT = re.compile(r'\*"?' + _NAME)


def _file_ops(text):
    for n, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if re.match(r"(rm|cp|mv)\s", s):
            yield n, s


@pytest.mark.parametrize("path", _RULES, ids=os.path.basename)
def test_no_open_sample_name_glob(path):
    with open(path) as fh:
        offenders = [f"{n}: {s}" for n, s in _file_ops(fh.read())
                     if _OPEN_RIGHT.search(s) or _OPEN_LEFT.search(s)]
    assert not offenders, (
        f"{os.path.basename(path)}: sample-name glob not anchored:\n  "
        + "\n  ".join(offenders))


def test_pattern_catches_the_old_forms():
    for old in (
        'rm -f {config[output_dir]}/mC/mapped/PE__{params.sample_name}*bedGraph*',
        'rm -f "$outdir/"*"$sname"*bedGraph*',
        'cp {config[output_dir]}/mC/mapped/PE__"{params.sample_name}"*.txt x/',
        'rm -f {config[output_dir]}/RNA/tracks/bg_{params.sample_name}_* y',
    ):
        assert _OPEN_RIGHT.search(old) or _OPEN_LEFT.search(old), old
    assert not _OPEN_RIGHT.search(
        'rm -f x/PE__{params.sample_name}.deduplicated.bedGraph*')
    assert not _OPEN_RIGHT.search('rm -f x/bg_{params.sample_name}_Signal.*')


def _mc_bigwig_cleanup():
    """The bedGraph cleanup loop of make_mc_bigwig_files, as plain bash."""
    text = open(os.path.join(_REPO, "workflow", "rules", "mC.smk")).read()
    block = text[text.index("rule make_mc_bigwig_files:"):]
    loop = re.search(r"\n(\s*for context in CG CHG CHH; do\n\s*rm -f .*?\n\s*done)",
                     block, re.S).group(1)
    return loop.replace("{{", "{").replace("}}", "}")


def test_mc_bigwig_cleanup_leaves_other_samples(tmp_path):
    names = ["WT_rep1__G", "WT_rep1__G_v2", "mC__WT_rep1__G"]
    for name in names:
        for ctx in ("CG", "CHG", "CHH"):
            for suffix in ("", "__plus", "__minus"):
                (tmp_path / f"{name}__{ctx}{suffix}.bedGraph").touch()
    script = f'outdir="{tmp_path}"\nsname="WT_rep1__G"\n{_mc_bigwig_cleanup()}\n'
    subprocess.run(["bash", "-euc", script], check=True)
    left = sorted(p.name for p in tmp_path.iterdir())
    assert not any(n.startswith("WT_rep1__G__") for n in left)
    assert len(left) == 18
