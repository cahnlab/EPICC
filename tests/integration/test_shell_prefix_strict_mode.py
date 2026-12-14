"""The TMPDIR shell.prefix must not cost the workflow bash strict mode.

`set -euo pipefail` is Snakemake's own default for shell commands, but it
applies only while no shell.prefix is registered: `snakemake.shell.
_get_process_prefix` gates it on `_process_prefix is None`. Registering the
TMPDIR prefix therefore drops strict mode for *every* rule unless the prefix
re-asserts it, and a command failing anywhere but last in a rule body then
lets the job exit 0 with truncated output -- `cat missing | pigz > out` leaves
a 23-byte empty gzip that runs on to zero-coverage methylation calls.

These tests assert the *behaviour*, not the shape of the prefix string: the
separators and where the `set` lands are free to change as long as the rule
body still runs strict. `test_stripping_strict_mode_reintroduces_silent_
success` is the control that keeps the other assertions honest -- it shows
the same rule body exiting 0 once strict mode is removed, so a pass here
cannot come from strict mode arriving by some other route.

The prefix under test is the one workflow/Snakefile registers
(`workflow/scripts/tmpdir_prefix.py`), in both of its forms: under the output
directory (default) and under the inherited TMPDIR (`use_node_tmpdir: true`).
Either way each job must get a scratch folder no other job shares, since rules
write fixed names there.
"""

import os
import re
import shutil
import subprocess
import sys
import textwrap

import pytest

_REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SNAKEFILE = os.path.join(_REPO_ROOT, "workflow", "Snakefile")
sys.path.insert(0, os.path.join(_REPO_ROOT, "workflow"))

from scripts.tmpdir_prefix import shell_prefix  # noqa: E402

MODES = pytest.mark.parametrize("node", [False, True], ids=["output_dir", "node"])

# Bash brace groups are doubled because Snakemake .format()s the shell string;
# `{output}` is the one real field. The trailing marker must never be reached:
# errexit has to stop the body at the failing command.
_PIPELINE_FAILURE = '''
rule all:
    output: "out.txt"
    shell:
        """
        {{
        cat /nonexistent/file | gzip > {output}
        printf "REACHED_END\\n"
        }} 2>&1 | tee -a log.txt
        """
'''

# Same, without a pipeline: covers errexit on its own rather than pipefail.
_PLAIN_FAILURE = '''
rule all:
    output: "out.txt"
    shell:
        """
        {{
        false
        printf "REACHED_END\\n" > {output}
        }} 2>&1 | tee -a log.txt
        """
'''

# Covers nounset.
_UNSET_VARIABLE = '''
rule all:
    output: "out.txt"
    shell:
        """
        {{
        printf "%s\\n" "$DEFINITELY_NOT_SET_BY_ANYTHING" > {output}
        printf "REACHED_END\\n"
        }} 2>&1 | tee -a log.txt
        """
'''

_HEALTHY = '''
rule all:
    output: "out.txt"
    shell:
        """
        {{
        printf "%s\\n" "$TMPDIR"
        test -d "$TMPDIR" && printf "TMPDIR_EXISTS\\n"
        printf "TMP=%s TEMP=%s TEMPDIR=%s\\n" "$TMP" "$TEMP" "$TEMPDIR"
        }} > {output} 2>&1
        """
'''


def _shipped_prefix(tmpdir_base, node=False):
    """The prefix string as Snakemake will receive it."""
    return shell_prefix(str(tmpdir_base), node)


def _without_strict_mode(prefix):
    """The same prefix with the strict-mode assertion removed.

    Takes the following separator with it so the remainder is still valid
    bash whether the prefix chains with ';' or '&&'.
    """
    stripped, n = re.subn(r"set -euo pipefail\s*(?:;|&&)?\s*", "", prefix, count=1)
    assert n == 1, "no strict-mode assertion to strip"
    return stripped


class TestPrefixSource:
    def test_snakefile_registers_it(self):
        with open(_SNAKEFILE) as fh:
            src = fh.read()
        calls = re.findall(r"\bshell\.prefix\s*\(", src)
        assert len(calls) == 1, f"expected one shell.prefix(...) in {_SNAKEFILE}"
        assert "shell.prefix(_tmpdir_shell_prefix(RESULTS_DIR, USE_NODE_TMPDIR))" in src, (
            "the Snakefile must register tmpdir_prefix.shell_prefix, with "
            "use_node_tmpdir, for every run")
        assert "USE_NODE_TMPDIR = node_tmpdir(config)" in src, (
            "use_node_tmpdir must be read as a switch, not with bool()")

    @pytest.mark.parametrize("value, expected", [
        (None, False), (False, False), (True, True),
        ("false", False), ("False", False), ("no", False), ("0", False),
        ("true", True), ("yes", True), ("1", True),
    ])
    def test_use_node_tmpdir_is_read_as_a_switch(self, value, expected):
        """A quoted "false" must not turn node mode on, as bool() did."""
        from scripts.config_validation import node_tmpdir
        cfg = {} if value is None else {"use_node_tmpdir": value}
        assert node_tmpdir(cfg) is expected

    def test_use_node_tmpdir_that_is_no_switch(self):
        from scripts.config_validation import node_tmpdir
        with pytest.raises(ValueError, match="use_node_tmpdir"):
            node_tmpdir({"use_node_tmpdir": "sometimes"})

    @MODES
    def test_reasserts_strict_mode(self, node):
        assert "set -euo pipefail" in _shipped_prefix("/x", node), (
            "the prefix must re-assert strict mode; registering any prefix "
            "disables Snakemake's own")

    @MODES
    def test_strict_mode_is_not_disabled_afterwards(self, node):
        tail = _shipped_prefix("/x", node).rsplit("set -euo pipefail", 1)[1]
        assert not re.search(r"set \+(?:[eux]|o\s+(?:errexit|nounset|pipefail))",
                             tail), (
            f"strict mode is turned back off later in the prefix: {tail!r}")


@pytest.mark.skipif(shutil.which("snakemake") is None,
                    reason="Snakemake not installed")
class TestPrefixBehaviour:
    def _run(self, tmp_path, rule_text, prefix=None, node=False, env=None, jobs=1,
             extra=()):
        if prefix is None:
            prefix = _shipped_prefix(tmp_path / "results", node)
        snakefile = tmp_path / "Snakefile"
        # %r keeps the doubled braces intact: Snakemake .format()s the prefix
        # itself, exactly as it does the one in workflow/Snakefile.
        snakefile.write_text("shell.prefix(%r)\n" % prefix
                             + textwrap.dedent(rule_text))
        return subprocess.run(
            ["snakemake", f"-j{jobs}", "--nolock", "-s", str(snakefile),
             "-d", str(tmp_path), *extra],
            # cwd is the temp dir so the repo's profiles/default is not picked up.
            cwd=str(tmp_path),
            capture_output=True, text=True, timeout=300, env=env,
        )

    def _assert_body_stopped(self, tmp_path, result):
        assert result.returncode != 0, (
            "a command failing mid-rule must fail the job:\n" + result.stdout)
        assert not (tmp_path / "out.txt").exists(), \
            "Snakemake should have removed the incomplete output"
        log = tmp_path / "log.txt"
        if log.exists():
            assert "REACHED_END" not in log.read_text(), \
                "the body ran past the failing command"

    @MODES
    def test_pipeline_failure_fails_the_job(self, tmp_path, node):
        """pipefail: the failing command is the head of a pipe."""
        self._assert_body_stopped(
            tmp_path, self._run(tmp_path, _PIPELINE_FAILURE, node=node))

    @MODES
    def test_plain_failure_fails_the_job(self, tmp_path, node):
        """errexit on its own, with no pipeline involved."""
        self._assert_body_stopped(
            tmp_path, self._run(tmp_path, _PLAIN_FAILURE, node=node))

    @MODES
    def test_unset_variable_fails_the_job(self, tmp_path, node):
        """nounset."""
        self._assert_body_stopped(
            tmp_path, self._run(tmp_path, _UNSET_VARIABLE, node=node))

    @MODES
    def test_stripping_strict_mode_reintroduces_silent_success(self, tmp_path, node):
        """Control: without strict mode the same body exits 0 and ships junk.

        If this ever starts failing, the assertions above have stopped
        measuring the prefix and are passing for some other reason.
        """
        prefix = _without_strict_mode(_shipped_prefix(tmp_path / "results", node))
        result = self._run(tmp_path, _PIPELINE_FAILURE, prefix=prefix)
        assert result.returncode == 0, (
            "expected the known silent-success failure mode without strict "
            "mode:\n" + result.stdout + result.stderr)
        assert (tmp_path / "out.txt").exists(), \
            "expected a truncated output file to survive"
        assert "REACHED_END" in (tmp_path / "log.txt").read_text(), \
            "expected the body to run past the failing command"

    def test_healthy_rule_runs_with_tmpdir_routed(self, tmp_path):
        result = self._run(tmp_path, _HEALTHY)
        assert result.returncode == 0, result.stdout + result.stderr
        written = (tmp_path / "out.txt").read_text()
        tmpdir = written.splitlines()[0].strip()
        assert "TMPDIR_EXISTS" in written, \
            f"TMPDIR was not created: {written!r}"
        assert tmpdir.startswith(str(tmp_path)), \
            f"TMPDIR should sit under the output dir: {tmpdir!r}"
        assert "/.tmp/" in tmpdir, f"TMPDIR not routed: {tmpdir!r}"
        # The doubled braces must have survived Snakemake's .format() and been
        # expanded by bash, not left as a literal.
        assert "{" not in tmpdir and "}" not in tmpdir, \
            f"brace escaping leaked into TMPDIR: {tmpdir!r}"
        # Named so epicc clean --tmp can tell whether its job still runs:
        # local@<host>.<pid>.<mktemp suffix> outside a SLURM job.
        name = os.path.basename(tmpdir)
        host = os.uname().nodename
        assert re.fullmatch(rf"local@{re.escape(host)}\.\d+\.[A-Za-z0-9]{{6}}", name), name
        assert f"TMP={tmpdir} TEMP={tmpdir} TEMPDIR={tmpdir}" in written, (
            f"TMP, TEMP and TEMPDIR must name the job's folder too: {written!r}")

    def test_node_mode_sets_all_four_names(self, tmp_path):
        node_tmp = tmp_path / "node_tmp"
        node_tmp.mkdir()
        result = self._run(tmp_path, _HEALTHY, node=True,
                           env={**os.environ, "TMPDIR": str(node_tmp)})
        assert result.returncode == 0, result.stdout + result.stderr
        written = (tmp_path / "out.txt").read_text()
        tmpdir = written.splitlines()[0].strip()
        assert f"TMP={tmpdir} TEMP={tmpdir} TEMPDIR={tmpdir}" in written, written

    def test_node_tmpdir_is_a_folder_of_its_own(self, tmp_path):
        """use_node_tmpdir: under the inherited TMPDIR, one folder per job."""
        node_tmp = tmp_path / "node_tmp"
        node_tmp.mkdir()
        result = self._run(tmp_path, _HEALTHY, node=True,
                           env={**os.environ, "TMPDIR": str(node_tmp)})
        assert result.returncode == 0, result.stdout + result.stderr
        tmpdir = (tmp_path / "out.txt").read_text().splitlines()[0].strip()
        assert os.path.dirname(tmpdir) == str(node_tmp), \
            f"TMPDIR should be a new folder in the node's TMPDIR: {tmpdir!r}"
        assert os.path.basename(tmpdir).startswith("epicc."), tmpdir
        assert not os.path.exists(tmpdir), "the EXIT trap should remove it"
        assert not (tmp_path / "results").exists(), \
            "nothing should be written under the output directory"

    @MODES
    def test_concurrent_jobs_get_different_folders(self, tmp_path, node):
        """Rules write fixed names in TMPDIR: two jobs must never share one."""
        rules = textwrap.dedent('''
            rule all:
                input: expand("out{i}.txt", i=range(4))
            rule one:
                output: "out{i}.txt"
                shell:
                    """
                    printf "%s\\n" "$TMPDIR" > {output}
                    sleep 2
                    """
        ''')
        node_tmp = tmp_path / "node_tmp"
        node_tmp.mkdir()
        result = self._run(tmp_path, rules, node=node, jobs=4,
                           env={**os.environ, "TMPDIR": str(node_tmp)})
        assert result.returncode == 0, result.stdout + result.stderr
        dirs = {(tmp_path / f"out{i}.txt").read_text().strip() for i in range(4)}
        assert len(dirs) == 4, f"jobs shared a TMPDIR: {sorted(dirs)}"

    @MODES
    def test_scratch_folder_failure_stops_the_job(self, tmp_path, node):
        """A folder that can't be made stops the job before the rule body.

        Chained into the body with '&&', a failed mktemp skipped only the
        body's first command (errexit ignores a failure before the last '&&'
        of a list) and ran the rest: a stats table lost its header line and
        the job exited 0. The body touches a marker outside its outputs,
        which Snakemake would delete on failure, so a body that ran at all
        shows. Under use_node_tmpdir the job gets a tmpdir resource it can't
        write to (Snakemake replaces a missing TMPDIR with /tmp and creates
        a missing resource folder); by default, a read-only results/.tmp.
        """
        rules = textwrap.dedent('''
            rule all:
                output: "out.txt"
                shell:
                    """
                    touch body_ran
                    printf "header\\\\n" > {output}
                    printf "row\\\\n" >> {output}
                    """
        ''')
        if os.geteuid() == 0:
            pytest.skip("root writes to a read-only folder")
        if node:
            locked = tmp_path / "locked"
            extra = ("--default-resources", f"tmpdir='{locked}'")
        else:
            locked = tmp_path / "results" / ".tmp"
            extra = ()
        locked.mkdir(parents=True)
        locked.chmod(0o555)
        try:
            result = self._run(tmp_path, rules, node=node, extra=extra)
        finally:
            locked.chmod(0o755)
        assert result.returncode != 0, (
            "the job must fail when its scratch folder can't be made:\n"
            + result.stdout + result.stderr)
        assert not (tmp_path / "body_ran").exists(), \
            "no command of the rule body may run"
