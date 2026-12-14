"""The shell prefix that gives every rule shell a scratch folder of its own.

workflow/Snakefile registers ``shell_prefix(...)`` with ``shell.prefix``. Every
job gets a new folder, made by ``mktemp -d`` and removed by an EXIT trap, and
exported as TMPDIR, TMP, TEMP and TEMPDIR: Snakemake exports its ``tmpdir``
resource under all four names, and a tool reading any of them must not land
in a folder other jobs share.

- By default the folder sits under ``{output_dir}/.tmp/``, named
  ``<owner>.<pid>.XXXXXX``: owner is ``$SLURM_JOB_ID``, or ``local@<host>``
  (``uname -n``) when the job runs outside a SLURM job of its own, and pid is
  the job shell's ``$$``. ``epicc clean --tmp`` reads the name back
  (``parse_tmp_dir_name``) to leave alone a folder whose SLURM job is queued
  or running, or whose shell still runs on this host. The ``mktemp`` suffix
  keeps a folder a killed job left behind (SIGKILL escapes the trap) from
  being taken over by a later shell with the same PID and job ID, stale
  sort chunks included.
- With ``use_node_tmpdir: true`` it sits under the TMPDIR the job inherits
  (the launching shell's, a site prolog's or the profile precommand's;
  Snakemake exports ``/tmp`` when none is set), named ``epicc.XXXXXX``.

Rules write fixed names in TMPDIR (``$TMPDIR/sorted.bam``, the
``$TMPDIR/merge.sort`` prefix of samtools sort, ``$TMPDIR/display.tsv``), so
two jobs must never share one: ``samtools sort`` given a temp prefix another
sort is using exits 0 with reads missing, and ``align_chip`` would run markdup
on another sample's sorted BAM. A shared node ``/tmp`` is the case the second
form exists for.

The prefix also re-asserts ``set -euo pipefail``: Snakemake applies its own
strict mode only while no prefix is registered
(``snakemake.shell._get_process_prefix``), and rule bodies piped into
``tee`` would otherwise exit 0 when an earlier command fails.

The string goes through Snakemake's ``str.format`` (like a rule's shell
text), so braces meant for bash are doubled.
"""

import os


def shell_prefix(results_dir, use_node_tmpdir=False):
    """The text to register with ``shell.prefix`` (still to be formatted)."""
    if use_node_tmpdir:
        make = 'TMPDIR_JOB=$(mktemp -d "${{TMPDIR:-/tmp}}/epicc.XXXXXX"); '
    else:
        # Absolute: some tools chdir before they use TMPDIR (R CMD INSTALL's
        # lazy-load step in create_GO_database), and a relative path would
        # then point nowhere. $$ as well as the job ID: a local --cores N run
        # inside one sbatch allocation shares the job ID across its jobs.
        base = os.path.abspath(results_dir) + "/.tmp"
        make = (f'mkdir -p "{base}"; '
                f'TMPDIR_JOB=$(mktemp -d "{base}/'
                '${{SLURM_JOB_ID:-local@$(uname -n)}}.$$.XXXXXX"); ')
    # Steps end in ';', not '&&': errexit ignores a failure before the last
    # '&&' of a list, so a chain into the rule body would skip the body's
    # first command and run the rest when the folder can't be made.
    return ('set -euo pipefail; '
            + make
            + 'trap \'rm -rf "$TMPDIR_JOB"\' EXIT; '
            'export TMPDIR="$TMPDIR_JOB" TMP="$TMPDIR_JOB" '
            'TEMP="$TMPDIR_JOB" TEMPDIR="$TMPDIR_JOB"; ')
