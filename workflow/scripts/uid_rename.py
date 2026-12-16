"""Renaming the UID tree in place when uid_prefix_length changes (§11.2 of
dev/docs/sample-uid-cache.md).

The manifest keeps every sample's full digest, so the UID under the old and
the new prefix length are both known: a change of length is a rename of
``<output_dir>/sample_cache/<old UID>`` to ``<new UID>``, never a rerun. Three
things name a UID besides the folder, and each is rewritten with it:

  the links into the tree   relative symlinks under <output_dir> (final__ BAMs,
                            CX reports, tracks, ShortStack folders, ...);
  Snakemake's job records   .snakemake/metadata (and incomplete/) in every
                            working directory that has run on the output
                            directory (the manifest's workdirs), filed by
                            output path, holding
                            each job's input paths and params; left alone,
                            the link jobs would see changed inputs and params
                            and rerun, and everything downstream with them;
  the manifest              uid_samples, and former_uids (new UID -> the old
                            ones), written by the caller.

Each step can be repeated: a folder already renamed, a link or record already
rewritten is left as it is, and the caller writes the new prefix into the
manifest last, so a run stopped part-way finishes the rename next time.
Only a UID as a whole word is replaced (an old UID is the start of the new one
when the prefix grows). Stdlib only.
"""

import base64
import json
import os
import re

TREE = "sample_cache"
SKIP_DIRS = {".tmp", ".snakemake"}


class RenameError(Exception):
    """The rename cannot be done safely; nothing further was changed."""


def rename_plan(samples, old_prefix, new_prefix, letter="s"):
    """{old UID: new UID} for every sample entry (Sample_ID -> {"digest"}),
    from the full digests. An old UID shared by two digests is an error: the
    folder could belong to either."""
    plan, owners = {}, {}
    for sid, entry in sorted(samples.items()):
        digest = entry.get("digest")
        if not digest:
            continue
        old, new = letter + digest[:old_prefix], letter + digest[:new_prefix]
        if old == new:
            continue
        if old in plan and plan[old] != new:
            raise RenameError(
                f"UID {old} is shared by samples with different inputs "
                f"({owners[old]}, {sid}); its folder cannot be renamed for both.")
        plan[old] = new
        owners.setdefault(old, sid)
    return plan


def substitute(text, plan):
    """text with every old UID of plan, as a whole word, by its new one."""
    if not plan:
        return text
    pattern = re.compile(
        r"(?<![0-9a-z])(" + "|".join(re.escape(u) for u in
                                     sorted(plan, key=len, reverse=True))
        + r")(?![0-9a-z])")
    return pattern.sub(lambda m: plan[m.group(1)], text)


# Command-line flags of Snakemake runs that execute no job: registration then
# renames nothing, since such runs (epicc validate) run beside live ones. A
# dry-run set in a profile is not seen here (profiles are read after parsing).
NO_EXEC_FLAGS = {
    "--dry-run", "--dryrun", "--just-print", "--dag", "--rulegraph", "--filegraph",
    "--d3dag", "--summary", "--detailed-summary", "--list-rules", "--list",
    "--list-target-rules", "--lt", "--list-changes", "--lc", "--li", "--lp",
    "--list-input-changes", "--list-params-changes", "--list-code-changes",
    "--list-version-changes", "--list-untracked", "--lu", "--lint",
    "--generate-unit-tests", "--containerize", "--export-cwl", "--archive",
    "--cleanup-metadata", "--cm", "--cleanup-shadow", "--print-compilation",
    "--conda-create-envs-only", "--delete-all-output", "--delete-temp-output",
    "--report"}
NO_EXEC_SHORT = "nSDl"     # -n, -S, -D, -l, alone or joined (-np)


def no_exec(argv):
    """True when a Snakemake command line (argv without the program) runs no
    job: one of NO_EXEC_FLAGS (with or without =value), or a group of short
    flags holding one of NO_EXEC_SHORT."""
    for a in argv:
        if a.split("=", 1)[0] in NO_EXEC_FLAGS:
            return True
        if re.fullmatch(r"-[A-Za-z]+", a) and set(a[1:]) & set(NO_EXEC_SHORT):
            return True
    return False


def run_locked(workdir):
    """True when a Snakemake run in workdir holds a lock (another run, or
    one that was killed: neither can be told apart from a lock file)."""
    locks = os.path.join(workdir, ".snakemake", "locks")
    try:
        return any(os.scandir(locks))
    except OSError:
        return False


def rename_folders(output_dir, plan):
    """Rename sample_cache/<old> to <new>. Returns the (old, new) pairs
    renamed."""
    root = os.path.join(output_dir, TREE)
    clashes = [(o, n) for o, n in sorted(plan.items())
               if os.path.lexists(os.path.join(root, o))
               and os.path.lexists(os.path.join(root, n))]
    if clashes:
        raise RenameError(
            "Both the old and the new folder exist, so neither can be renamed:\n"
            + "\n".join(f"  {os.path.join(root, o)} and {n}" for o, n in clashes))
    renamed = []
    for old, new in sorted(plan.items()):
        src = os.path.join(root, old)
        if os.path.lexists(src):
            os.rename(src, os.path.join(root, new))
            renamed.append((old, new))
    return renamed


def relink(output_dir, plan):
    """Point every symlink under output_dir that names an old UID at the
    new one, keeping the link's own times. Returns the links rewritten."""
    if not plan:
        return []
    done = []
    for root, dirs, files in os.walk(output_dir):
        if root == output_dir:
            dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for name in dirs + files:
            path = os.path.join(root, name)
            if not os.path.islink(path):
                continue
            target = os.readlink(path)
            new = substitute(target, plan)
            if new == target:
                continue
            repoint(path, new)
            done.append(path)
    return done


def repoint(path, target):
    """Point the symlink path at target, keeping the link's own times (which
    Snakemake reads for a link output, so nothing downstream reruns)."""
    st = os.lstat(path)
    tmp = f"{path}.epicc-relink.{os.getpid()}"
    os.symlink(target, tmp)
    os.replace(tmp, path)
    try:
        os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns), follow_symlinks=False)
    except (NotImplementedError, OSError):
        pass


# --- Snakemake's job records ----------------------------------------------------
# FilePersistence files a record under the urlsafe base64 of its output path,
# split into chunks of PC_NAME_MAX - 1 characters, every chunk but the last a
# directory with a leading "@" (snakemake/persistence/file.py, _record_path).

def _record_key(subject, path):
    parts = os.path.relpath(path, subject).split(os.sep)
    b64 = "".join(p[1:] if p.startswith("@") else p for p in parts)
    try:
        return base64.urlsafe_b64decode(b64.encode()).decode()
    except (ValueError, UnicodeDecodeError):
        return None


def _record_path(subject, key):
    max_len = os.pathconf(subject, "PC_NAME_MAX") if os.name == "posix" else 255
    if max_len == 0:
        max_len = 255
    b64 = base64.urlsafe_b64encode(key.encode()).decode()
    chunks = [b64[i:i + max_len - 1] for i in range(0, len(b64), max_len - 1)]
    chunks = ["@" + c for c in chunks[:-1]] + [chunks[-1]]
    return os.path.join(subject, *chunks)


def _prune_empty(path, stop):
    d = os.path.dirname(path)
    while d != stop and d.startswith(stop):
        try:
            os.rmdir(d)
        except OSError:
            return
        d = os.path.dirname(d)


def _under(key, workdir, output_dir):
    """Whether a record's key (an output path, relative to workdir or
    absolute) lies in output_dir."""
    path = os.path.abspath(os.path.join(workdir, key))
    root = os.path.abspath(os.path.join(workdir, output_dir))
    return path == root or path.startswith(root + os.sep)


def rewrite_records(workdir, plan, output_dir):
    """Rename and rewrite Snakemake's records (metadata/ and incomplete/ in
    workdir/.snakemake) of jobs whose output lies in output_dir and that name
    an old UID. Returns (count, notes).

    Only output_dir's records: several output directories may share one
    working directory (epicc runs every project from the repo), and one input
    has one UID in each of them; another project's records name its own,
    unrenamed folders."""
    base = os.path.join(workdir, ".snakemake")
    notes = []
    if os.path.exists(os.path.join(base, "metadata.db")):
        notes.append(f"{base}/metadata.db (Snakemake's database backend) was not "
                     "rewritten: the jobs linking renamed folders run once more.")
    count = 0
    if not plan:
        return count, notes
    for sub in ("metadata", "incomplete"):
        subject = os.path.join(base, sub)
        if not os.path.isdir(subject):
            continue
        for root, _, files in os.walk(subject):
            for f in files:
                path = os.path.join(root, f)
                key = _record_key(subject, path)
                if key is None or not _under(key, workdir, output_dir):
                    continue
                new_key = substitute(key, plan)
                with open(path) as fh:
                    text = fh.read()
                new_text = substitute(text, plan)
                if new_key == key and new_text == text:
                    continue
                try:
                    json.loads(new_text or "{}")
                except ValueError:
                    continue                  # a record being written: leave it
                dest = _record_path(subject, new_key)
                os.makedirs(os.path.dirname(dest), exist_ok=True)
                tmp = f"{dest}.epicc-rename.{os.getpid()}"
                with open(tmp, "w") as fh:
                    fh.write(new_text)
                os.chmod(tmp, os.stat(path).st_mode & 0o7777)
                os.replace(tmp, dest)
                if dest != path:
                    os.remove(path)
                    _prune_empty(path, subject)
                count += 1
    return count, notes


def pending(output_dir, plan):
    """The old folders of plan still in the tree."""
    root = os.path.join(output_dir, TREE)
    return sorted(o for o in plan if os.path.lexists(os.path.join(root, o)))


def rename_uids(output_dir, plan, workdir, others=()):
    """Rename the UID tree's folders, the links into it and Snakemake's
    records in workdir and the other working directories that have run on
    output_dir (others). Raises RenameError (changing nothing) while a run
    holds a lock in any of them and the tree exists, or when an old and a new
    folder both exist. Returns notes."""
    if not plan:
        return []
    root = os.path.join(output_dir, TREE)
    workdirs = list(dict.fromkeys([workdir, *others]))
    # Checked whenever there is a tree, not only while an old folder is left:
    # a rename stopped after its folders still has links and records to do.
    locked = [w for w in workdirs if run_locked(w)] if os.path.isdir(root) else []
    if locked:
        raise RenameError(
            f"uid_prefix_length changed, which renames the folders of {root}, the "
            f"links into them and Snakemake's records, but a Snakemake run holds a "
            f"lock in {', '.join(locked)}. Let it finish (or, if it was killed, run "
            "epicc unlock there), then start again.")
    renamed = rename_folders(output_dir, plan)
    links = relink(output_dir, plan)
    records, notes = 0, []
    for w in workdirs:     # output_dir is relative to this process, not to w
        n, more = rewrite_records(w, plan, os.path.abspath(output_dir))
        records += n
        notes += more
    out = []
    if renamed or links or records:
        out.append(f"uid_prefix_length changed: renamed {len(renamed)} folder(s) in "
                   f"{root}, {len(links)} link(s) and {records} Snakemake record(s).")
    return out + notes
