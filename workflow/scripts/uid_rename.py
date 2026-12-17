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
    "--conda-create-envs-only", "--list-conda-envs", "--conda-cleanup-envs",
    "--conda-cleanup-pkgs", "--delete-all-output", "--delete-temp-output",
    "--report"}
NO_EXEC_SHORT = "nSDl"     # -n, -S, -D, -l, alone or joined (-np)


def no_exec(argv, options=None):
    """True when a Snakemake command line (argv without the program) runs no
    job: one of NO_EXEC_FLAGS (with or without =value), or a group of short
    flags holding one of NO_EXEC_SHORT. argparse also takes a long option
    cut short when only one option starts so (--dry-r): options, a callable
    giving every long option of Snakemake's parser, is asked only for a
    token that starts a no-exec flag without being one."""
    for a in argv:
        if a == "--":
            break                        # targets follow
        flag = a.split("=", 1)[0]
        if flag in NO_EXEC_FLAGS:
            return True
        if re.fullmatch(r"-[A-Za-z]+", a) and set(a[1:]) & set(NO_EXEC_SHORT):
            return True
        if (options and flag.startswith("--") and len(flag) > 2
                and any(f.startswith(flag) for f in NO_EXEC_FLAGS)):
            try:
                known = list(options())
            except Exception:
                # Snakemake's parser out of reach (an API change): a token
                # that starts a no-exec flag is taken as one, the safe side
                # (a dry-run that renamed would be worse than a run that
                # renames next time).
                return True
            if flag not in known:
                hits = [o for o in known if o.startswith(flag)]
                if len(hits) == 1 and hits[0] in NO_EXEC_FLAGS:
                    return True
    return False


def run_locked(workdir, output_dir=None):
    """True when a Snakemake run in workdir holds a lock (another run, or
    one that was killed: neither can be told apart from a lock file). With
    output_dir, only a lock naming a path in output_dir counts: Snakemake's
    lock files list the run's input and output paths, and other projects run
    from the same working directory. A lock file that cannot be read
    counts."""
    locks = os.path.join(workdir, ".snakemake", "locks")
    try:
        entries = list(os.scandir(locks))
    except OSError:
        return False
    if output_dir is None:
        return bool(entries)
    for e in entries:
        try:
            with open(e.path) as fh:
                paths = [line.strip() for line in fh if line.strip()]
        except OSError:
            return True
        if any(_under(p, workdir, output_dir) for p in paths):
            return True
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


def relink(output_dir, plan, dry=False):
    """Point every symlink under output_dir that names an old UID at the
    new one, keeping the link's own times. Returns the links rewritten (with
    dry, the links it would rewrite, changing nothing)."""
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
            if not dry:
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


def repoint_moved(uid_dir, target, depth=3):
    """Point every symlink under uid_dir (to `depth` levels) left dangling
    by a moved input at target, its own times kept (repoint). The cache
    places a local input as a link to its real path (fetch_dmc_input,
    fetch_aligned_input, and DMC_PLACE's copy of that link: prepare_modbam,
    import_bedmethyl, import_bam, import_bismark_bam); the content key keeps
    a moved file's UID, so those links are all it takes. Only dangling links
    to an absolute path outside the sample cache are touched. Returns them."""
    done = []
    root = os.path.realpath(uid_dir)
    cache = os.path.dirname(root)
    for here, dirs, files in os.walk(uid_dir):
        if os.path.relpath(here, uid_dir).count(os.sep) + (here != uid_dir) >= depth:
            dirs[:] = []
        for name in files + dirs:
            path = os.path.join(here, name)
            if not os.path.islink(path) or os.path.exists(path):
                continue
            old = os.readlink(path)
            if not os.path.isabs(old) or old == target or old.startswith(cache + os.sep):
                continue
            repoint(path, target)
            done.append(path)
    return done


# Files under <output_dir>/.epicc keyed by UID, other than the manifest
# (which register rekeys itself): bam_inputs.json, whether a BAM input is
# aligned (aligned_input.py; read again only by the main process, and not at
# all for a remote BAM without the network).
UID_KEYED_FILES = ("bam_inputs.json",)


def rekey_files(output_dir, plan):
    """Rename the UID keys of UID_KEYED_FILES by plan (an entry already
    under its new UID wins). Returns the files rewritten."""
    done = []
    for name in UID_KEYED_FILES:
        path = os.path.join(output_dir, ".epicc", name)
        try:
            with open(path) as fh:
                data = json.load(fh)
        except (OSError, ValueError):
            continue
        if not isinstance(data, dict) or not set(data) & set(plan):
            continue
        new = {}
        for k, v in data.items():
            if k not in plan:
                new[k] = v
        for k, v in data.items():
            if k in plan:
                new.setdefault(plan[k], v)
        tmp = f"{path}.epicc-rename.{os.getpid()}"
        with open(tmp, "w") as fh:
            json.dump(new, fh, indent=1, sort_keys=True)
        os.replace(tmp, path)
        done.append(path)
    return done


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
    absolute) lies in output_dir, however either was reached (a mount and a
    link to it): its directory is resolved, never the file itself, which
    may be a link to an input outside output_dir."""
    full = os.path.join(workdir, key)
    path = os.path.join(os.path.realpath(os.path.dirname(full)), os.path.basename(full))
    root = os.path.realpath(os.path.join(workdir, output_dir))
    return path == root or path.startswith(root + os.sep)


def rewrite_records(workdir, plan, output_dir, dry=False):
    """Rename and rewrite Snakemake's records (metadata/ and incomplete/ in
    workdir/.snakemake) of jobs whose output lies in output_dir and that name
    an old UID. Returns (count, notes); with dry, ([(record, its new path)],
    notes), changing nothing.

    Only output_dir's records: several output directories may share one
    working directory (epicc runs every project from the repo), and one input
    has one UID in each of them; another project's records name its own,
    unrenamed folders."""
    base = os.path.join(workdir, ".snakemake")
    notes = []
    if os.path.exists(os.path.join(base, "metadata.db")):
        notes.append(f"{base}/metadata.db (Snakemake's database backend) was not "
                     "rewritten: the jobs linking renamed folders run once more.")
    count, todo = 0, []
    if not plan:
        return (todo if dry else count), notes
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
                if dry:
                    todo.append((path, dest))
                    continue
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
    return (todo if dry else count), notes


def _writable_dir(path):
    """Whether entries can be made and removed in the directory path, or,
    when it does not exist yet, in the nearest directory above it that does."""
    while not os.path.isdir(path):
        parent = os.path.dirname(path)
        if parent == path:
            return False
        path = parent
    return os.access(path, os.W_OK | os.X_OK)


def unwritable(output_dir, plan, workdirs):
    """What the rename would have to change but cannot: (path, workdir) for
    each directory holding a folder, link or record to rename in which this
    user cannot write (workdir: the working directory of a record, else
    None). Looks only; changes nothing."""
    found = {}
    root = os.path.join(output_dir, TREE)
    if pending(output_dir, plan) and not _writable_dir(root):
        found[root] = None
    epicc = os.path.join(output_dir, ".epicc")
    for name in UID_KEYED_FILES:
        if os.path.exists(os.path.join(epicc, name)) and not _writable_dir(epicc):
            found.setdefault(epicc, None)
    for link in relink(output_dir, plan, dry=True):
        d = os.path.dirname(link)
        if not _writable_dir(d):
            found.setdefault(d, None)
    for w in workdirs:
        try:
            todo = rewrite_records(w, plan, os.path.abspath(output_dir), dry=True)[0]
        except OSError:                  # a record this user cannot read
            found.setdefault(os.path.join(w, ".snakemake"), w)
            continue
        for path, dest in todo:
            for d in {os.path.dirname(path), os.path.dirname(dest)}:
                if not _writable_dir(d):
                    found.setdefault(d, w)
    return sorted(found.items())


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
    # One directory reached by two paths (a mount and a link to it) is one.
    workdirs, seen = [], set()
    for w in [workdir, *others]:
        if os.path.realpath(w) not in seen:
            seen.add(os.path.realpath(w))
            workdirs.append(w)
    # Checked whenever there is a tree, not only while an old folder is left:
    # a rename stopped after its folders still has links and records to do.
    out_abs = os.path.abspath(output_dir)
    locked = ([w for w in workdirs if run_locked(w, out_abs)]
              if os.path.isdir(root) else [])
    if locked:
        raise RenameError(
            f"uid_prefix_length changed, which renames the folders of {root}, the "
            f"links into them and Snakemake's records, but a Snakemake run on "
            f"{output_dir} holds a lock in {', '.join(locked)}. Let it finish (or, if it was killed, run "
            "epicc unlock there), then start again.")
    # Every folder, link and record is checked first: one that cannot be
    # changed after the folders were renamed would leave the tree half done.
    blocked = unwritable(output_dir, plan, workdirs)
    if blocked:
        lines = [f"  {p}" + (f"  (Snakemake records of {w})" if w else "") for p, w in blocked]
        others_ = sorted({w for _, w in blocked if w and w != workdir})
        hint = ("" if not others_ else
                "\nA working directory no longer used can be dropped from \"workdirs\" in "
                f"{os.path.join(output_dir, '.epicc', 'manifest.json')}: "
                + ", ".join(others_) + ".")
        raise RenameError(
            "uid_prefix_length changed, but the rename cannot write in:\n"
            + "\n".join(lines) + "\nNothing was renamed." + hint)
    renamed = rename_folders(output_dir, plan)
    links = relink(output_dir, plan)
    rekey_files(output_dir, plan)
    records, notes = 0, []
    for w in workdirs:     # output_dir is relative to this process, not to w
        n, more = rewrite_records(w, plan, os.path.abspath(output_dir))
        records += n
        notes += more
    out = []
    if renamed or links or records:
        out.append(f"uid_prefix_length changed: renamed {len(renamed)} folder(s) in "
                   f"{root}, {len(links)} link(s) and {records} Snakemake record(s).")
    # Folders of no sample the manifest holds (one whose inputs changed, or
    # that left the sheets, before the rename) have no digest to rename by.
    try:
        left = sorted(d for d in os.listdir(root)
                      if d not in plan.values() and os.path.isdir(os.path.join(root, d)))
    except OSError:
        left = []
    if left:
        shown = ", ".join(left[:10]) + (", ..." if len(left) > 10 else "")
        out.append(f"{len(left)} folder(s) in {root} belong to no sample of the manifest "
                   f"and keep their names: {shown}. `epicc cache status` lists them; "
                   "remove them when no longer wanted.")
    return out + notes
