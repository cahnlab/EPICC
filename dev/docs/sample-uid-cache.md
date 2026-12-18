# Per-sample caching via derived sample UIDs

**Status:** step 2 of §10 (registration, manifest, UIDs) implemented in
`workflow/scripts/sample_registry.py`. Step 3 is implemented for ChIP, CUT&RUN,
CUT&Tag and ATAC (`workflow/rules/sample_tree.smk`, `workflow/scripts/sample_cache.py`),
then RNA, bisulfite mC, dmC and sRNA, one at a time, and then every
replicate's bigwig tracks (`workflow/rules/sample_tracks.smk`). Tier-2 content hashing is not
implemented. All design choices are settled (reviewed in #69); §11 records the three
that were open and how they were decided. §13 and §14 list where the implementation
departs from or adds to this text.
**Depends on:** the Genome/name split (#61, merged; closed #39)

**Decisions taken:**

- The UID tree is scoped to `output_dir`; no shared cache this round (§2).
- SRA is keyed on the accession, not on ENA's free MD5 (§4.2).
- mtime is a re-verification trigger, not a key component (§4.2).
- Per-sample paths carry parameter digests alongside the UID (§5).
- Registration is implicit at Snakefile parse time (§7).
- The transition layer is a relative-symlink farm (§8).
- Tier-2 content hashing runs by default, with a documented opt-out (§11.1).
- A short-prefix UID collision is a hard error (§11.2).
- Nothing is evicted automatically; deletion is manual and documented (§11.3).

## 1. Problem

`Sample_ID` is a sample's identity throughout the pipeline, and it conflates four
different kinds of thing:

| Concern | Nature | Example |
|---|---|---|
| Genome | analysis parameter | `ColCEN` |
| Levels | mutable user metadata | `genotype:WT,tissue:root` |
| Read_layout | inherent library property | `PE` |
| Replicate_ID | inherent, but free text | `rep1` |

Only the sequencing data is invariant. Because outputs are keyed on names derived
from the mutable members of that list, changing the analytical design — adding a
factor, renaming a level, regrouping samples — invalidates per-sample work whose
inputs did not change.

That work dominates. On the hg38 chr21 integration case (33 samples, 428 jobs,
2 h wall), downloads alone account for 3 h 1 m of CPU — 151 % of wall time — and
the single longest job in the run is a 1 h 27 m bismark alignment. The test data
is a chromosome subset; on real libraries the per-sample share grows.

## 2. Goal and non-goals

**Goal.** Per-sample outputs survive any change to Factors, Levels, or analysis
grouping — none of those describe the sample or how it was processed.

Genome selection is deliberately not in that list, because the two halves of the
per-sample phase answer to it differently, along the same seam #61 established:

- **Download, trim and QC are genome-independent** and survive a genome change
  completely. One download and one trim serve every reference the sample is
  mapped to.
- **Alignment is per-genome by definition** and must *not* survive one. Changing
  the reference has to produce a new alignment — that is why `<genome>` is a path
  component and the reference identity is inside `align-digest` (§5.2).

What the cache buys for genomes is therefore additive rather than invariant:
adding a reference to a sample costs exactly one new alignment, with no
re-download and no re-trim, and leaves the alignments to every other reference
untouched.

**Non-goals this round:**

- A lab-shared or cross-project cache. **The UID tree is scoped to `output_dir`.**
  The path is configurable so a shared cache becomes a config change rather than a
  redesign.
- Content-verified identity as the cache *key* (see §4.2).
- Caching of analysis-phase outputs.

## 3. Why not Snakemake's `--cache`

Evaluated against Snakemake 9.21, empirically as well as from source.

Its key is a SHA-256 chain over the raw shell command template, all `params:`
values, full-content SHA-256 of every input not produced by another job, the conda
environment, and recursively the hashes of upstream jobs. Outputs are *moved* into
`$SNAKEMAKE_OUTPUT_CACHE/<sha256><ext>` and replaced with an absolute symlink.

It gets the core idea right — with no sample-identifying params, renaming a sample
is a cache hit and changing input bytes is a miss. Five things rule it out:

1. **Params poison the key.** 53 of 122 rules pass a sample name through `params:`.
   Verified: identical reads, `sample_name` in params, renamed sample → a second
   cache entry. The rename is precisely the case the refactor exists to serve.
2. **The chain bottoms out at a string.** `get_fastq_pe` declares no file input at
   all; the source is `params.seq_id` / `params.fastq_path`. Every provenance chain
   is rooted in an accession or path string, not content.
3. **Silent staleness.** Verified: with the source as a param, editing the source
   file's contents still served the old cached output, with no warning. EPICC's
   local-FASTQ path has exactly this shape.
4. **`temp()` is silently defeated.** Verified: a `temp()` output is cleaned from
   `results/` but retained permanently in the cache. We `temp()` raw FASTQs because
   they are the largest files in the pipeline.
5. **No management surface.** A flat `<sha256>.ext` directory: no per-sample
   navigability, no manifest, no prune command, and entries written `0666` by
   design, since the cache is meant to be shared.

**Verdict:** `--cache` caches on *how a file was made*, rooted at an accession
string. We need caching on *what the data is*, rooted at content. Those coincide
only when the source is a local file declared as a rule input and no param carries
a sample name — neither holds here.

Its key composition is still a good model, and its multi-output constraint
(`multiext()` or all-named outputs) is a useful precedent.

## 4. Sample identity

### 4.1 Probes

Identity is established **before DAG construction** from cheap, protocol-specific
metadata. No source is downloaded to compute its UID.

| Source | Probe | Strength |
|---|---|---|
| SRA accession | ENA `filereport` API → `fastq_md5`, `fastq_bytes`, `read_count` | true content MD5, no download |
| Public S3 | HEAD → ETag (content MD5, or `md5-of-md5s-N` for multipart), `x-amz-version-id` | content-derived |
| Generic HTTPS | HEAD → `Content-Length`, `Last-Modified`, `ETag` | size + mtime proxy |
| Local file | `stat` → realpath, size, mtime | size + mtime proxy |

Verified against real inputs from our own test sheets. `SRR20678305` returns both
mates' MD5s and byte counts in a single GET. ENA and `transfer.lemna.org` return
Apache-style `inode-size-mtime` ETags — **not** content hashes, so generic-HTTP
ETags must be treated as opaque tokens. Public S3 ETags are genuine MD5s.

Servers that omit `Content-Length` (chunked encoding) or reject HEAD (405) need a
`Range: bytes=0-0` GET fallback, which returns `Content-Range: bytes 0-0/TOTAL`.

### 4.2 What is keyed, and what is only recorded

The UID is derived from the probe. Everything else the probe returns is recorded
in the manifest for verification and drift detection, not for keying.

**SRA is keyed on the accession, not the MD5.** This is deliberate and
counterintuitive, since the MD5 is free. `get_fastq_pe` tries ENA first and falls
back to `fasterq-dump`, and the two routes produce **different bytes for the same
accession** — `fasterq-dump` reconstructs from SRA-normalised format and read names
differ. Keying on `fastq_md5` would flip the UID exactly when a download was
hardest. Key on the accession; record the MD5, byte count, and *the route actually
taken*. Accessions are stable in practice, and the recorded MD5 lets registration
detect the rare case where they are not.

**mtime is a re-verification trigger, not a key component.** Keying on
`path + size + mtime` trades silent staleness for spurious invalidation — copying a
project between filesystems, or an `rsync` that does not preserve times, would
orphan the entire cache. Instead: key on `realpath + size`; if mtime has moved
since registration, hash the file once and compare against the recorded content
hash. Match → keep the UID, update the recorded mtime. Mismatch → new UID. A hash
is paid only when something genuinely looks different, and neither failure mode
survives. The same rule applies to `Last-Modified` on HTTP sources.

**Tier-2 content hash.** After a file lands, compute a BLAKE3 digest once and
record it. The data was just written, so the page cache is warm and the cost is
negligible against download plus alignment. This buys a real fingerprint for
provenance, an integrity check for cached artefacts, and the ability to detect two
UIDs holding identical data. This runs by default; see §11.1 for the opt-out.

### 4.3 Canonicalisation

- **PE pairs:** order-dependent. R1/R2 is semantic.
- **`+`-merged components:** order-**in**dependent. Probe each component, sort the
  digests, then combine — the same data listed in a different order must give the
  same UID.
- **Local paths:** `realpath`, absolute. A relative path would make the UID depend
  on the working directory.
- **Missing local file:** hard-fail at registration. Earlier and clearer than
  today's failure.
- **Probe method is recorded per file**, so a future stronger probe can be
  introduced without silently reinterpreting existing manifest entries.

### 4.4 UID form

The digest in lowercase Crockford base32 (`0-9a-z` without `i l o u`), truncated
to 8 characters = 40 bits, after a fixed `s`: `s7k2m9qhx`. At 10 000 samples the
collision probability is ~5 × 10⁻⁵.

The alphabet is chosen for use as a directory name. One case only, because two
UIDs differing in case would be one directory on a case-insensitive filesystem
(macOS by default, many SMB shares). No `-` or `_`, so a UID never starts like an
option to `rm` or `ls`. The leading letter means a UID is never all digits or
`1e004732`, which pandas, YAML and R would read as a number, and never needs R's
`X` prefix as a column name; it also leaves room for other kinds of ID later
(`g` for a genome, say). Crockford's alphabet drops the letters misread as digits. The full digest is always stored in
the manifest. A short-prefix collision is a hard error; see §11.2 for the remedy.

## 5. Identity is not the cache key

The UID identifies a *sample*. Per-sample outputs also depend on the *computation*,
so paths need both:

```
<output_dir>/sample_cache/<UID>/<trim-digest>/trim__R1.fastq.gz
<output_dir>/sample_cache/<UID>/<trim-digest>/<genome>/<align-digest>/final.bam
```

Keyed on UID alone, changing `adapter1` or `quality_threshold` would silently reuse
stale trimmed reads, and switching `chip_aligner` would reuse the wrong BAM.

This is the mirror image of what poisons `--cache`: Snakemake hashes *all* params
including the sample name, so nothing survives a rename. We hash params too — but
scoped to those that genuinely affect the step, with sample identity factored out
entirely. **Separating identity from computation, and hashing each explicitly, is
the central principle of this design.**

### 5.1 Membership rule

A parameter belongs in a digest **iff changing it changes the bytes of that step's
output.** Sample names, log and banner text, thread counts, and resource requests do
not qualify — they are exactly what Snakemake's `--cache` gets wrong by hashing
`params:` wholesale.

Per-env config lookups resolve to a *value* before hashing: what enters the digest is
`adapter1=AGATCGGAAGAGC`, not `config['adapter1'][env]`. Two samples in different
envs that resolve to identical trimming settings therefore share a digest, which is
the desired behaviour.

### 5.2 Digest membership

**trim-digest**

- `adapter1`, `adapter2`
- `quality_threshold`
- `min_read_length`
- `trim_front`
- `trimmed_fastqs` — it changes what "raw" means, so it changes the output bytes
- `Read_layout` (SE/PE) — selects a different rule and a different fastp invocation

**align-digest**

- the aligner (`chip_aligner` / `atac_aligner`, or STAR / bismark / ShortStack by env)
- the mapping strategy (`chip_mapping_strategy` / `atac_mapping_strategy`), including
  the documented override that forces bowtie2 for `repeat` / `repeatall`
- the reference identity

The reference is probed with **the same machinery as read sources** (§4.1) — genome
config fields already accept URLs, so `fasta_file` and the index-build inputs go
through the same protocol-specific probes. A reference swapped in place under an
unchanged path is then caught by the same mtime re-verification rule.

`<genome>` stays a *separate* path component rather than being folded into the
digest, so the tree remains navigable by reference name — the readability property
#61 established.

### 5.3 Form and reversibility

Digests use the same construction as the UID: sorted `key=value` pairs, SHA-256,
lowercase Crockford base32, truncated to 8 characters, with the full digest recorded.

**Every digest is recorded in the manifest along with the parameter set that produced
it.** Without that reverse lookup an 8-character directory name is undebuggable, and
"why did this re-run?" — the question this design will be asked most often — becomes
unanswerable. Registration should be able to print the diff between two digests.

## 6. The manifest

Lives at `<output_dir>/.epicc/manifest.json` — under `output_dir`, never under
`repo_folder`, which may be read-only for conda installs where the repo sits at
`$PREFIX/share/epicc/`.

Per entry: UID (short and full), the declared source string, probe method, probe
results (sizes, ETags, MD5s, mtimes, resolved URLs), the download route taken, and
the tier-2 content hash once known.

Written atomically (temp file + `os.replace`), since parse-time registration runs
before Snakemake takes its directory lock. Schema-versioned.

> The one prior parse-time write into `REPO_FOLDER/config/` —
> `analysis_samplefile_<name>.tsv` — has been removed rather than relocated: nothing
> ever read it back. So the manifest will be the only state registration writes.

## 7. Registration

**Implicit, at Snakefile parse time.** Top-level code runs to completion before any
rule is defined or the DAG is built, and it covers raw `snakemake ...` invocations,
which we have committed to keeping functional. There is precedent: the top level
already reads and validates the sheet and writes a TSV as a parse-time side effect.

**Registration cannot be a rule.** `ncbi_taxid` looks like a counterexample — it is
auto-computed over the network — but it is a rule producing a JSON, which works only
because no other rule's *output path* depends on it. A UID determines paths, so it
must exist before rules are declared. A checkpoint would work and would make the
entire downstream tree checkpoint-dependent.

**The constraint that shapes this: every cluster job re-parses the whole Snakefile.**
The SLURM executor spawns `python -m snakemake --snakefile <SF> ... --mode remote
--target-jobs ...` per job. Naive parse-time registration would mean N network probes
times every job in the run. Therefore:

1. **Manifest-first and incremental.** Probe only sources that are absent from the
   manifest or whose declared source string changed. Steady state is one JSON read,
   so dry-runs and re-runs cost nothing.
2. **Read-only under `--mode remote`** (detectable in `sys.argv`). Remote jobs
   require the manifest, never probe, never write — which also removes any write race
   between concurrent jobs.
3. **Atomic write** on the head node.

**Invocation paths:**

- `--unlock` skips registration entirely — extend the existing `UNLOCKING` guard.
- `epicc validate` registers. Catching an unreachable URL before a six-hour run is
  worth the network round-trip; provide a flag to skip.

**`epicc register` remains available** as an explicit pre-flight — not a required
step. This mirrors `epicc validate --build-envs`, which exists because conda env
creation fails inside SLURM allocations at some sites. Same class of problem:
network reachability can differ between login and compute nodes, and some sites
firewall outbound HTTP from compute nodes.

**Failure-mode change to accept.** A network hiccup becomes a startup failure rather
than a job failure; `get_fastq_pe` currently carries `retries: 3`. The incremental
rule contains this — only genuinely new samples touch the network, and those cannot
proceed anyway. Add per-probe timeouts and retries, and an offline mode that requires
an existing manifest.

## 8. Layout and the transition layer

The per-sample phase writes into the UID tree. A transition rule maps those onto the
semantic names used today, so `results/<env>/` keeps its current readable structure.

**The links are relative.** Since the UID tree lives under `output_dir` (§2) and the
semantic names live under `output_dir` too, every link is expressible as a relative
path within one directory tree — so the whole results directory relocates, gets
copied to another filesystem, or moves between a scratch and an archive mount without
breaking. Absolute links would be simpler to generate and would forfeit that; this is
also the one thing Snakemake's `--cache` gets wrong here, since its cache lives at an
arbitrary `$SNAKEMAKE_OUTPUT_CACHE` outside the results tree and its links are
therefore absolute by necessity.

The alternative — downstream rules reading the UID tree directly, with semantic names
reserved for final user-facing outputs — was considered and rejected: it trades a
readable `results/` for fewer links, and readable intermediates are worth more than
the links cost.

Consequences to handle:

- `tar` / `rsync` need `-L` / `--copy-links`, or dangling links get archived. This
  belongs in the docs, and in whatever we say about moving completed runs.
- Snakemake resolves symlink mtimes to the target; combined with `temp()`, reclaiming
  a target leaves a dangling link that still looks present to a casual `ls`.
- Deleting the UID tree guts `results/`. **The UID tree is the real data** — this
  needs a prominent documented warning, and `epicc clean` must not offer to remove it
  as though it were scratch.

## 9. Retention

Retention stays a policy knob; nothing is retained unconditionally. The current
ladder already does the right thing — raw FASTQs are `temp()`, trimmed FASTQs are
`temp()` unless `keep_trimmed_fastqs`, BAMs are kept. So the cache naturally holds
BAMs plus QC and stats, and a re-download happens only when a re-trim is genuinely
needed. This is the outcome `--cache` cannot offer, since caching a rule there
retains its output permanently regardless of `temp()`.

## 10. Sequencing

1. **Genome as a post-alignment path token** — done, #61.
2. **Registration pass, manifest, UIDs — no path changes.** Establish and validate
   identity while everything still writes where it writes today. Independently
   shippable and independently revertible.
3. **Move per-sample processing into the UID tree**, add the transition layer.

§11.1 and §11.2 govern step 2; §11.3 governs step 3.

## 11. Decided choices

These three were the open questions at review. Each is recorded with the options and
the trade-off that produced the decision, so the reasoning survives the decision.

### 11.1 Is tier-2 content hashing on by default, or opt-in?

**Decided: on by default, with a documented opt-out flag.**

After a file lands, we can compute a BLAKE3 digest once and record it (§4.2). The
question is whether that happens automatically.

- **On by default.** Every cached artefact gets a real fingerprint. Enables
  `epicc cache verify`, makes the mtime re-verification rule (§4.2) usable — that
  rule *needs* a recorded content hash to compare against, so without tier-2 the
  trigger degrades to "assume changed" — and lets registration detect two UIDs
  holding identical data. Costs one pass over data just written, with a warm page
  cache; negligible against download plus alignment, but not free for a 50 GB WGBS
  pair on a busy shared filesystem.
- **Opt-in.** Zero added I/O by default. The mtime trigger has nothing to compare
  against, so a moved mtime must either be ignored (silent staleness returns) or
  force a new UID (spurious invalidation returns) — reintroducing exactly the
  failure modes §4.2 was designed to eliminate.

The mtime rule is load-bearing and does not work without a recorded hash to compare
against, so opt-in would quietly reintroduce the failure modes §4.2 exists to
eliminate. The opt-out is for sites where the filesystem is the bottleneck. Note the
cost is bulk sequential read, not metadata churn — the cheaper of the two on a shared
parallel filesystem.

*As built (§15):* local inputs only, hashed with BLAKE2b, and the hash is the key
rather than a check behind a path key; the opt-out is `hash_local_inputs: false`.

### 11.2 What happens on a short-prefix collision?

**Decided: hard error only.** No automatic migration.

8 characters is 40 bits (§4.4). Collisions are vanishingly unlikely at lab scale but
must not corrupt data if they happen.

- **Hard error only.** Registration fails, names both samples, and documents a knob
  to lengthen the prefix. Simple, obvious, and forces a human decision. Cost: a run
  is blocked until someone intervenes, and lengthening the prefix renames every path
  in the UID tree.
- **Automatic prefix lengthening.** Registration extends the prefix for the colliding
  pair (or globally) and records the new length in the manifest. Never blocks. Cost:
  path length becomes a function of manifest history, so two projects with the same
  samples can have different paths, and the migration has to be implemented and
  tested for something that may never fire.

This matches git's short-SHA behaviour. Automatic migration is real complexity
guarding a ~2 × 10⁻⁷ event, and the failure is loud rather than silent either way.

**What the user does about it.** A hard error is only acceptable if the way out is
obvious, so the error must carry the whole remedy: both `Sample_ID`s, both source
strings, and both *full* digests — which also demonstrates the data really does
differ, rather than this being a duplicate row. Two genuinely identical inputs listed
twice are a different problem, already caught by the existing cross-row duplicate
`Read_files` check.

Recovery is a mechanical rename, not a re-run. Raise `uid_prefix_length` (default 8)
in the options file; because the manifest stores full digests, registration can
compute both the old and new prefix for every entry and rename the existing UID
directories in place. No re-download, no re-alignment, no recomputed hashes. That is
what makes the strict choice cheap: the loud failure costs a config edit and a
directory rename, and the implementation is a rename loop rather than a migration
framework.

*As built (§15):* the loop also rewrites the links into the tree and Snakemake's
own job records, without which the jobs linking the tree would rerun.

### 11.3 How does the UID tree get evicted?

**Decided: nothing is evicted automatically.** Manual deletion, documented.

The tree grows monotonically. Nothing in this design removes anything, and the whole
point is that artefacts outlive the analysis that produced them.

- **No eviction.** Simplest. The tree is the durable record; users manage disk
  themselves. Cost: unbounded growth on shared storage, and no way to answer "what is
  safe to delete?"
- **UID-aware `epicc clean`.** A mode that reports what is in the tree and removes
  entries no longer referenced by the current sample sheet. `epicc clean --tmp` now
  gives us a precedent for the shape: two independent safety gates, refuse when
  liveness is unknowable rather than assuming dead, and report what was skipped and
  why. Cost: "unreferenced" is a dangerous predicate — a user switching sheets between
  projects in one `output_dir` would see their cache deleted, which is exactly the
  work this design exists to preserve.
- **Age-based reclamation.** Remove entries untouched for N days regardless of
  references. Predictable, but silently deletes the artefacts of a long-running
  project between analysis rounds — again the case the design targets.

Every automatic rule considered deletes exactly the work this design exists to
preserve, so the tree keeps all records. What ships alongside it is reporting only:
an `epicc cache status` giving total size and a per-UID breakdown, so a user deleting
by hand can see what they are removing and what it cost to produce. The docs must
also carry the §8 warning that the UID tree is the real data and `results/` is
symlinks into it.

Revisit once there is real usage data on how large the tree gets. Deleting cached
work is far worse than keeping too much of it, and a reporting-only mode costs almost
nothing to ship.

## 12. Risks

- **Startup-time network dependency** (§7) — mitigated by incrementality, but it is a
  genuine change in failure character.
- **Silent staleness on weak probes.** Generic HTTP inputs are keyed on a size
  proxy, and so are local files under `hash_local_inputs: false`. Hashed local
  files are rehashed when their path, size or mtime moves (§15); a same-size
  in-place edit with a preserved mtime is still not caught.
- **ENA/`fasterq-dump` route divergence** (§4.2) — recorded, not prevented.
- **Scope creep into a shared cache.** Explicitly out of scope; the permission and
  concurrency model that would require is visible in what `--cache` had to do.

## 13. Implementation notes (step 2)

- **Sample_ID is now derived (#91, after this proposal).** It is built from Levels,
  so renaming a level renames the sample, and with it the download and trim
  outputs today. §1's case is therefore the common one, not an edge case.
- **Tier-2 hashing is not in step 2.** Until it landed (§15), a local file whose
  mtime moved at the same size kept its UID and registration printed a note: the
  content check of §4.2 had nothing to compare against yet.
- **SRA probe falls back to NCBI.** ENA's filereport returns only a header for a
  run it does not mirror; NCBI `esearch` then confirms the accession exists, so
  only an accession unknown to both stops registration. The key is the
  accession either way.
- **UID form changed from base64 (§4.4).** URL-safe base64 could start a UID
  with `-` and mixed cases; base32 costs 8 bits at 8 characters, which the
  collision check covers. `uid_prefix_length` counts the characters after the
  `s` (6–52).
- **Layout is cross-checked, not enforced.** ENA's `library_layout` disagreeing
  with `Read_layout` is a note: submitter metadata can be wrong where the data is
  right, and the download rules already check the real files.
- **Probes are cached by location.** Remote inputs are keyed in the manifest by
  their declared string (local files by real path), so a renamed sample, or a new
  sheet reusing inputs, makes no network request. Sample entries are keyed by
  Sample_ID and never removed (§11.3).
- **Writes are locked and conditional.** The manifest is re-read under an
  `fcntl` lock before the atomic replace, so two runs sharing an `output_dir`
  merge rather than clobber, and nothing is written when nothing changed.
- **`epicc register`** runs the same code without snakemake (`--offline` checks
  only). `run`, `validate` and `output` take `--registration on|offline|off`.

## 14. Implementation notes (step 3, ChIP, ATAC and RNA)

- **Staged by env.** Step 3 moves one env at a time, starting with ChIP (which
  covers CUT&RUN and CUT&Tag) and ATAC, which share their mapping rules. A
  download-and-trim-only stage was rejected: raw and trimmed reads are `temp()`
  by default, so after a rename the alignment, still named by Sample_ID, would
  rerun and need the deleted reads again. Nothing survives a rename until the
  alignment is in the tree too. The envs not yet moved download and trim by name
  as before (`LEGACY_READ_ENVS`), through the same scripts
  (`workflow/scripts/fetch_reads.sh`, `trim_reads.sh`).
- **Layout.** `<UID>/raw__R1.fastq.gz` holds the download (no digest: it depends
  only on the input) and `<UID>/qc/` the raw-read FastQC. `<UID>/<t…>/` holds the
  trimmed reads, `trim_pe.json` / `.html` and FastQC; `<UID>/<t…>/<genome>/<a…>/`
  holds `final.bam`, its index, `align.txt` (aligner stderr), `markdup.txt` and
  `flagstat.txt`. Each step keeps its log in a `logs/` directory beside it.
  Digests start with `t` (trim) or `a` (align), as UIDs start with `s`.
- **RNA-seq and RAMPAGE** (second stage) share the download and trimming rules.
  `<UID>/<t…>/<genome>/<r…>/` holds STAR's `final.bam` and index, `counts.tab`
  (featureCounts on `final.bam`, `count_rna`, so duplicate marking reaches the
  counts), `align.txt` (`Log.final.out`) and `flagstat.txt`, the rest from
  one job (`align_rna`). The `r` letter keeps the two align rules from
  matching each other's directories, which share one path shape. The STAR
  digest holds the alignment options per layout, the genome's FASTA, GFF, GTF
  and `star_index` strings (the index is built with the annotation, which also
  sets the counts), RAMPAGE's mate swap and the deduplication choice. RAMPAGE SE
  and RNA-seq SE of the same reads therefore share an alignment. The results
  side links `final__…bam(.bai)` (`dispatch_rna_alignment`), `DEG/counts__….tab`
  (`link_rna_counts`, apart from the BAM, so the DEG steps of a renamed sample
  need no BAM), and the STAR and flagstat reports. A replicate's bigwigs moved
  into the cache later (below); merged-replicate tracks stay in `results/`.
  STAR's scratch, unsorted BAM and sort spills go in a `work.*` directory in the
  alignment directory, not `$TMPDIR`, as the old STAR rules kept theirs off a
  node tmpfs; an `EXIT` trap removes it however the job ends. Duplicates are
  marked after sorting, since STAR's `--bamRemoveDuplicatesType` documents a
  sorted, paired-end input (the old rules gave it the unsorted BAM; on
  simulated pairs both found the same duplicates). `rna_deduplicate` is `none`,
  `pe` or `all` (single-end marked only under `all`). STAR marks paired-end
  reads (`UniqueIdenticalNotMulti`; RAMPAGE always, with ENCODE's 15 mate-2
  bases), and `samtools markdup` marks single-end ones, on the uniquely mapped
  reads only. The digest's `dedup` names the
  tool, or is `false`, so digests without deduplication did not change.
- **Bisulfite mC** (third stage: WGBS, WGBS_nd, PBAT, EMseq; dmC later) shares the
  download and trimming rules. Alignment and methylation extraction are two
  cache jobs. `<UID>/<t…>/<genome>/<b…>/` holds Bismark's deduplicated
  `final.bam`, `align.txt`, `dedup.txt` and `nucleotide_stats.txt`
  (`align_bismark`). `<b…>/<x…>/` holds `CX_report.txt.gz`, `splitting.txt`
  and `mbias.txt` (`extract_bismark`). The `b` digest is the `mC_mapping`
  alignment options of the assay; the `x` digest is its extraction options
  without `--buffer_size`, which sets memory, not output; the buffer reaches
  the job as a resource, not a param, since a param change reruns the job. CX reports are
  hours of work and large. `keep_cx_reports` is true by default: the
  rules before the cache always kept them in `mC/methylcall/` (their `temp()`
  sat on an intermediate they then moved), and a kept CX report lets a
  renamed sample rerun nothing. Set false, the results link is temp and the
  cached CX report is released after a successful run like a BAM; a renamed
  sample then re-extracts from the kept BAM but never realigns, which is why
  extraction is a job of its own. The
  results side links `mC/methylcall/….deduplicated.CX_report.txt.gz`
  (`dispatch_mc_alignment`), which merging, bigwigs, DMRs and stats read as
  before, and, under `keep_final_bams`, `mC/mapped/final__…bam`
  (`link_mc_bam`). The CX link alone needs nothing from the alignment, so a
  renamed sample reruns nothing even after its BAM was released; the CX
  link's marker in the alignment directory is what lets `keep_final_bams:
  false` release a BAM that never had a link.
- **dmC** (fourth stage) has no reads to trim. The input is fetched once per
  UID; per genome, a modBAM is claimed or realigned (`<UID>/<genome>/<m…>/`),
  piled up with modkit (`<m…>/<p…>/`) and converted (`<p…>/<c…>/`), and a
  bedMethyl is validated and placed (`<UID>/<genome>/<i…>/`) and converted.
  The route comes from the input's name, and the fetch job checks the
  content, so the checkpoint that read a type marker is gone. The `c` digest
  is `methylation_contexts`, the `p` digest modkit's version and
  `combine_mods`, the `m` digest the mm2plus preset; each holds the genome.
  `keep_dmc_intermediates: false` releases the aligned modBAM after a
  successful run; the pileup stays cached, so changing the contexts reruns
  only the conversion.
- **sRNA** (fifth stage) downloads and trims like the others. NEXTflex
  deduplication has fixed options, so it has no digest: it writes
  `<tdig>/nextflex/` once per trimmed read set, shared by every genome. Per
  genome, structural-RNA depletion (`<tdig>/<genome>/<d…>/`) and ShortStack
  (`<tdig>/<genome>/<k…>/`) each have a digest that names the reads it takes,
  so the directories stay flat while a change upstream still moves them.
  ShortStack names its files and condensed reads after the read file, which is
  linked under the UID; the results side links
  `sRNA/mapped/<mapped_name>/clean__<mapped_name>_condensed.bam`, and the
  joint ShortStack run takes its `Counts.txt` columns from those link names.
  The size stats read length tables written beside each read set.
- **Per-replicate tracks** (sixth stage, every env) are made under the
  directory they read, in a `w` digest of the track settings and the genome
  (`_track_settings`): ChIP's `coverage.bw` (bamCoverage, `chip_tracks.binsize`)
  and ATAC's (Tn5 shift, then bamCoverage with `atac_tracks`) under the
  alignment; RNA's `plus.bw`, `minus.bw`, `unstranded.bw` (STAR's signal, with
  the assay's `rna_tracks`) under the STAR alignment; sRNA's
  `<size>nt__plus.bw` / `__minus.bw` (ShortTracks on the size-filtered condensed
  BAM) under ShortStack; mC's nine context tracks (combined and per strand)
  under the CX report, bisulfite or dmC, the digest holding
  `methylation_contexts`. `link_track` and `link_mc_tracks` link them into
  `results/<env>/tracks/` under the old names. So a renamed sample, or one
  reused in another analysis, needs only links, even after `keep_final_bams:
  false` released its BAM or `keep_cx_reports: false` its CX report: Snakemake
  checks the inputs of a job only when the job has to run, and the track job's
  outputs exist. The env rules still make merged-replicate and fold-change
  tracks (they depend on an analysis or a control), renamed for that
  (`track_merged_*`; a profile entry for an old name stops the run). An
  aligned BAM of the sheet used as it is is imported into the cache
  (`import_bam`, `import_bismark_bam`), so its tracks are made there too
  (`track_copied_chip`, which made them from a results-side copy, is gone).
  The env rules are constrained to the names they make (`MERGED_TRACK_NAME`),
  since with two rules able to make one file Snakemake keeps the losing
  candidate job in the DAG and calls the pair ambiguous, whatever `ruleorder`
  says. Tracks are small and always kept. ATAC's shifted BAM is scratch in the
  track job; per-replicate peak calling still shifts its own in `results/`.
- **Digest contents (§5.2), as built.** Trim: layout, `trimmed_fastqs`, and the
  fastp settings the sample's assay or env resolves to (`adapter1`, `adapter2`
  for PE, `quality_threshold`, `min_read_length`, `trim_front`). Align: the
  effective aligner (chromap falls back to bowtie2 for the repeat strategies),
  the bowtie2 options of the mapping strategy or `chromap_extra_flags`, the MAPQ
  filter, layout, genome and the genome's `fasta_file` string. The reference is
  not probed yet: an index rebuilt from a changed FASTA is newer than the BAM,
  and Snakemake's mtime trigger reruns the alignment.
- **Links only for kept files.** The rule chain inside the tree reads tree paths;
  only files that are kept cross into `results/` as links. A `temp()` file whose
  only consumer was a link job would be deleted before anything read through the
  link. So the tree BAM is never `temp()`. `keep_final_bams: false` makes the
  `final__` links in `results/` temp instead; Snakemake removes only the link,
  and the Snakefile's `onsuccess` deletes the tree BAM behind it
  (`release_cached`), only after a successful run and only where
  `dispatch_final_bam` left its `linked` marker (a link was made: a BAM aligned
  by a run that failed before linking it is kept for the next run), none of the
  run's links to it is left, and no other `final__` link under `results/`
  resolves to it (another analysis in the same output directory, a renamed
  sample's old name). `dispatch_final_bam` is a local rule when it only links.
  Peak disk use is
  higher than when each BAM went as soon as its consumers finished: every BAM
  stays until the run ends. A missing tree BAM does not realign, since the align
  job's other outputs still satisfy the report links. Trimmed reads kept with
  `keep_trimmed_fastqs` stay in the tree, with no link.
- **Links are made by rules, with `ln -sfn` to an `os.path.relpath` target.**
  `ln -r` would be shorter but BSD/macOS `ln` lacks it. Snakemake treats a link
  output like any other file, and a renamed sample's links are new outputs whose
  input (the tree file) is up to date, so only the link jobs and what reads the
  new names run.
- **Cluster jobs read UIDs from the manifest.** Paths now depend on the UID, so
  every process needs it, and a job must get the one the main process planned
  with. Cluster jobs call `register(..., write=False)`, which returns the UIDs
  stored for the sheet's samples without looking at any input: a node may reach
  a local file under another path (realpath differs across bind mounts), or the
  file may have changed since. Only a sample the manifest lacks is worked out,
  offline. Nothing is written.
- **A registered local input may go missing.** Raw inputs are often deleted once
  a run has used them; registration then keeps the record the file was
  registered with and prints a note, in every mode. A missing file that was
  never registered is still an error.
- **`sample_registration: off` now means "no network", not "no UID".** It keys SRA
  runs and local files exactly as `on` does and a URL or S3 object on its string
  alone, so only those inputs get a different UID than under `on`. Inputs the
  manifest already holds keep their records, and the manifest is written as
  under `on` (cluster jobs read the UIDs from it). Records made under `off` are
  marked `declared`, and a later run under `on` probes them.
- **No migration.** An existing results tree is not adopted into the UID tree
  (decided at implementation time to avoid a compatibility layer before the
  bioconda release): its ChIP/ATAC/RNA/bisulfite mC samples realign once.
- **Names in cached text.** fastp reports and BAM `@PG` lines record the command
  line, and therefore the paths, of the run that made them. Tree paths carry no
  sample name, so new outputs name only the UID and digests. The reports a
  reader opens are copied into `results/` with the UID replaced by the
  Sample_ID (`name_report.py`; see design-decisions.md, "Reports from the
  sample cache are copied into results/ with the sample's names in").
- **`epicc cache status`** is the reporting of §11.3: size per UID, the samples
  that have used it, and each digest's settings. Nothing is evicted.

## 15. Implementation notes (tier-2 hashing and the prefix rename)

- **Local inputs are keyed on their content.** A local file's key is
  `local:blake2b:<hex>`, the BLAKE2b-256 of the whole file, in place of its real
  path and size. §4.2 kept the path key and used the hash only to settle a moved
  mtime, giving changed content a new UID; that needs a key that is neither the
  path nor the content once the content changes, so it would depend on the
  manifest's history. Keying on the hash costs no extra read (every file is
  hashed on first sight anyway), and a moved, copied or remounted file keeps its
  UID, which the path key lost (see `design-decisions.md`, "Local inputs are
  keyed on their content").
- **When a file is read.** In the main process only, in every registration mode
  (no network is needed), when the manifest has no record for its real path, or
  its size or mtime (in nanoseconds, so a rewrite within the second of
  registration is seen) differs from the record, or the record is a path key. Up to
  eight files at once; past 1 GB in one batch registration says so first. A moved
  mtime with the same hash updates the record silently; a new hash gives a note
  and the samples reading the file a new UID. Two files with identical bytes are
  one input with one UID, wherever they sit (the download rules read the first
  copy still there, so deleting one breaks no rerun). Registration names the
  files of the sheet that share content, every run, since a FASTQ pasted under
  a second name (or one given as both mates) would otherwise be aligned once
  for two samples without a word; the integration tests' placeholder inputs
  therefore hold their own names. A cluster job neither hashes nor
  looks at a file the manifest holds; one it reaches under another path (a
  different mount) is hashed, and the content key gives the main process's UID.
- **BLAKE2b, not BLAKE3.** The registry is standard library only, for `epicc
  register`, and BLAKE2b is the fastest hash there on nodes without SHA
  extensions (about 750 MB/s against 495 MB/s for SHA-256). Records name the
  algorithm, so another can be added.
- **Opt-out.** `hash_local_inputs: false` (`epicc --no-hash-local-inputs`) keys
  local files on real path and size as in step 2; their UIDs differ from the
  hashed ones, as `sample_registration: off` changes URL UIDs.
- **Remote inputs are not hashed.** Downloads are temp files of cluster jobs, which
  cannot write the manifest, and ENA and `fasterq-dump` give different bytes for
  one run (§4.2), so their hash would be provenance only.
- **The prefix rename** (`workflow/scripts/uid_rename.py`). When the options'
  `uid_prefix_length` differs from the manifest's, `register` works out
  `{old UID: new UID}` from every full digest the manifest has given a UID
  (`sample_digests`: also samples not in the sheet, and the inputs a Sample_ID
  had before it was given others, as when two sheets sharing an output
  directory derive one Sample_ID from different inputs) and, under the
  manifest lock, records the rename it starts (`renaming`: the lengths it
  renames from and to, and the digests it plans from), then:
  1. renames `sample_cache/<old>` to `<new>`;
  2. rewrites every symlink under the output directory whose target names an old
     UID, keeping the link's own times;
  3. renames Snakemake's records of jobs whose output names an old UID
     (`.snakemake/metadata/` and `incomplete/` in the working directory, filed by
     the base64 of the output path) and rewrites the old UID in the inputs,
     params, input checksums and shell command of each record whose output lies
     in this output directory: projects share the working directory (`epicc`
     runs them all from the repo), and one input has one UID in each, so another
     project's records name its own, unrenamed folders;
  4. moves `uid_samples` to the new UIDs, records `former_uids` (new UID to the
     old ones), and writes the new length last, dropping `renaming`.

  Step 3 is what makes the rename free. Snakemake compares a job's recorded input
  paths and params with the current ones, and the link jobs' input and `relpath`
  param name the UID, so after a bare folder rename they, and every job
  downstream, would rerun. A UID is replaced only as a whole word, since the old
  UID is the start of the new one when the length grows. Every step can be
  repeated. A rename stopped part-way (Ctrl-C, a killed job) leaves `renaming`
  in the manifest and the tree under two lengths; the next run plans from both,
  over the digests the stopped rename planned from (the manifest it wrote holds
  that run's samples too, and one that collided under the old length, the
  usual reason for a rename, has no folder there), to the length it asks for,
  so it finishes the rename, undoes it (the old
  length set back) or takes it on to a third, and a dry-run in between changes
  nothing. A shorter length that would give two existing folders one name is
  refused before anything changes. It is refused while
  `.snakemake/locks` holds a lock naming a path in this output directory and the
  tree exists (also when its folders were
  already renamed by a stopped attempt: links and records may be left), or when
  an old and a new folder both exist. Snakemake's lock appears only once the
  DAG is built, so each registering main process also leaves a marker in
  `.epicc/runs/` (`<host>@<pid>`, written under the manifest lock and removed
  when it exits; written again by every registration, so a killed run's
  marker whose PID a new run has gets the new run's time), and a live marker of another process refuses the rename too:
  on this host one whose process is alive (a dead one's is removed), on
  another host one written in the last 6 hours (`PLANNING_SECONDS`: its process
  cannot be looked at, a run past planning holds Snakemake's lock, and a job
  killed by SIGTERM leaves its marker); the message says a marker of a run that
  is gone can be removed. The working directory is not the only one:
  installed `epicc` runs from the caller's directory, so each run that may rename
  records its own in the manifest (`workdirs`), and the lock check and record
  rewrite (step 3) cover all of them, each compared by real path, so a directory
  reached through a mount and through a link to it is one. Before anything is
  renamed, every folder, link and record to change is checked for write access:
  one that can't be changed (another user's records in a shared working
  directory) refuses the rename, naming it and the `workdirs` entry to drop,
  rather than leaving it half done. Folders of no digest the manifest has recorded (made under
  another manifest) keep their names, with a note listing them. Runs that execute nothing (`-n`, `-S`,
  `-D`, `-l`, `--dry-run`, `--dag`, `--summary`, the `--list-*` flags, `--lint`,
  `--conda-create-envs-only`, `--list-conda-envs`, `--conda-cleanup-envs`, …, or
  one of them cut short as argparse takes it (`--dry-r`, taken as no-exec when
  Snakemake's parser can't be reached); `.epicc/bam_inputs.json`, keyed by UID, is
  rekeyed with the folders; `no_exec` in `uid_rename.py`; a dry-run set in
  a profile is not seen) rename nothing, since `epicc validate` runs beside live runs: they plan with the
  current UIDs, keep the manifest's length, and say how many folders the next
  run renames (with the new UIDs, writing nothing, when the current ones
  collide, or a rename was stopped part-way). Setting the old length back renames the tree back, after a stopped rename too. Snakemake's database backend
  (`metadata.db`) is not rewritten: a note says the link jobs run once more.
  Files ShortStack names after the UID, and its condensed read names, keep the
  old UID (`former_uids` names it). The report copies in `results/`
  (`name_report.py`) replace a UID's `former_uids` along with it, read from
  the manifest beside the cache, so a log written before the rename names the
  sample too.
- **Moved inputs.** The fetch rules (`fetch_reads_*`, `fetch_aligned_input`,
  `fetch_dmc_input`) read where their input is from resources, not params (a
  param change would fetch again and rerun the sample). The cache places a local
  input as a link to its real path: a kept `input.*`, and a BAM or bedMethyl
  used as it is (`final.bam` of `import_bam` / `import_bismark_bam`,
  `aligned.bam`, `pileup.bedmethyl.gz`, and `cluster_srna_bam`'s
  `condensed.bam`, a hard link to the import's link, which repointing
  `final.bam` alone leaves dangling). The main process points every such
  link a moved file left dangling at its new place, the link's times kept
  (`repoint_moved`, only links of those names: `PLACED_NAMES`, so a future link
  to, say, a genome file is never pointed at an input), dry-runs included, so that they plan what the run does.
