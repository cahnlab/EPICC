# EPICC Pipeline Benchmarks

Total times of the test-case runs, from their Snakemake logs
(`dev/profile_snakemake_log.py`, see the [developer guide](README.md#profiling-pipeline-runs)):

| Dataset | Date | Run on | Jobs | Total time |
|---------|------|--------|------|------------|
| *A. thaliana* ColCEN, 16 samples (12 ChIP, 4 dmC) | 2026-01-24 | not recorded | 237 | 5 h 1 min |
| Human hg38 chr21, 33 samples (ChIP, RNA-seq, RAMPAGE, sRNA, WGBS, dmC) | 2026-03-12 | SLURM cluster, 16 jobs at once | 428 | 2 h 0 min |
| *S. pombe*, 17 samples (ChIP, RNA-seq, sRNA) | 2026-03-12 | SLURM cluster, 16 jobs at once | 274 | 54 min |
| *S. pombe*, 17 samples (ChIP, RNA-seq, sRNA) | 2026-03-12 | one machine, 56 threads | 274 | 24 min |

## Resource tiers

Memory and runtime tiers of `profiles/default/config.yaml` (threads are set per rule under `set-threads:`):

| Tier | Memory | Runtime | Used by |
|------|--------|---------|---------|
| `low` | 1 GB | 1h | Stats, dispatchers |
| `standard` | 2 GB | 2h | Index checks, links, light processing |
| `light` | 4 GB | 8h | FastQC, fastp, streaming genome checks, JASPAR/TaxId lookups, R steps on count tables but the DEG calls |
| `download` | 4 GB | 12h | Read downloads (ENA, SRA with prefetch and fasterq-dump, reads taken out of a BAM), BAM fetches |
| `intermediate` | 8 GB | 4h | Read counting, sRNA tracks, UpSet plots |
| `heavy` | 16 GB | 8h | Peak calling, merging, STAR index, mC bigwigs |
| `heavier` | 32 GB | 8h | Alignment, coverage tracks |
| `max` | 32 GB | 48h | Bismark, cmscan, modBAM alignment |
| `dmr` | 64 GB | 48h | DMR calling |
| `single` | 32 GB | 8h | One-thread rules whose memory grows with the data: matrix, profile and browser plots, bowtie1 indices, GO, DEG calls |

Two rules take `heavy`'s memory with a 24h runtime: `analyze_all_srna_samples_on_target_file` (the joint ShortStack run) and `find_motifs_in_file`. For the latter, on the ColCEN test sheet's selected ATAC peaks (SLURM cluster, busy nodes, 1 thread, 2026-12-23), meme-chip took about 7.3 h on 34,272 regions (STREME 6.5 h, 44 motifs), and on 32,750 regions it was stopped at 8 h on one node and finished in 6.6 h on another (STREME 5.7 h, 61 motifs). It peaked at 3.6 GB.

Measured peaks behind `download` and `light` (2026-12-21, a WSL2 laptop with 16 CPUs and 31 GB of memory, run locally): on SRR4421756 (paired-end RNA-seq, 74.8 M pairs, 12.2 GB compressed), the fasterq-dump fallback with 8 threads peaked at 789 MB (as on S. pombe runs: its buffers are per thread) over 1 h 14 min, with 63 GB of disk at its peak (uncompressed FASTQs and their compressed copies); the ENA path (curl to disk) stayed under 85 MB; taking the reads out of the same data as an unaligned BAM (`samtools collate` piped into `samtools fastq`, as `fetch_reads.sh` does for a paired BAM) peaked at 964 MB, since collate holds 1/64 of the reads at a time, so the 4 GB tier covers about 600 M reads of an unaligned BAM, fewer of an aligned one, whose records are larger; FastQC took 0.5 GB on its 6.4 GB R1 and fastp 1.35 GB with 4 threads. The other `light` rules peaked at 0.3 GB or less on S. pombe.

Kept out of `light` after measuring at scale (Evan Ernst, PR #190 review): the mC tracks (`track_mc`, `track_merged_mc`) are `heavy`, since `bedGraphToBigWig` grows with the whole track (105 MB for a synthetic track of 50 M covered cytosines, the same on one 100 Mb chromosome as on four of 25 Mb; 240 MB for 50 M sites about 5 bp apart and 931 MB for 200 M, so about 3.3 GB for a whole human CHH track of 0.7 billion sites, more for larger plant genomes). The DEG calls (`call_all_DEGs`, `call_all_differential_srna_clusters`) stay `single`: their heatmap of every DEG builds a distance matrix that grows with the square of the DEG count (`R_call_DEGs.R` on 30,000 genes and 12 libraries: 0.4 GB at 3,082 DEGs, 2.4 GB at 12,005, 5.9 GB at 19,929).
