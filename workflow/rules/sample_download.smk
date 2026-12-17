# The download and trimming scripts the sample cache rules run
# (sample_tree.smk: fetch_reads_*, trim_reads_*). Every env downloads and
# trims in the sample cache, reads taken out of a BAM included; a BAM used
# as it is is imported there too (import_bam, import_bismark_bam).

FETCH_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "fetch_reads.sh")
TRIM_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "trim_reads.sh")
ENA_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "ena_download.sh")
