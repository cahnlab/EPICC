# The download and trimming scripts the sample cache rules run
# (sample_tree.smk: fetch_reads_*, trim_reads_*), and get_available_bam for
# aligned_bams. Every env downloads and trims in the sample cache.

def return_log_sample(data_type, sample_name, step, paired):
    return os.path.join(REPO_FOLDER, RESULTS_DIR,data_type,"logs",f"tmp__{sample_name}__{step}__{paired}.log")

FETCH_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "fetch_reads.sh")
TRIM_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "trim_reads.sh")
ENA_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "ena_download.sh")

def _bam_source(sample_name):
    """(seq_id, path) of an aligned_bams sample's input (read_source)."""
    rows = samples.loc[(samples["sample_name"] == sample_name)
                       | (samples["mapped_name"] == sample_name)]
    if rows.empty:
        raise ValueError(f"copied__{sample_name}.bam: no sample of the sheet is named "
                         f"{sample_name}")
    return read_source(rows.iloc[0])

rule get_available_bam:
    output: 
        bam = temp(f"{RESULTS_DIR}/{{data_type}}/mapped/copied__{{sample_name}}.bam")
    params:
        seq_id = lambda wildcards: _bam_source(wildcards.sample_name)[0],
        bam_path = lambda wildcards: _bam_source(wildcards.sample_name)[1],
        sample_name = lambda wildcards: wildcards.sample_name,
        data_type = lambda wildcards: wildcards.data_type,
        aligned_bams = config['aligned_bams'],
        exist_bam = lambda wildcards: f"{RESULTS_DIR}/{wildcards.data_type}/mapped/final__{wildcards.sample_name}.bam"
    log:
        temp(return_log_sample("{data_type}","{sample_name}", "copy_bam", "either"))
    conda: CONDA_ENV
    shell:
        """
        {{
        if [[ "{params.aligned_bams}" == "True" && -e "{params.exist_bam}" ]]; then
            printf "\nFinal bam file already exists for {params.sample_name}\n"
            cp {params.exist_bam} {output.bam}
        elif ls "{params.bam_path}"/*"{params.seq_id}"*.bam 1> /dev/null 2>&1; then
            printf "\nCopying bam file for {params.sample_name} ({params.seq_id} in {params.bam_path})\n"
            samtools sort -@ {threads} -T "$TMPDIR/download.sort" -o "{output.bam}" "{params.bam_path}"/*"{params.seq_id}"*.bam
        elif ls "{params.bam_path}"/*"{params.seq_id}"*.sam 1> /dev/null 2>&1; then
            printf "\nSorting and converting sam file for {params.sample_name} ({params.seq_id} in {params.bam_path})\n"
            samtools sort -@ {threads} -T "$TMPDIR/download.sort" -o "{output.bam}" "{params.bam_path}"/*"{params.seq_id}"*.sam
        else
            printf "Error: No bam or sam file found for {params.sample_name} ({params.seq_id} in {params.bam_path})\n"
            exit 1
        fi
        }} 2>&1 | tee -a "{log}"
        """
