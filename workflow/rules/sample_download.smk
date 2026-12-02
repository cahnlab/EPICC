# Download, trim and QC by Sample_ID, for the envs whose per-sample work is
# not yet in the UID tree (LEGACY_READ_ENVS; ChIP, ATAC, RNA and bisulfite mC use the
# sample_tree.smk rules). Both run workflow/scripts/fetch_reads.sh and
# trim_reads.sh.

def return_log_sample(data_type, sample_name, step, paired):
    return os.path.join(REPO_FOLDER, RESULTS_DIR,data_type,"logs",f"tmp__{sample_name}__{step}__{paired}.log")

FETCH_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "fetch_reads.sh")
TRIM_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "trim_reads.sh")
ENA_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "ena_download.sh")

rule get_fastq_pe:
    output:
        fastq1 = temp(f"{RESULTS_DIR}/{{data_type}}/fastq/raw__{{sample_name}}__R1.fastq.gz"),
        fastq2 = temp(f"{RESULTS_DIR}/{{data_type}}/fastq/raw__{{sample_name}}__R2.fastq.gz")
    wildcard_constraints:
        data_type = LEGACY_READ_ENVS
    params:
        seq_id = lambda wildcards: get_sample_info_from_name(wildcards.sample_name, samples, "seq_id"),
        fastq_path = lambda wildcards: get_sample_info_from_name(wildcards.sample_name, samples, "fastq_path"),
        scratch = lambda wildcards: f"{RESULTS_DIR}/{wildcards.data_type}/fastq"
    log:
        temp(return_log_sample("{data_type}","{sample_name}", "downloading", "PE"))
    conda: CONDA_ENV
    retries: 3
    shell:
        """
        bash {FETCH_READS} PE "{params.seq_id}" "{params.fastq_path}" {threads} \
            "{params.scratch}" {ENA_SCRIPT} "{wildcards.sample_name}" \
            "{output.fastq1}" "{output.fastq2}" 2>&1 | tee -a "{log}"
        """

rule get_fastq_se:
    output:
        fastq0 = temp(f"{RESULTS_DIR}/{{data_type}}/fastq/raw__{{sample_name}}__R0.fastq.gz")
    wildcard_constraints:
        data_type = LEGACY_READ_ENVS
    params:
        seq_id = lambda wildcards: get_sample_info_from_name(wildcards.sample_name, samples, "seq_id"),
        fastq_path = lambda wildcards: get_sample_info_from_name(wildcards.sample_name, samples, "fastq_path"),
        scratch = lambda wildcards: f"{RESULTS_DIR}/{wildcards.data_type}/fastq"
    log:
        temp(return_log_sample("{data_type}","{sample_name}", "downloading", "SE"))
    conda: CONDA_ENV
    retries: 3
    shell:
        """
        bash {FETCH_READS} SE "{params.seq_id}" "{params.fastq_path}" {threads} \
            "{params.scratch}" {ENA_SCRIPT} "{wildcards.sample_name}" \
            "{output.fastq0}" 2>&1 | tee -a "{log}"
        """

rule run_fastqc:
    input:
        fastq = f"{RESULTS_DIR}/{{data_type}}/fastq/{{step}}__{{sample_name}}__{{read}}.fastq.gz"
    output:
        fastqc = f"{RESULTS_DIR}/{{data_type}}/reports/{{step}}__{{sample_name}}__{{read}}_fastqc.html"
    wildcard_constraints:
        data_type = LEGACY_READ_ENVS
    conda: CONDA_ENV
    threads: 1
    shell:
        """
        fastqc --outdir "{config[output_dir]}/{wildcards.data_type}/reports/" "{input.fastq}"
        """

rule process_fastq_pe:
    input:
        raw_fastq1 = f"{RESULTS_DIR}/{{data_type}}/fastq/raw__{{sample_name}}__R1.fastq.gz",
        raw_fastq2 = f"{RESULTS_DIR}/{{data_type}}/fastq/raw__{{sample_name}}__R2.fastq.gz"
    output:
        fastq1 = maybe_temp(f"{RESULTS_DIR}/{{data_type}}/fastq/trim__{{sample_name}}__R1.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        fastq2 = maybe_temp(f"{RESULTS_DIR}/{{data_type}}/fastq/trim__{{sample_name}}__R2.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        metrics = f"{RESULTS_DIR}/{{data_type}}/reports/trim_pe__{{sample_name}}.json",
        html_report = f"{RESULTS_DIR}/{{data_type}}/reports/trim_pe__{{sample_name}}.html"
    wildcard_constraints:
        data_type = LEGACY_READ_ENVS
    params:
        adapter1 = lambda wildcards: trimming_param(wildcards.sample_name, 'adapter1'),
        adapter2 = lambda wildcards: trimming_param(wildcards.sample_name, 'adapter2'),
        quality_threshold = lambda wildcards: trimming_param(wildcards.sample_name, 'quality_threshold'),
        min_read_length = lambda wildcards: trimming_param(wildcards.sample_name, 'min_read_length'),
        trim_front = lambda wildcards: trimming_param(wildcards.sample_name, 'trim_front'),
        trimmed_fastqs = config['trimmed_fastqs']
    log:
        temp(return_log_sample("{data_type}","{sample_name}", "trimming", "PE"))
    conda: CONDA_ENV
    shell:
        """
        bash {TRIM_READS} PE {params.trimmed_fastqs} {threads} "{params.adapter1}" "{params.adapter2}" \
            {params.quality_threshold} {params.min_read_length} {params.trim_front} \
            "{output.metrics}" "{output.html_report}" \
            "{input.raw_fastq1}" "{output.fastq1}" "{input.raw_fastq2}" "{output.fastq2}" \
            2>&1 | tee -a "{log}"
        """

rule process_fastq_se:
    input:
        raw_fastq = f"{RESULTS_DIR}/{{data_type}}/fastq/raw__{{sample_name}}__R0.fastq.gz"
    output:
        fastq = maybe_temp(f"{RESULTS_DIR}/{{data_type}}/fastq/trim__{{sample_name}}__R0.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        metrics = f"{RESULTS_DIR}/{{data_type}}/reports/trim_se__{{sample_name}}.json",
        html_report = f"{RESULTS_DIR}/{{data_type}}/reports/trim_se__{{sample_name}}.html"
    wildcard_constraints:
        data_type = LEGACY_READ_ENVS
    params:
        adapter1 = lambda wildcards: trimming_param(wildcards.sample_name, 'adapter1'),
        quality_threshold = lambda wildcards: trimming_param(wildcards.sample_name, 'quality_threshold'),
        min_read_length = lambda wildcards: trimming_param(wildcards.sample_name, 'min_read_length'),
        trim_front = lambda wildcards: trimming_param(wildcards.sample_name, 'trim_front'),
        trimmed_fastqs = config['trimmed_fastqs']
    log:
        temp(return_log_sample("{data_type}","{sample_name}", "trimming", "SE"))
    conda: CONDA_ENV
    shell:
        """
        bash {TRIM_READS} SE {params.trimmed_fastqs} {threads} "{params.adapter1}" auto \
            {params.quality_threshold} {params.min_read_length} {params.trim_front} \
            "{output.metrics}" "{output.html_report}" \
            "{input.raw_fastq}" "{output.fastq}" \
            2>&1 | tee -a "{log}"
        """

rule get_available_bam:
    output: 
        bam = temp(f"{RESULTS_DIR}/{{data_type}}/mapped/copied__{{sample_name}}.bam")
    params:
        seq_id = lambda wildcards: get_sample_info_from_name(wildcards.sample_name, samples, "seq_id"),
        bam_path = lambda wildcards: get_sample_info_from_name(wildcards.sample_name, samples, "fastq_path"),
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
