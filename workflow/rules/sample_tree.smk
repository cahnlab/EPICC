# Per-sample work in the sample cache:
#
#   {SAMPLES_DIR}/{uid}/raw__R1.fastq.gz                    download (temp)
#   {SAMPLES_DIR}/{uid}/qc/raw__R1_fastqc.html
#   {SAMPLES_DIR}/{uid}/{tdig}/trim__R1.fastq.gz             fastp (temp unless kept)
#   {SAMPLES_DIR}/{uid}/{tdig}/trim_pe.json, qc/...
#   {SAMPLES_DIR}/{uid}/{tdig}/{genome}/{adig}/final.bam     ChIP/ATAC alignment
#   {SAMPLES_DIR}/{uid}/{tdig}/{genome}/{rdig}/final.bam     RNA (STAR) alignment,
#                                                            and counts.tab
#   {SAMPLES_DIR}/{uid}/{tdig}/{genome}/{bdig}/final.bam     mC (Bismark) alignment
#   {SAMPLES_DIR}/{uid}/{tdig}/{genome}/{bdig}/{xdig}/CX_report.txt.gz
#                                                            methylation extraction
#   {SAMPLES_DIR}/{uid}/input.bam (or input.bedmethyl.gz)    dmC input (temp)
#   {SAMPLES_DIR}/{uid}/{genome}/{mdig}/aligned.bam          dmC modBAM, aligned
#   {SAMPLES_DIR}/{uid}/{genome}/{mdig}/{pdig}/pileup.bedmethyl.gz   modkit pileup
#   {SAMPLES_DIR}/{uid}/{genome}/{idig}/pileup.bedmethyl.gz  dmC bedMethyl input
#   {SAMPLES_DIR}/{uid}/{genome}/.../{cdig}/CX_report.txt.gz dmC CX report
#   {SAMPLES_DIR}/{uid}/{genome}/{gdig}/final.bam            aligned BAM input,
#   {SAMPLES_DIR}/{uid}/{genome}/{edig}/final.bam            imported (used as it is;
#                                                            see that section below)
#
# These rules know a sample only by its UID and digests: their params come
# from UID_SOURCE and TREE_DIGESTS, never from a Sample_ID, so a renamed
# sample reruns nothing here. The results tree reaches them through relative
# links (dispatch_* and link_* rules of the env files and sample_tracks.smk)
# and, for reports, named copies (copy_* rules below). An align digest's letter
# names its aligner family (a: bowtie2/chromap, r: STAR, b: Bismark), so two
# align rules never claim the same directory.

FETCH_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "fetch_reads.sh")
TRIM_READS = os.path.join(REPO_FOLDER, "workflow", "scripts", "trim_reads.sh")
ENA_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "ena_download.sh")

wildcard_constraints:
    uid = UID_PATTERN,
    tdig = TRIM_DIGEST_PATTERN,
    adig = ALIGN_DIGEST_PATTERN,
    rdig = RNA_ALIGN_DIGEST_PATTERN,
    bdig = BISMARK_DIGEST_PATTERN,
    xdig = EXTRACT_DIGEST_PATTERN,
    mdig = MODBAM_DIGEST_PATTERN,
    pdig = PILEUP_DIGEST_PATTERN,
    idig = IMPORT_DIGEST_PATTERN,
    cdig = CX_DIGEST_PATTERN,
    ddig = DEPLETE_DIGEST_PATTERN,
    kdig = SHORTSTACK_DIGEST_PATTERN,
    gdig = BAM_IMPORT_DIGEST_PATTERN,
    edig = BISMARK_IMPORT_DIGEST_PATTERN,
    # a dmC pileup directory: modBAM alignment and pileup, or bedMethyl import
    pdir = (f"{UID_PATTERN}/[^/]+/(?:{MODBAM_DIGEST_PATTERN}/{PILEUP_DIGEST_PATTERN}"
            f"|{IMPORT_DIGEST_PATTERN})")

def _settings(digest, key):
    return TREE_DIGESTS[digest][key]

# Directories the steps after alignment read final.bam from: an alignment in
# the cache, or a BAM of the sheet imported there (used as it is). Each is a
# single wildcard; its last component is the digest that holds its settings.
_IMPORTED = f"{UID_PATTERN}/[^/]+/{BAM_IMPORT_DIGEST_PATTERN}"
CHIP_BAM_DIR_PATTERN = f"{UID_PATTERN}/{TRIM_DIGEST_PATTERN}/[^/]+/{ALIGN_DIGEST_PATTERN}|{_IMPORTED}"
RNA_BAM_DIR_PATTERN = f"{UID_PATTERN}/{TRIM_DIGEST_PATTERN}/[^/]+/{RNA_ALIGN_DIGEST_PATTERN}|{_IMPORTED}"
BISMARK_BAM_DIR_PATTERN = (f"{UID_PATTERN}/{TRIM_DIGEST_PATTERN}/[^/]+/{BISMARK_DIGEST_PATTERN}"
                           f"|{UID_PATTERN}/[^/]+/{BISMARK_IMPORT_DIGEST_PATTERN}")
SRNA_KDIR_PATTERN = (f"{UID_PATTERN}/{TRIM_DIGEST_PATTERN}/[^/]+/{SHORTSTACK_DIGEST_PATTERN}"
                     f"|{_IMPORTED}/{SHORTSTACK_DIGEST_PATTERN}")
RNA_BAM_DIR = f"{SAMPLES_DIR}/{{rnadir}}"

def _dir_settings(directory, key):
    """A setting of the digest that names a cache directory (its last part)."""
    return _settings(os.path.basename(directory), key)

def _rel_link(wildcards, input, output):
    """The relative target of each output link, for `ln -s` (paths that do
    not depend on where the results directory is mounted)."""
    return [os.path.relpath(i, os.path.dirname(o)) for i, o in zip(input, output)]

# The server SRA reads come from first (read_source.py, option sra_source),
# written when a run starts. Named in the shell text and in no param: the
# choice reruns nothing.
SRA_SOURCE_FILE = f"{RESULTS_DIR}/.epicc/{SOURCE_FILE}"

def sra_runs_to_fetch(jobs):
    """[(accession, paired), ...] of the SRA runs these jobs download. When
    none does and a checkpoint is among them (`epicc output` of a heatmap),
    they may be known only after it: those of the samples not trimmed yet."""
    def sra(fetch):
        runs = {}
        for uid, paired in fetch:
            seq_id, path = UID_SOURCE[uid]
            if path == "SRA":
                runs.update(dict.fromkeys((acc, paired) for acc in seq_id.split(",")))
        return list(runs)
    jobs = list(jobs)
    runs = sra((job.wildcards.uid, job.rule.name == "fetch_reads_pe") for job in jobs
               if job.rule.name in ("fetch_reads_pe", "fetch_reads_se"))
    if not runs and any(job.is_checkpoint for job in jobs):
        runs = sra((row["uid"], row["Read_layout"] == "PE") for _, row in samples.iterrows()
                   if row["Sample_ID"] in TREE_TRIM and not os.path.isdir(TREE_TRIM[row["Sample_ID"]]))
    return runs

# A download's files, the tools' scratch included, go in a folder under the
# results' .tmp/ even with use_node_tmpdir, as they can be too large for a
# node's disk. This text makes it ($TMPDIR_JOB, and TMPDIR) and removes it on
# exit, as shell.prefix does for the job's TMPDIR: in a subshell, so that the
# job's own folder is still removed.
FETCH_SCRATCH = _tmpdir_shell_prefix(RESULTS_DIR).format()

rule fetch_reads_pe:
    output:
        fastq1 = temp(f"{SAMPLES_DIR}/{{uid}}/raw__R1.fastq.gz"),
        fastq2 = temp(f"{SAMPLES_DIR}/{{uid}}/raw__R2.fastq.gz")
    resources:
        # Where the reads are, as resources, not params: a file moved (or a
        # copy deleted, UID_SOURCE) keeps its UID, and a changed param would
        # fetch again, and then trim, align and so on.
        seq_id = lambda wildcards: UID_SOURCE[wildcards.uid][0],
        fastq_path = lambda wildcards: UID_SOURCE[wildcards.uid][1]
    log:
        f"{SAMPLES_DIR}/{{uid}}/logs/fetch_pe.log"
    conda: CONDA_ENV
    retries: 3
    shell:
        """
        (
        {FETCH_SCRATCH}
        SRA_SOURCE_FILE="{SRA_SOURCE_FILE}" \\
            bash {FETCH_READS} PE "{resources.seq_id}" "{resources.fastq_path}" {threads} \\
            "$TMPDIR_JOB" {ENA_SCRIPT} "{wildcards.uid}" \\
            "{output.fastq1}" "{output.fastq2}"
        ) 2>&1 | tee -a "{log}"
        """

rule fetch_reads_se:
    output:
        fastq0 = temp(f"{SAMPLES_DIR}/{{uid}}/raw__R0.fastq.gz")
    resources:
        # Where the reads are, as resources, not params: a file moved (or a
        # copy deleted, UID_SOURCE) keeps its UID, and a changed param would
        # fetch again, and then trim, align and so on.
        seq_id = lambda wildcards: UID_SOURCE[wildcards.uid][0],
        fastq_path = lambda wildcards: UID_SOURCE[wildcards.uid][1]
    log:
        f"{SAMPLES_DIR}/{{uid}}/logs/fetch_se.log"
    conda: CONDA_ENV
    retries: 3
    shell:
        """
        (
        {FETCH_SCRATCH}
        SRA_SOURCE_FILE="{SRA_SOURCE_FILE}" \\
            bash {FETCH_READS} SE "{resources.seq_id}" "{resources.fastq_path}" {threads} \\
            "$TMPDIR_JOB" {ENA_SCRIPT} "{wildcards.uid}" \\
            "{output.fastq0}"
        ) 2>&1 | tee -a "{log}"
        """

rule fastqc_raw:
    input:
        f"{SAMPLES_DIR}/{{uid}}/raw__{{read}}.fastq.gz"
    output:
        f"{SAMPLES_DIR}/{{uid}}/qc/raw__{{read}}_fastqc.html"
    conda: CONDA_ENV
    threads: 1
    shell:
        """
        fastqc --outdir "$(dirname {output})" "{input}"
        """

rule fastqc_trimmed:
    input:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim__{{read}}.fastq.gz"
    output:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/qc/trim__{{read}}_fastqc.html"
    conda: CONDA_ENV
    threads: 1
    shell:
        """
        fastqc --outdir "$(dirname {output})" "{input}"
        """

rule trim_reads_pe:
    input:
        raw_fastq1 = f"{SAMPLES_DIR}/{{uid}}/raw__R1.fastq.gz",
        raw_fastq2 = f"{SAMPLES_DIR}/{{uid}}/raw__R2.fastq.gz"
    output:
        fastq1 = maybe_temp(f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim__R1.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        fastq2 = maybe_temp(f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim__R2.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        metrics = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim_pe.json",
        html_report = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim_pe.html"
    params:
        trimmed = lambda wildcards: _settings(wildcards.tdig, "trimmed_fastqs"),
        adapter1 = lambda wildcards: _settings(wildcards.tdig, "adapter1"),
        adapter2 = lambda wildcards: _settings(wildcards.tdig, "adapter2"),
        quality = lambda wildcards: _settings(wildcards.tdig, "quality_threshold"),
        min_length = lambda wildcards: _settings(wildcards.tdig, "min_read_length"),
        trim_front = lambda wildcards: _settings(wildcards.tdig, "trim_front")
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/logs/trim_pe.log"
    conda: CONDA_ENV
    shell:
        """
        bash {TRIM_READS} PE {params.trimmed} {threads} "{params.adapter1}" "{params.adapter2}" \\
            {params.quality} {params.min_length} {params.trim_front} \\
            "{output.metrics}" "{output.html_report}" \\
            "{input.raw_fastq1}" "{output.fastq1}" "{input.raw_fastq2}" "{output.fastq2}" \\
            2>&1 | tee -a "{log}"
        """

rule trim_reads_se:
    input:
        raw_fastq = f"{SAMPLES_DIR}/{{uid}}/raw__R0.fastq.gz"
    output:
        fastq = maybe_temp(f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim__R0.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        metrics = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim_se.json",
        html_report = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim_se.html"
    params:
        trimmed = lambda wildcards: _settings(wildcards.tdig, "trimmed_fastqs"),
        adapter1 = lambda wildcards: _settings(wildcards.tdig, "adapter1"),
        quality = lambda wildcards: _settings(wildcards.tdig, "quality_threshold"),
        min_length = lambda wildcards: _settings(wildcards.tdig, "min_read_length"),
        trim_front = lambda wildcards: _settings(wildcards.tdig, "trim_front")
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/logs/trim_se.log"
    conda: CONDA_ENV
    shell:
        """
        bash {TRIM_READS} SE {params.trimmed} {threads} "{params.adapter1}" auto \\
            {params.quality} {params.min_length} {params.trim_front} \\
            "{output.metrics}" "{output.html_report}" \\
            "{input.raw_fastq}" "{output.fastq}" \\
            2>&1 | tee -a "{log}"
        """

def _trimmed_reads(wildcards, digest):
    tdir = f"{SAMPLES_DIR}/{wildcards.uid}/{wildcards.tdig}"
    if _settings(digest, "layout") == "PE":
        return [f"{tdir}/trim__R1.fastq.gz", f"{tdir}/trim__R2.fastq.gz"]
    return [f"{tdir}/trim__R0.fastq.gz"]

def _align_fastqs(wildcards):
    return _trimmed_reads(wildcards, wildcards.adig)

def _align_sort_args(wildcards, input, resources, threads):
    chromap = _settings(wildcards.adig, "tool") == "chromap"
    return (resources.mem_mb, threads, input.index,
            input.fasta if chromap else None)

def _align_index(wildcards):
    g = wildcards.genome
    if _settings(wildcards.adig, "tool") == "chromap":
        return f"{GENOMES_DIR}/{g}/chromap_index/{g}.index"
    return f"{GENOMES_DIR}/{g}/bt2_index"

rule align_chip:
    # ChIP, CUT&RUN, CUT&Tag and ATAC: bowtie2 or chromap, MAPQ filter,
    # duplicate removal. The settings (aligner, bowtie2 options or chromap
    # flags, MAPQ, layout, reference) are the align digest's.
    input:
        fastqs = _align_fastqs,
        index = _align_index,
        fasta = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa"
    output:
        bam = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/final.bam",
        csi = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/final.bam.csi",
        metrics_map = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/align.txt",
        metrics_dup = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/markdup.txt",
        metrics_flag = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/flagstat.txt"
    params:
        layout = lambda wildcards: _settings(wildcards.adig, "layout"),
        aligner = lambda wildcards: _settings(wildcards.adig, "tool"),
        bowtie2 = lambda wildcards: TREE_DIGESTS[wildcards.adig].get("bowtie2", ""),
        chromap_extra = lambda wildcards: TREE_DIGESTS[wildcards.adig].get("chromap_extra", ""),
        mapq = lambda wildcards: _settings(wildcards.adig, "mapq"),
        # The sort gets the memory the aligner leaves, over as many threads
        # as get at least 768 MiB each (sort_memory.py). Derived from input,
        # threads and resources, so none is a rerun trigger.
        sort_threads = lambda wildcards, input, resources, threads: align_sort_plan(*_align_sort_args(wildcards, input, resources, threads))[0],
        sort_mem = lambda wildcards, input, resources, threads: f"{align_sort_plan(*_align_sort_args(wildcards, input, resources, threads))[1]}M",
        sort_note = lambda wildcards, input, resources, threads: sort_note(*_align_sort_args(wildcards, input, resources, threads))
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/logs/align.log"
    resources:
        mem_mb = lambda wildcards, attempt: step_mem_mb(
            _settings(wildcards.adig, "tool"), _genome_fasta(wildcards.genome), attempt)
    conda: CONDA_ENV_CHIP
    shell:
        """
        {{
        aligner="{params.aligner}"
        layout="{params.layout}"
        fastqs=({input.fastqs})
        printf "\nMapping %s reads to {wildcards.genome} with $aligner and filtering with samtools\n" "$layout"
        printf "%s\n" "{params.sort_note}"
        samtools --version | head -1
        # Sort spills and the pre-markdup BAM stay in the per-job $TMPDIR.
        # samtools sort will not overwrite an existing temp chunk, yet exits 0
        # and silently drops those reads, so a retry must never find one.
        sorted_bam="$TMPDIR/sorted.bam"
        if [[ "$aligner" == "chromap" ]]; then
            chromap --version
            # --low-mem spills mappings to temporary files rather than
            # holding them all (sort_memory.py). chromap names those files
            # chromap_output.temp<N> in its working directory whatever -o
            # says, so it runs in a folder of its own in this job's $TMPDIR,
            # given absolute paths.
            for i in "${{!fastqs[@]}}"; do fastqs[i]=$(realpath "${{fastqs[i]}}"); done
            fasta=$(realpath "{input.fasta}")
            index=$(realpath "{input.index}")
            if [[ "$layout" == PE ]]; then
                reads=(-l 2000 -1 "${{fastqs[0]}}" -2 "${{fastqs[1]}}")
            else
                reads=(-1 "${{fastqs[0]}}")
            fi
            mkdir "$TMPDIR/chromap"
            align() {{
                (cd "$TMPDIR/chromap" && exec chromap -t {threads} --SAM -q 0 --low-mem \\
                    {params.chromap_extra} -r "$fasta" -x "$index" "${{reads[@]}}" \\
                    -o /dev/stdout) 2> "{output.metrics_map}"
            }}
        else
            bowtie2 --version
            if [[ "$layout" == PE ]]; then
                reads=(-1 "${{fastqs[0]}}" -2 "${{fastqs[1]}}")
            else
                reads=(-U "${{fastqs[0]}}")
            fi
            align() {{
                bowtie2 -p {threads} {params.bowtie2} -x "{input.index}/{wildcards.genome}" \\
                    "${{reads[@]}}" 2> "{output.metrics_map}"
            }}
        fi
        # NOTE: for PE, samtools view -q (MAPQ filter) must run *after*
        # fixmate, not before. fixmate requires name-collated input where
        # mates are adjacent; filtering on MAPQ first can drop one mate but
        # keep the other, so fixmate then pairs adjacent records from
        # different pairs (>90% read loss on ColCEN PE). SE has no mates and
        # markdup works on coordinate-sorted SE input directly.
        if [[ "$layout" == PE ]]; then
            align \\
            | samtools view -u -F 256 \\
            | samtools fixmate -u -m - - \\
            | samtools view -u -q {params.mapq} \\
            | samtools sort -@ {params.sort_threads} -m {params.sort_mem} -T "$TMPDIR/sorted.sort" -o "$sorted_bam"
        else
            align \\
            | samtools view -u -q {params.mapq} -F 256 \\
            | samtools sort -@ {params.sort_threads} -m {params.sort_mem} -T "$TMPDIR/sorted.sort" -o "$sorted_bam"
        fi
        samtools markdup -r -s -f "{output.metrics_dup}" -@ {threads} "$sorted_bam" "{output.bam}"
        samtools index -c -@ {threads} "{output.bam}"
        printf "\nGetting some stats\n"
        samtools flagstat -@ {threads} "{output.bam}" > "{output.metrics_flag}"
        rm -f "$sorted_bam"
        }} 2>&1 | tee -a "{log}"
        """

RNA_ALIGN_DIR = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{rdig}}"

def _genome_fasta(genome):
    # what genome_memory.py sizes a step by
    return f"{GENOMES_DIR}/{genome}/{genome}.fa"

rule align_rna:
    # RNA-seq and RAMPAGE: STAR, then duplicate marking
    # where the digest asks for it: paired-end by STAR (RAMPAGE always, with
    # ENCODE's mate-2 bases; RNA-seq on rna_deduplicate pe or all), single-end
    # by samtools markdup on uniquely mapped reads (rna_deduplicate: all),
    # sort, index and flagstat. STAR's scratch, unsorted BAM and sort spills
    # go in a work directory beside the outputs, never in $TMPDIR: they stay
    # on the project filesystem even under use_node_tmpdir, off any tmpfs.
    input:
        fastqs = lambda wildcards: _trimmed_reads(wildcards, wildcards.rdig),
        index = f"{GENOMES_DIR}/{{genome}}/STAR_index"
    output:
        bam = f"{RNA_ALIGN_DIR}/final.bam",
        csi = f"{RNA_ALIGN_DIR}/final.bam.csi",
        metrics_map = f"{RNA_ALIGN_DIR}/align.txt",
        metrics_flag = f"{RNA_ALIGN_DIR}/flagstat.txt"
    params:
        layout = lambda wildcards: _settings(wildcards.rdig, "layout"),
        options = lambda wildcards: _settings(wildcards.rdig, "options"),
        dedup = lambda wildcards: _settings(wildcards.rdig, "dedup"),
        dedup_extra = lambda wildcards: _settings(wildcards.rdig, "dedup_extra")
    resources:
        mem_mb = lambda wildcards, attempt: star_align_mem_mb(_genome_fasta(wildcards.genome), attempt)
    log:
        f"{RNA_ALIGN_DIR}/logs/align.log"
    conda: CONDA_ENV_RNA
    shell:
        """
        (
        fastqs=({input.fastqs})
        printf "\nMapping {params.layout} reads to {wildcards.genome} with STAR version:\n"
        STAR --version
        # A fresh one per attempt: STAR wants its --outTmpDir not to exist,
        # and samtools sort must never find an old spill chunk. The EXIT trap
        # removes it however this block ends (the block is a subshell, being
        # piped to tee, so the trap leaves the shell prefix's own alone); one
        # left by a killed attempt goes first (only this job writes here).
        rm -rf "$(dirname "{output.bam}")"/work.*
        work=$(mktemp -d "$(dirname "{output.bam}")/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        prefix="$work/star_"
        STAR --runMode alignReads --genomeDir "{input.index}" --readFilesIn "${{fastqs[@]}}" \
            --readFilesCommand zcat --runThreadN {threads} --genomeLoad NoSharedMemory \
            --outMultimapperOrder Random --outFileNamePrefix "$prefix" \
            --outTmpDir "$work/star_tmp" --outSAMtype BAM Unsorted {params.options}
        mv "${{prefix}}Log.final.out" "{output.metrics_map}"
        printf "\nSorting bam file\n"
        samtools sort -@ {threads} -T "$work/rna.sort" "${{prefix}}Aligned.out.bam" -o "$work/sorted.bam"
        ## Deduplication is off for mRNA-seq by default: without UMIs, PCR and
        ## optical duplicates look like genuine high-expression reads. Both
        ## paths mark duplicates (0x400) on the coordinate-sorted BAM, never a
        ## multi-mapper, and keep it sorted; STAR's signal tracks skip marked
        ## reads. Single-end: markdup sees only the uniquely mapped reads
        ## (it would mark a multi-mapper's primary alignment but not its
        ## secondary ones), and the multi-mappers are merged back unmarked.
        if [[ "{params.dedup}" == STAR ]]; then
            printf "\nMarking duplicates with STAR\n"
            STAR --runMode inputAlignmentsFromBAM --inputBAMfile "$work/sorted.bam" \
                {params.dedup_extra} --outFileNamePrefix "$work/dedup_"
            mv "$work/dedup_Processed.out.bam" "{output.bam}"
        elif [[ "{params.dedup}" == "samtools markdup" ]]; then
            printf "\nMarking duplicates with samtools markdup (uniquely mapped reads)\n"
            samtools view -@ {threads} -u -e '{params.dedup_extra}' \
                -o "$work/unique.bam" -U "$work/multi.bam" "$work/sorted.bam"
            samtools markdup -s -@ {threads} -T "$work/markdup" "$work/unique.bam" "$work/marked.bam"
            samtools merge -f -@ {threads} -o "$work/merged.bam" "$work/marked.bam" "$work/multi.bam"
            mv "$work/merged.bam" "{output.bam}"
        else
            printf "\nDeduplication disabled\n"
            mv "$work/sorted.bam" "{output.bam}"
        fi
        samtools index -c -@ {threads} "{output.bam}"
        printf "\nGetting some stats\n"
        samtools flagstat -@ {threads} "{output.bam}" > "{output.metrics_flag}"
        ) 2>&1 | tee -a "{log}"
        """

rule count_rna:
    # Gene counts from the final BAM, so they follow the duplicate marking
    # (STAR's own GeneCounts ran before it). Written in STAR's ReadsPerGene
    # layout, which the DEG steps read: four N_ summary rows (and N_duplicate),
    # then per gene the unstranded, forward (-s 1) and reverse (-s 2) counts,
    # followed by the annotation featureCounts counted on (deg_inputs.py):
    # chromosome, start (0-based, as in a BED), end and strand of the gene's
    # exons (each distinct value once, comma-joined, when they differ) and
    # featureCounts' Length, its exons with overlaps merged. N_ rows have "."
    # there.
    input:
        bam = f"{RNA_BAM_DIR}/final.bam",
        gtf = lambda wildcards: "{0}/{1}/{1}.gtf".format(GENOMES_DIR, _dir_settings(wildcards.rnadir, "genome"))
    output:
        counts = f"{RNA_BAM_DIR}/counts.tab"
    wildcard_constraints:
        rnadir = RNA_BAM_DIR_PATTERN
    params:
        options = lambda wildcards: _dir_settings(wildcards.rnadir, "counts")
    log:
        f"{RNA_BAM_DIR}/logs/counts.log"
    conda: CONDA_ENV_RNA
    shell:
        """
        (
        work=$(mktemp -d "$(dirname "{output.counts}")/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        featureCounts -v 2>&1 | grep -v '^$'
        for s in 0 1 2; do
            featureCounts -T {threads} -a "{input.gtf}" {params.options} -s $s \
                --tmpDir "$work" -o "$work/s$s.txt" "{input.bam}"
        done
        # summary rows, STAR's names first, then the genes' three columns and
        # their annotation
        summary() {{ awk -v k="$1" '$1 == k {{print $2}}' "$work/s$2.txt.summary"; }}
        {{
        for pair in N_unmapped:Unassigned_Unmapped N_multimapping:Unassigned_MultiMapping \
                    N_noFeature:Unassigned_NoFeatures N_ambiguous:Unassigned_Ambiguity \
                    N_duplicate:Unassigned_Duplicate; do
            printf "%s\t%s\t%s\t%s\t.\t.\t.\t.\t.\n" "${{pair%%:*}}" "$(summary "${{pair#*:}}" 0)" \
                "$(summary "${{pair#*:}}" 1)" "$(summary "${{pair#*:}}" 2)"
        done
        paste <(tail -n +3 "$work/s0.txt" | cut -f1,7) <(tail -n +3 "$work/s1.txt" | cut -f7) \
              <(tail -n +3 "$work/s2.txt" | cut -f7) \
              <(tail -n +3 "$work/s0.txt" | awk -F'\t' -v OFS='\t' '{{
                    n = split($2, c, ";"); split($3, b, ";"); split($4, e, ";"); split($5, d, ";")
                    chr = c[1]; str = d[1]; lo = b[1] + 0; hi = e[1] + 0
                    for (i = 2; i <= n; i++) {{
                        if (index("," chr ",", "," c[i] ",") == 0) chr = chr "," c[i]
                        if (index("," str ",", "," d[i] ",") == 0) str = str "," d[i]
                        if (b[i] + 0 < lo) lo = b[i] + 0
                        if (e[i] + 0 > hi) hi = e[i] + 0
                    }}
                    printf "%s\\t%.0f\\t%.0f\\t%s\\t%s\\n", chr, lo - 1, hi, str, $6
                }}')
        }} > "$work/counts.tab"
        mv "$work/counts.tab" "{output.counts}"
        ) 2>&1 | tee -a "{log}"
        """

BISMARK_DIR = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{bdig}}"

rule align_bismark:
    # WGBS, WGBS_nd, PBAT and EMseq: Bismark (bowtie2, --local), duplicate
    # removal and bam2nuc's nucleotide stats, on the deduplicated reads.
    # Bismark's temp files and intermediate BAM stay in a work directory
    # beside the outputs. Extraction is its own job (extract_bismark), so a
    # released CX report re-extracts from this BAM rather than realigning.
    input:
        fastqs = lambda wildcards: _trimmed_reads(wildcards, wildcards.bdig),
        index = f"{GENOMES_DIR}/{{genome}}/Bisulfite_Genome"
    output:
        bam = f"{BISMARK_DIR}/final.bam",
        metrics_map = f"{BISMARK_DIR}/align.txt",
        metrics_dedup = f"{BISMARK_DIR}/dedup.txt",
        nucleotide_stats = f"{BISMARK_DIR}/nucleotide_stats.txt"
    params:
        layout = lambda wildcards: _settings(wildcards.bdig, "layout"),
        options = lambda wildcards: _settings(wildcards.bdig, "options"),
        genome_folder = lambda wildcards, input: os.path.dirname(input.index),
        limthreads = lambda wildcards, threads: max(1, threads // 2)
    resources:
        mem_mb = lambda wildcards, threads, attempt: bismark_mem_mb(
            _genome_fasta(wildcards.genome), max(1, threads // 2), _settings(wildcards.bdig, "options"), attempt)
    log:
        f"{BISMARK_DIR}/logs/align.log"
    conda: CONDA_ENV_MC
    shell:
        """
        (
        # Unset OMP_NUM_THREADS: Snakemake sets it to the thread count, but
        # bowtie2 uses it for internal parallelism, which conflicts with
        # bismark's own --multicore and gives near-zero mapping rates.
        unset OMP_NUM_THREADS
        rm -rf "$(dirname "{output.bam}")"/work.*
        work=$(mktemp -d "$(dirname "{output.bam}")/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        fastqs=({input.fastqs})
        printf "\nAligning {params.layout} reads to {wildcards.genome} with bismark/bowtie2\n"
        # Each instance runs two bowtie2 processes (four with
        # --non_directional), each with its own copy of the index.
        instances=$(python3 "{SCRIPTS_FOLDER}/genome_memory.py" bismark-instances "{params.genome_folder}/{wildcards.genome}.fa" {resources.mem_mb} {params.limthreads} {params.options})
        # No --gzip: bismark rejects it in PBAT mode, and it only affects
        # temp files.
        if [[ "{params.layout}" == PE ]]; then
            bismark --genome "{params.genome_folder}" {params.options} --local --multicore "$instances" \
                -o "$work" --temp_dir "$work" -1 "${{fastqs[0]}}" -2 "${{fastqs[1]}}"
            aligned="$work/trim__R1_bismark_bt2_pe.bam"
            mv "$work/trim__R1_bismark_bt2_PE_report.txt" "{output.metrics_map}"
            dedup_mode=-p
        else
            bismark --genome "{params.genome_folder}" {params.options} --local --multicore "$instances" \
                -o "$work" --temp_dir "$work" "${{fastqs[0]}}"
            aligned="$work/trim__R0_bismark_bt2.bam"
            mv "$work/trim__R0_bismark_bt2_SE_report.txt" "{output.metrics_map}"
            dedup_mode=-s
        fi
        printf "\nDeduplicating with bismark\n"
        deduplicate_bismark $dedup_mode --output_dir "$work" -o final --bam "$aligned"
        printf "\nComputing nucleotide-coverage stats (bam2nuc)\n"
        bam2nuc --genome_folder "{params.genome_folder}" --dir "$work" "$work/final.deduplicated.bam"
        mv "$work/final.deduplication_report.txt" "{output.metrics_dedup}"
        mv "$work/final.deduplicated.nucleotide_stats.txt" "{output.nucleotide_stats}"
        mv "$work/final.deduplicated.bam" "{output.bam}"
        ) 2>&1 | tee -a "{log}"
        """

EXTRACT_DIR = f"{SAMPLES_DIR}/{{bisdir}}/{{xdig}}"

def _bisulfite_index(wildcards):
    return f"{GENOMES_DIR}/{_settings(wildcards.xdig, 'genome')}/Bisulfite_Genome"

rule extract_bismark:
    # Methylation calls from the deduplicated BAM: the genome-wide CX report
    # (every cytosine, all contexts) and the splitting and M-bias reports
    # bismark2report reads. The other extractor outputs (per-context call
    # files, coverage, bedGraph) go with the work directory.
    input:
        bam = f"{SAMPLES_DIR}/{{bisdir}}/final.bam",
        index = _bisulfite_index
    output:
        cx_report = f"{EXTRACT_DIR}/CX_report.txt.gz",
        splitting_report = f"{EXTRACT_DIR}/splitting.txt",
        mbias_report = f"{EXTRACT_DIR}/mbias.txt"
    wildcard_constraints:
        bisdir = BISMARK_BAM_DIR_PATTERN
    params:
        layout = lambda wildcards: _settings(wildcards.xdig, "layout"),
        options = lambda wildcards: _settings(wildcards.xdig, "options"),
        genome_folder = lambda wildcards, input: os.path.dirname(input.index),
        limthreads = lambda wildcards, threads: max(1, threads // 2)
    resources:
        # Not a param: a param change reruns the job, and the buffer sets
        # memory, not output.
        extract_buffer = lambda wildcards: EXTRACT_BUFFER.get(
            f"{SAMPLES_DIR}/{wildcards.bisdir}/{wildcards.xdig}", "none")
    log:
        f"{EXTRACT_DIR}/logs/extract.log"
    conda: CONDA_ENV_MC
    shell:
        """
        (
        rm -rf "$(dirname "{output.cx_report}")"/work.*
        work=$(mktemp -d "$(dirname "{output.cx_report}")/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        mode=$([[ "{params.layout}" == PE ]] && echo -p || echo -s)
        buffer=()
        [[ "{resources.extract_buffer}" == none ]] || buffer=(--buffer_size "{resources.extract_buffer}")
        printf "\nCalling mC with bismark_methylation_extractor\n"
        bismark_methylation_extractor $mode --comprehensive -o "$work" {params.options} ${{buffer[@]+"${{buffer[@]}}"}} \
            --gzip --multicore {params.limthreads} --cytosine_report --CX \
            --genome_folder "{params.genome_folder}" "{input.bam}"
        mv "$work/final_splitting_report.txt" "{output.splitting_report}"
        mv "$work/final.M-bias.txt" "{output.mbias_report}"
        mv "$work/final.CX_report.txt.gz" "{output.cx_report}"
        ) 2>&1 | tee -a "{log}"
        """

# --- dmC (modBAM / bedMethyl) ---------------------------------------------
#
# No reads to trim: the input is fetched once per UID, then each genome gets
# an aligned modBAM and its modkit pileup, or the validated bedMethyl, and
# from either the CX report every mC step reads. The route (modBAM or
# bedMethyl) comes from the input's name at startup (dmc_input_kind), and
# fetch_dmc_input checks that the content agrees.

# Scripts go into the shell text, never params: a path in the checkout as a
# param would rerun these cached steps whenever the checkout moves or epicc is
# reinstalled (the other cache rules do the same with FETCH_READS/TRIM_READS).
DMC_VALIDATE = os.path.join(REPO_FOLDER, "workflow", "scripts", "validate_dmc_input.py")
BEDMETHYL_TO_CX = os.path.join(REPO_FOLDER, "workflow", "scripts", "bedmethyl_to_cx_report.py")


# Place a cached input at a cache path without copying it: a symlink to the
# user's file is copied as a symlink, a downloaded file is hard-linked (the
# download is temp and may serve several genomes, so it is never moved).
DMC_PLACE = """
        if [[ -L "$src" ]]; then cp -P "$src" "$dst"
        else ln -f "$src" "$dst" 2>/dev/null || cp "$src" "$dst"; fi
"""

rule fetch_dmc_input:
    # The modBAM or bedMethyl: downloaded (URL, public S3), or a link to the
    # user's file. Temp unless keep_dmc_inputs, like the raw reads.
    output:
        maybe_temp(f"{SAMPLES_DIR}/{{uid}}/input.{{ext}}", config.get('keep_dmc_inputs', False))
    wildcard_constraints:
        ext = r"bam|bedmethyl\.gz"
    params:
        kind = lambda wildcards: DMC_KIND[wildcards.uid]
    resources:
        # Where the input is read from, as a resource, not a param: a file
        # moved (or a copy deleted, UID_SOURCE) keeps its UID, and a changed
        # param would refetch it and rerun the sample's dmC chain.
        source = lambda wildcards: UID_SOURCE[wildcards.uid][1]
    log:
        f"{SAMPLES_DIR}/{{uid}}/logs/fetch_dmc.{{ext}}.log"
    conda: CONDA_ENV_MC
    retries: 3
    shell:
        """
        {{
        src="{resources.source}"
        if [[ "$src" == http://* || "$src" == https://* ]]; then
            printf 'Downloading the dmC input from %s\n' "$src"
            # CURL_RETRY (environment_setup.smk): refused connections, cut
            # and stalled transfers are retried, ten times 10 s apart.
            curl --fail --show-error --location --max-redirs 5 {CURL_RETRY} \
                 --connect-timeout 30 --proto '=https,http' \
                 -o "{output}" "$src"
        elif [[ -f "$src" ]]; then
            ln -sfn "$(realpath "$src")" "{output}"
        else
            printf 'Error: dmC input not found: %s\n' "$src"
            exit 1
        fi
        found=$(python "{DMC_VALIDATE}" sniff "{output}")
        if [[ "$found" != "{params.kind}" ]]; then
            printf 'Error: %s is named as a %s but holds a %s; ' "$src" "{params.kind}" "$found"
            printf "dmC inputs must end in .bam (modBAM) or .bed.gz / .bedmethyl.gz (bedMethyl)\n"
            exit 1
        fi
        }} 2>&1 | tee -a "{log}"
        """

MODBAM_DIR = f"{SAMPLES_DIR}/{{uid}}/{{genome}}/{{mdig}}"

rule prepare_modbam:
    # The modBAM on this genome: claimed as it is when its @SQ lines match
    # the reference (names and lengths) and it is coordinate-sorted, sorted
    # into the cache when it is not, else realigned with mm2plus (methylation
    # tags kept). Read counts for the stats file are taken here, while the BAM
    # exists. -I 100G keeps mm2plus's index in one part: over its default 8 Gb
    # (wheat) it aligns to one part at a time and writes a BAM without a header.
    input:
        bam = f"{SAMPLES_DIR}/{{uid}}/input.bam",
        fasta = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa",
        chrom_sizes = f"{GENOMES_DIR}/{{genome}}/chrom.sizes"
    output:
        bam = f"{MODBAM_DIR}/aligned.bam",
        csi = f"{MODBAM_DIR}/aligned.bam.csi",
        counts = f"{MODBAM_DIR}/read_counts.txt"
    wildcard_constraints:
        genome = "[^/]+"
    params:
        preset = lambda wildcards: _settings(wildcards.mdig, "preset")
    log:
        f"{MODBAM_DIR}/logs/prepare.log"
    resources:
        mem_mb = lambda wildcards, input, attempt: step_mem_mb("mm2plus", input.fasta, attempt)
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        python "{DMC_VALIDATE}" modBAM "{input.bam}"
        header=$(samtools view -H "{input.bam}")
        # The BAM's chromosomes against the genome's: how many it has, how many
        # both have, and how many of those have another length (another
        # version of the genome).
        counts=$(printf '%s\n' "$header" | awk -F'\t' '
            NR == FNR {{len[$1] = $2; n_ref++; next}}
            $1 == "@SQ" {{
                for (i = 2; i <= NF; i++) {{
                    if ($i ~ /^SN:/) name = substr($i, 4)
                    if ($i ~ /^LN:/) size = substr($i, 4)
                }}
                n_bam++
                if (name in len) {{shared++; if (size != len[name]) differ++}}
            }}
            END {{print n_bam + 0, shared + 0, differ + 0, n_ref}}' "{input.chrom_sizes}" -)
        read -r n_bam shared differ n_ref <<< "$counts"
        realign=true
        if (( n_bam == 0 )); then
            printf "BAM is unaligned, will align to {wildcards.genome}\n"
        elif (( shared < (n_ref < 5 ? n_ref : 5) )); then
            printf "BAM has $shared of the $n_ref chromosomes of {wildcards.genome}, will realign\n"
        elif (( differ > 0 )); then
            printf "$differ of the $shared chromosomes the BAM shares with {wildcards.genome} have another length, will realign\n"
        else
            realign=false
        fi
        if [[ "$realign" == true ]]; then
            samtools fastq -T MM,ML "{input.bam}" \
                | mm2plus -ax {params.preset} -I 100G -t {threads} -y "{input.fasta}" - \
                | samtools sort -@ {threads} -T "$TMPDIR/align.sort" -o "{output.bam}" -
        elif printf '%s\n' "$header" | awk -F'\t' '$1 == "@HD" {{for (i = 2; i <= NF; i++) if ($i == "SO:coordinate") found = 1}} END {{exit !found}}'; then
            printf "BAM is already aligned to {wildcards.genome} and sorted, using it as it is\n"
            src="{input.bam}" dst="{output.bam}"
            {DMC_PLACE}
        else
            printf "BAM is aligned to {wildcards.genome} but not coordinate-sorted, sorting it\n"
            samtools sort -@ {threads} -T "$TMPDIR/claim.sort" -o "{output.bam}" "{input.bam}"
        fi
        samtools index -c -@ {threads} "{output.bam}" "{output.csi}"
        # total and mapped from the index (no pass over the reads; it counts
        # every record, as samtools view -c does), MAPQ >= 20 in one pass
        read total mapped < <(samtools idxstats "{output.bam}" | awk '{{m += $3; u += $4}} END {{print m + u, m}}')
        q20=$(samtools view -c -q 20 "{output.bam}")
        printf 'total\tmapped\tq20\n%s\t%s\t%s\n' "$total" "$mapped" "$q20" > "{output.counts}"
        }} 2>&1 | tee -a "{log}"
        """

rule summarize_modbam:
    input:
        bam = f"{MODBAM_DIR}/aligned.bam",
        csi = f"{MODBAM_DIR}/aligned.bam.csi"
    output:
        f"{MODBAM_DIR}/summary.txt"
    wildcard_constraints:
        genome = "[^/]+"
    log:
        f"{MODBAM_DIR}/logs/summary.log"
    conda: CONDA_ENV_MC
    shell:
        """
        modkit summary --threads {threads} "{input.bam}" > "{output}" 2> "{log}"
        """

rule pileup_modbam:
    input:
        bam = f"{MODBAM_DIR}/aligned.bam",
        csi = f"{MODBAM_DIR}/aligned.bam.csi",
        fasta = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa"
    output:
        f"{MODBAM_DIR}/{{pdig}}/pileup.bedmethyl.gz"
    wildcard_constraints:
        genome = "[^/]+"
    params:
        # 5mC and 5hmC counted together, or 5mC alone (modkit takes the bare
        # base C only with --combine-mods)
        mods = lambda wildcards: ("--combine-mods --modified-bases C" if _settings(wildcards.pdig, "combine_mods")
                                  else "--modified-bases 5mC"),
        filter_threshold = lambda wildcards: _settings(wildcards.pdig, "filter_threshold")
    log:
        f"{MODBAM_DIR}/{{pdig}}/logs/pileup.log"
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        modkit pileup --threads {threads} --ref "{input.fasta}" {params.mods} \
            --filter-threshold {params.filter_threshold} \
            "{input.bam}" /dev/stdout | pigz -p {threads} > "{output}"
        }} 2>&1 | tee -a "{log}"
        """

rule import_bedmethyl:
    # A pre-computed bedMethyl, checked against this genome's chromosomes,
    # placed as the pileup (compressed if it was not).
    input:
        bedmethyl = f"{SAMPLES_DIR}/{{uid}}/input.bedmethyl.gz",
        chrom_sizes = f"{GENOMES_DIR}/{{genome}}/chrom.sizes"
    output:
        f"{SAMPLES_DIR}/{{uid}}/{{genome}}/{{idig}}/pileup.bedmethyl.gz"
    wildcard_constraints:
        genome = "[^/]+"
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{genome}}/{{idig}}/logs/import.log"
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        python "{DMC_VALIDATE}" bedMethyl "{input.bedmethyl}" "{input.chrom_sizes}"
        if file -bL "{input.bedmethyl}" | grep -q gzip; then
            src="{input.bedmethyl}" dst="{output}"
            {DMC_PLACE}
        else
            pigz -p {threads} -c < "{input.bedmethyl}" > "{output}"
        fi
        }} 2>&1 | tee -a "{log}"
        """

def _dmc_cx_genome(wildcards):
    return _settings(wildcards.cdig, "genome")

rule convert_dmc_cx:
    # bedMethyl -> Bismark's CX report layout, context from the reference,
    # kept to methylation_contexts; stops on a listed context with no
    # covered call (a CpG-only ONT model), naming the setting.
    input:
        pileup = f"{SAMPLES_DIR}/{{pdir}}/pileup.bedmethyl.gz",
        fasta = lambda wildcards: f"{GENOMES_DIR}/{_dmc_cx_genome(wildcards)}/{_dmc_cx_genome(wildcards)}.fa",
        fai = lambda wildcards: f"{GENOMES_DIR}/{_dmc_cx_genome(wildcards)}/{_dmc_cx_genome(wildcards)}.fa.fai"
    output:
        f"{SAMPLES_DIR}/{{pdir}}/{{cdig}}/CX_report.txt.gz"
    params:
        contexts = lambda wildcards: "|".join(_settings(wildcards.cdig, "contexts")),
        # named by its UID, not a Sample_ID (a rename would rerun it) nor the
        # input's path as the sheet spells it (one file has one UID however
        # its path is written, and a respelling would rerun it too)
        label = lambda wildcards: (f"{wildcards.pdir.split('/')[0]} "
                                   "(epicc cache status names its samples)")
    log:
        f"{SAMPLES_DIR}/{{pdir}}/{{cdig}}/logs/convert.log"
    conda: CONDA_ENV_MC
    threads: 1
    shell:
        """
        (
        rm -rf "$(dirname "{output}")"/work.*
        work=$(mktemp -d "$(dirname "{output}")/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        printf "Converting bedMethyl to a CX report, contexts {params.contexts}\n"
        python "{BEDMETHYL_TO_CX}" "{input.pileup}" "{input.fasta}" /dev/stdout \
            "{params.contexts}" "{params.label}" > "$work/cx"
        if [[ "{params.contexts}" != "CG|CHG|CHH" ]]; then
            awk -F'\\t' -v p='^({params.contexts})$' '$6 ~ p' "$work/cx" > "$work/cx.filtered"
            mv "$work/cx.filtered" "$work/cx"
        fi
        # sort takes half of the machine's memory unless told; bytes, not the
        # locale's order, which is several times slower
        LC_ALL=C sort -S "$(({resources.mem_mb} / 2))M" -T "$work" -k1,1 -k2,2n "$work/cx" | pigz -p {threads} > "{output}"
        ) 2>&1 | tee -a "{log}"
        """

# --- sRNA (NEXTflex deduplication, structural-RNA depletion, ShortStack) ----
#
# After the shared download and trimming: NEXTflex deduplication (when
# nextflex_v3_deduplication) once per trimmed read set, in the trim
# directory's nextflex/ (no digest of its own: its one setting, the min
# read length, is in the trim digest),
# shared by every genome; then per genome structural-RNA
# depletion (when structural_rna_classes.filter is not empty) and ShortStack,
# each under its own digest. Each digest names the reads it takes
# (_srna_settings). The read-length tables beside each read set feed
# make_srna_size_stats.

# Read lengths of a FASTQ on stdin (sequence lines), as "length<TAB>count".
SRNA_LENGTHS = r"""awk 'NR % 4 == 2 {n[length($0)]++} END {for (l in n) print l "\t" n[l]}' | sort -n"""

def _srna_reads(wildcards, reads):
    """The FASTQ a depletion or ShortStack digest takes: trimmed,
    deduplicated, or the depletion of that digest."""
    tdir = f"{SAMPLES_DIR}/{wildcards.uid}/{wildcards.tdig}"
    if reads == "trimmed":
        return f"{tdir}/trim__R0.fastq.gz"
    if reads == "deduplicated":
        return f"{tdir}/nextflex/deduplicated.fastq.gz"
    return f"{tdir}/{wildcards.genome}/{reads}/filtered.fastq.gz"

rule count_srna_trimmed_lengths:
    input:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim__R0.fastq.gz"
    output:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim_lengths.txt"
    threads: 1
    shell:
        """
        zcat "{input}" | {SRNA_LENGTHS} > "{output}"
        """

rule deduplicate_srna:
    # NEXTflex v3: its adapters end in 4 random nt on each side of the
    # insert, so two reads with the same sequence, random ends included, are
    # taken as PCR copies of one ligated molecule: keep the first (seqkit
    # rmdup -s, exact; -P, as by default it also takes a read's reverse
    # complement for a copy, which on stranded reads drops real molecules),
    # then cut the random ends and keep inserts of at least the sRNA min read
    # length (fastp applied it to the read with its ends; the insert is 8 nt
    # shorter). The trim digest holds that length, so the tdig directory
    # already changes with it.
    # Collapsing after the cut would merge distinct molecules of an sRNA,
    # and so its count.
    input:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/trim__R0.fastq.gz"
    output:
        reads = maybe_temp(f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/nextflex/deduplicated.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        lengths = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/nextflex/lengths.txt"
    params:
        # At least 1: with fastp's filter off (0), a read of 8 nt or fewer
        # would leave an empty record after the cut. This rule runs only
        # without trimmed_fastqs (nextflex_dedup), where srna_size_settings
        # has checked the value is a whole number.
        min_length = lambda wildcards: max(1, int(_settings(wildcards.tdig, "min_read_length")))
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/nextflex/logs/deduplicate.log"
    conda: CONDA_ENV
    shell:
        """
        (
        dir=$(dirname "{output.reads}")
        rm -rf "$dir"/work.*
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        seqkit rmdup -s -P "{input}" | seqkit subseq -r 5:-5 | seqkit seq -m {params.min_length} > "$work/deduplicated.fastq"
        cat "$work/deduplicated.fastq" | {SRNA_LENGTHS} > "{output.lengths}"
        pigz -p {threads} -c "$work/deduplicated.fastq" > "{output.reads}"
        ) 2>&1 | tee -a "{log}"
        """

rule deplete_structural_rnas:
    # Reads that do not align to the genome's structural RNAs (rRNA, tRNA,
    # snRNA, ...: structural_rna_classes, or the genome's
    # structural_rna_fafile).
    input:
        reads = lambda wildcards: _srna_reads(wildcards, _settings(wildcards.ddig, "reads")),
        index = lambda wildcards: structural_rna_index(wildcards.genome)
    output:
        reads = maybe_temp(f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{ddig}}/filtered.fastq.gz", config.get('keep_trimmed_fastqs', False)),
        lengths = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{ddig}}/lengths.txt"
    wildcard_constraints:
        genome = "[^/]+"
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{ddig}}/logs/deplete.log"
    conda: CONDA_ENV_SRNA
    shell:
        """
        (
        dir=$(dirname "{output.reads}")
        rm -rf "$dir"/work.*
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        if [[ -e "{input.index}/{NO_STRUCTURAL_RNAS}" ]]; then
            # The genome has no structural RNA sequence (no Rfam hit, or none
            # of the classes selected): nothing to deplete.
            printf "WARNING: no structural RNA sequence for {wildcards.genome}: reads of %s not depleted.\\n" "{wildcards.uid}" >&2
            pigz -dcf "{input.reads}" > "$work/filtered.fastq"
        else
            bowtie2 --very-sensitive -p {threads} -x "{input.index}/{wildcards.genome}" -U "{input.reads}" \\
                | samtools view -@ {threads} -f 0x4 | samtools fastq -@ {threads} > "$work/filtered.fastq"
        fi
        cat "$work/filtered.fastq" | {SRNA_LENGTHS} > "{output.lengths}"
        pigz -p {threads} -c "$work/filtered.fastq" > "{output.reads}"
        ) 2>&1 | tee -a "{log}"
        """

# ShortStack 4.1.2 can set its cluster cutoff to 0 reads on a small library
# (shortstack_mincov.py); named in the shell text, like DMC_VALIDATE.
SHORTSTACK_MINCOV = os.path.join(REPO_FOLDER, "workflow", "scripts", "shortstack_mincov.py")

rule map_srna:
    # ShortStack on one library. It names its files and condensed reads
    # after the read file, so that is linked under the UID: nothing in the
    # cache carries a sample name. The joint ShortStack run reads the
    # results-side links (clean__{mapped_name}_condensed.bam), whose names
    # give the Counts.txt columns. Everything else ShortStack writes goes
    # to shortstack/.
    input:
        reads = lambda wildcards: _srna_reads(wildcards, _settings(wildcards.kdig, "reads")),
        fasta = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa",
        indices = lambda wildcards: bt1_indices(wildcards.genome)
    output:
        bam = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/condensed.bam",
        csi = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/condensed.bam.csi",
        results = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/Results.txt"
    wildcard_constraints:
        genome = "[^/]+"
    params:
        options = lambda wildcards: _settings(wildcards.kdig, "options"),
        dn_mirna = lambda wildcards: "--dn_mirna" if _settings(wildcards.kdig, "dn_mirna") else ""
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/logs/shortstack.log"
    resources:
        mem_mb = lambda wildcards, attempt: step_mem_mb("shortstack", _genome_fasta(wildcards.genome), attempt)
    conda: CONDA_ENV_SRNA
    shell:
        """
        (
        dir=$(dirname "{output.bam}")
        rm -rf "$dir"/work.* "$dir/shortstack"
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        ln -s "$(realpath "{input.reads}")" "$work/{wildcards.uid}.fastq.gz"
        printf "\\nMapping to {wildcards.genome} with ShortStack version:\\n"
        ShortStack --version
        # Align, then cluster from the condensed BAM: ShortStack 4.1.2 sets
        # its cluster cutoff to round(mincov x reads / 1e6), 0 under 500,000
        # reads at mincov 1, and then makes whole chromosomes clusters.
        # shortstack_mincov.py counts the reads as ShortStack does and gives
        # the options' --mincov, or the lowest one that makes the cutoff 1.
        ShortStack --readfile "$work/{wildcards.uid}.fastq.gz" --genomefile "{input.fasta}" \\
            --threads {threads} {params.options} --align_only --outdir "$work/out"
        mincov=$(python3 "{SHORTSTACK_MINCOV}" {params.options:q} "$work/out/{wildcards.uid}_condensed.bam")
        ShortStack --bamfile "$work/out/{wildcards.uid}_condensed.bam" --genomefile "{input.fasta}" \\
            --threads {threads} {params.options} {params.dn_mirna} --mincov "$mincov" --outdir "$work/clusters"
        mv "$work/clusters"/* "$work/out"/
        mv "$work/out/{wildcards.uid}_condensed.bam" "{output.bam}"
        mv "$work/out/{wildcards.uid}_condensed.bam.csi" "{output.csi}"
        mv "$work/out/Results.txt" "{output.results}"
        mv "$work/out" "$dir/shortstack"
        ) 2>&1 | tee -a "{log}"
        """

# --- a BAM of the sheet, used as it is ----------------------------------------
#
# A BAM sample (dmC aside) on the "import" route (BAM_ROUTE; aligned_input.py:
# how the route is chosen, what is checked, and where) is fetched once per
# UID, then imported per genome into an import directory that the steps after
# alignment read as they read an alignment directory. On the "reads" route,
# fetch_reads_pe/se take its reads out of the BAM instead, and it goes through
# trimming and alignment as FASTQs do.
#
#   {uid}/aligned_input.bam                  the input: a link or a download (temp)
#   {uid}/{genome}/{gdig}/final.bam(.csi)    ChIP, ATAC, RNA (counts.tab, tracks
#                                            beside it) and sRNA (tagged for
#                                            ShortStack), coordinate-sorted
#   {uid}/{genome}/{gdig}/{kdig}/condensed.bam   sRNA clusters (cluster_srna_bam)
#   {uid}/{genome}/{edig}/final.bam          mC: a Bismark BAM, name-grouped when
#                                            paired, then extract_bismark
#
# The BAM is taken as it is: no MAPQ filter, duplicate marking or removal,
# structural-RNA depletion, nor realignment. The import checks it against the
# genome (header) and the sample (layout, Bismark's tags), so a mismatch stops
# there, before any step reads it.

ALIGNED_INPUT = os.path.join(REPO_FOLDER, "workflow", "scripts", "aligned_input.py")
BAM_IMPORT_DIR = f"{SAMPLES_DIR}/{{uid}}/{{genome}}/{{gdig}}"
BISMARK_IMPORT_DIR = f"{SAMPLES_DIR}/{{uid}}/{{genome}}/{{edig}}"

ALIGNED_INPUT_BAM = f"{SAMPLES_DIR}/{{uid}}/aligned_input.bam"

rule fetch_aligned_input:
    # The aligned BAM: downloaded (URL, public S3), or a link to the user's
    # file. Temp: the import keeps what the later steps read. quickcheck -u:
    # an unaligned BAM is intact, and the import says why it is refused.
    output:
        temp(ALIGNED_INPUT_BAM)
    resources:
        # As a resource, not a param: a moved file keeps its UID (its
        # content), and a changed param would import it again.
        source = lambda wildcards: UID_SOURCE[wildcards.uid][1]
    log:
        f"{SAMPLES_DIR}/{{uid}}/logs/fetch_aligned.log"
    conda: CONDA_ENV
    retries: 3
    shell:
        """
        {{
        src={resources.source:q}
        if [[ "$src" == http://* || "$src" == https://* ]]; then
            printf 'Downloading the aligned input from %s\n' "$src"
            # CURL_RETRY (environment_setup.smk): refused connections, cut
            # and stalled transfers are retried, ten times 10 s apart.
            curl --fail --show-error --location --max-redirs 5 {CURL_RETRY} \
                 --connect-timeout 30 --proto '=https,http' \
                 -o "{output}" "$src"
        elif [[ -f "$src" ]]; then
            ln -sfn "$(realpath "$src")" "{output}"
        else
            printf 'Error: aligned input not found: %s\n' "$src"
            exit 1
        fi
        samtools quickcheck -u -v "{output}"
        }} 2>&1 | tee -a "{log}"
        """

# The checks every import makes (aligned_input.py): the file is an intact BAM
# (-u: an unaligned one passes here, to be refused by the next check with the
# reason), its @SQ lines are the reference's, and its first mapped primary
# records agree with the layout (and carry Bismark's tags, for mC). The script
# reads those records from samtools itself and stops it: no pipe into head,
# whose SIGPIPE pipefail would take for a failure where SIGPIPE is ignored.
IMPORT_CHECKS = """
        samtools quickcheck -u -v "$in"
        samtools view -H "$in" | python3 "{ALIGNED_INPUT}" header "{input.fai}" "{wildcards.uid}"
        python3 "{ALIGNED_INPUT}" records "{params.layout}" "{params.kind}" "{wildcards.uid}" "$in"
        sorted_by=$(samtools view -H "$in" | awk -F'\\t' '$1 == "@HD" {{for (i = 2; i <= NF; i++) if ($i ~ /^SO:/) print substr($i, 4)}}')
"""

rule import_bam:
    # ChIP, ATAC, RNA and sRNA: the BAM, coordinate-sorted and indexed. A
    # BAM already sorted is placed as it is (DMC_PLACE: a link to the user's
    # file, or the download hard-linked); an unsorted BAM or an sRNA BAM is
    # written into the cache. An sRNA BAM gets XW:i:1 on every record and _Cd<n>_1 on every
    # name unless it already has them (a ShortStack BAM): ShortStack and
    # ShortTracks read that as one read per alignment, as they read the BAM
    # without them, while a merge of such BAMs with ShortStack's condensed
    # ones, which the joint run makes, is read as condensed throughout.
    input:
        bam = ALIGNED_INPUT_BAM,
        fai = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa.fai"
    output:
        bam = f"{BAM_IMPORT_DIR}/final.bam",
        csi = f"{BAM_IMPORT_DIR}/final.bam.csi",
        metrics_flag = f"{BAM_IMPORT_DIR}/flagstat.txt"
    wildcard_constraints:
        genome = "[^/]+"
    params:
        kind = lambda wildcards: _settings(wildcards.gdig, "kind"),
        layout = lambda wildcards: _settings(wildcards.gdig, "layout")
    log:
        f"{BAM_IMPORT_DIR}/logs/import.log"
    conda: CONDA_ENV
    shell:
        """
        (
        dir=$(dirname "{output.bam}")
        rm -rf "$dir"/work.*
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        in="{input.bam}"
        """ + IMPORT_CHECKS + """
        if [[ "{params.kind}" == srna ]]; then
            printf "Tagging the alignments for ShortStack (XW:i:1, one read each)\\n"
            samtools view -h "$in" \\
                | awk -F'\\t' -v OFS='\\t' '/^@/ || /\\tXW:i:/ {{print; next}} {{$1 = $1 "_Cd" NR "_1"; print $0, "XW:i:1"}}' \\
                | samtools sort -@ {threads} -T "$work/sort" -o "$work/final.bam" -
            mv "$work/final.bam" "{output.bam}"
        elif [[ "$sorted_by" == coordinate ]]; then
            printf "Aligned to {wildcards.genome} and coordinate-sorted: used as it is\\n"
            src="$in" dst="{output.bam}"
            {DMC_PLACE}
        else
            printf "Sorting by coordinate (was: %s)\\n" "${{sorted_by:-unsorted}}"
            samtools sort -@ {threads} -T "$work/sort" -o "$work/final.bam" "$in"
            mv "$work/final.bam" "{output.bam}"
        fi
        samtools index -c -@ {threads} "{output.bam}" "{output.csi}"
        samtools flagstat -@ {threads} "{output.bam}" > "{output.metrics_flag}"
        ) 2>&1 | tee -a "{log}"
        """

rule import_bismark_bam:
    # mC: a Bismark BAM, which the methylation extractor reads with its
    # mates next to each other, so a paired coordinate-sorted one is sorted
    # by name (the extractor refuses it otherwise, and gives the same calls
    # once it is); any other BAM is placed as it is.
    input:
        bam = ALIGNED_INPUT_BAM,
        fai = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa.fai"
    output:
        bam = f"{BISMARK_IMPORT_DIR}/final.bam",
        metrics_flag = f"{BISMARK_IMPORT_DIR}/flagstat.txt"
    wildcard_constraints:
        genome = "[^/]+"
    params:
        kind = lambda wildcards: _settings(wildcards.edig, "kind"),
        layout = lambda wildcards: _settings(wildcards.edig, "layout")
    log:
        f"{BISMARK_IMPORT_DIR}/logs/import.log"
    conda: CONDA_ENV
    shell:
        """
        (
        dir=$(dirname "{output.bam}")
        rm -rf "$dir"/work.*
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        in="{input.bam}"
        """ + IMPORT_CHECKS + """
        if [[ "{params.layout}" == PE && "$sorted_by" == coordinate ]]; then
            printf "Paired and coordinate-sorted: sorting by name for the extractor\\n"
            samtools sort -n -@ {threads} -T "$work/sort" -o "$work/final.bam" "$in"
            mv "$work/final.bam" "{output.bam}"
        else
            printf "A Bismark BAM of {wildcards.genome}: used as it is\\n"
            src="$in" dst="{output.bam}"
            {DMC_PLACE}
        fi
        samtools flagstat -@ {threads} "{output.bam}" > "{output.metrics_flag}"
        ) 2>&1 | tee -a "{log}"
        """

rule cluster_srna_bam:
    # ShortStack's clusters of an imported sRNA BAM: map_srna's second
    # call, on the import instead of ShortStack's own alignment. The BAM is
    # linked under the UID (ShortStack names its files after it and indexes
    # it in place); the import itself is the condensed BAM the later steps
    # read (hard-linked: same file system), so dispatch_srna_alignment links
    # it as it links map_srna's.
    input:
        bam = f"{BAM_IMPORT_DIR}/final.bam",
        fasta = f"{GENOMES_DIR}/{{genome}}/{{genome}}.fa",
        indices = lambda wildcards: bt1_indices(wildcards.genome)
    output:
        bam = f"{BAM_IMPORT_DIR}/{{kdig}}/condensed.bam",
        csi = f"{BAM_IMPORT_DIR}/{{kdig}}/condensed.bam.csi",
        results = f"{BAM_IMPORT_DIR}/{{kdig}}/Results.txt"
    wildcard_constraints:
        genome = "[^/]+"
    params:
        options = lambda wildcards: _settings(wildcards.kdig, "options"),
        dn_mirna = lambda wildcards: "--dn_mirna" if _settings(wildcards.kdig, "dn_mirna") else ""
    log:
        f"{BAM_IMPORT_DIR}/{{kdig}}/logs/shortstack.log"
    conda: CONDA_ENV_SRNA
    shell:
        """
        (
        dir=$(dirname "{output.bam}")
        rm -rf "$dir"/work.* "$dir/shortstack"
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        ln -s "$(realpath "{input.bam}")" "$work/{wildcards.uid}.bam"
        printf "\\nClustering on {wildcards.genome} with ShortStack version:\\n"
        ShortStack --version
        # the cluster cutoff as map_srna sets it (shortstack_mincov.py)
        mincov=$(python3 "{SHORTSTACK_MINCOV}" {params.options:q} "$work/{wildcards.uid}.bam")
        ShortStack --bamfile "$work/{wildcards.uid}.bam" --genomefile "{input.fasta}" \\
            --threads {threads} {params.options} {params.dn_mirna} --mincov "$mincov" --outdir "$work/out"
        ln -f "{input.bam}" "{output.bam}" 2>/dev/null || cp "{input.bam}" "{output.bam}"
        samtools index -c "{output.bam}" -o "{output.csi}"
        mv "$work/out/Results.txt" "{output.results}"
        mv "$work/out" "$dir/shortstack"
        ) 2>&1 | tee -a "{log}"
        """

rule fastqc_srna_reads:
    # FastQC of the deduplicated or depleted reads (read_qc), copied with
    # the sample's name by copy_read_qc.
    input:
        f"{SAMPLES_DIR}/{{rdir}}/{{kind}}.fastq.gz"
    output:
        f"{SAMPLES_DIR}/{{rdir}}/qc/{{kind}}_fastqc.html"
    wildcard_constraints:
        kind = "deduplicated|filtered",
        rdir = f"{UID_PATTERN}/{TRIM_DIGEST_PATTERN}/(?:nextflex|[^/]+/{DEPLETE_DIGEST_PATTERN})"
    conda: CONDA_ENV
    threads: 1
    shell:
        """
        fastqc --outdir "$(dirname {output})" "{input}"
        """

# --- named copies in the results tree -------------------------------------
#
# The reports a reader opens are copied, not linked, with the sample's names
# in (name_report.py, report_names): the cache knows a sample only by its UID
# and names its files generically, so a FastQC page there is titled
# trim__R1.fastq.gz for every replicate, and fastp's report and the
# alignment reports give cache paths. A copy's path holds the name, so a
# renamed sample gets new copies and reruns nothing in the cache.

# reports/<kind>_<pe|se>__<mapped_name>.txt <- the align directory's file
ALIGN_REPORTS = {"bt2": "align", "star": "align", "markdup": "markdup",
                 "flagstat": "flagstat"}

def _qc_read_name(wildcards, input):
    """The read file a FastQC page names (trim__R1.fastq.gz,
    deduplicated.fastq.gz), and the name that replaces it, with the
    sample's."""
    cached = os.path.basename(input[0])[:-len("_fastqc.html")] + ".fastq.gz"
    named = f"{wildcards.step}__{wildcards.sample_name}__{wildcards.read}.fastq.gz"
    return report_names(wildcards.sample_name, input[0], extra=[(cached, named)])

rule copy_read_qc:
    input:
        lambda wildcards: tree_read_qc(wildcards.sample_name, wildcards.step, wildcards.read)
    output:
        f"{RESULTS_DIR}/{{env}}/reports/{{step}}__{{sample_name}}__{{read}}_fastqc.html"
    wildcard_constraints:
        env = TREE_ENV_PATTERN,
        step = "raw|trim|deduplicated|filtered"
    params:
        names = _qc_read_name
    localrule: True
    shell:
        """
        python3 "{NAME_REPORT}" "{input}" "{output}" {params.names}
        """

rule copy_trim_report:
    input:
        lambda wildcards: f"{tree_trim_dir(wildcards.sample_name)}/trim_{wildcards.layout}.{wildcards.ext}"
    output:
        f"{RESULTS_DIR}/{{env}}/reports/trim_{{layout}}__{{sample_name}}.{{ext}}"
    wildcard_constraints:
        env = TREE_ENV_PATTERN,
        layout = "pe|se",
        ext = "json|html"
    params:
        names = lambda wildcards, input: report_names(wildcards.sample_name, input[0])
    localrule: True
    shell:
        """
        python3 "{NAME_REPORT}" "{input}" "{output}" {params.names}
        """

rule copy_align_report:
    input:
        lambda wildcards: f"{tree_align_dir(wildcards.sample_name)}/{ALIGN_REPORTS[wildcards.kind]}.txt"
    output:
        f"{RESULTS_DIR}/{{env}}/reports/{{kind}}_{{layout}}__{{sample_name}}.txt"
    wildcard_constraints:
        env = TREE_ENV_PATTERN,
        kind = "bt2|star|markdup|flagstat",
        layout = "pe|se"
    params:
        names = lambda wildcards, input: report_names(wildcards.sample_name, input[0])
    localrule: True
    shell:
        """
        python3 "{NAME_REPORT}" "{input}" "{output}" {params.names}
        """
