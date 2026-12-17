from scripts.deg_inputs import edger_samples, srna_counts

def return_log_smallrna(sample_name, step, size):
    return os.path.join(REPO_FOLDER, RESULTS_DIR,"sRNA","logs",f"tmp__{sample_name}__{step}__{size}.log")

def bt1_indices(ref_genome):
    """ShortStack's Bowtie1 index of a genome: the large index only if
    genomesize is set and above 4 Gb (the small one covers every genome
    under 4 Gb without needing the setting)."""
    genomesize = config["genomes"][ref_genome].get('genomesize', '')
    ext = "ebwtl" if genomesize and float(genomesize) > 4e9 else "ebwt"
    return multiext(f"{GENOMES_DIR}/{ref_genome}/{ref_genome}.fa", f".1.{ext}", f".2.{ext}",
                    f".3.{ext}", f".4.{ext}", f".rev.1.{ext}", f".rev.2.{ext}")

def define_input_for_grouped_analysis(ref_genome):
    bamfiles = []
    filtered_rep_samples = samples[ (samples['env'] == 'sRNA') & (samples['ref_genome'] == ref_genome) ].copy()
    for _, row in filtered_rep_samples.iterrows():
        sname = row['sample_name']
        mname = row['mapped_name']
        bamfiles.append(f"{RESULTS_DIR}/sRNA/mapped/{mname}/clean__{mname}_condensed.bam")
    
    return bamfiles
    
def srna_libraries(ref_genome):
    """Genome-qualified names of the sRNA libraries mapped to ref_genome."""
    return sorted(samples.loc[(samples['env'] == 'sRNA') & (samples['ref_genome'] == ref_genome),
                              'mapped_name'].unique())

def shortstack_dir(ref_genome, target_name):
    """Where ShortStack runs over every sRNA library of ref_genome on a target.

    Keyed on the genome, the target and the set of libraries -- not on the
    analysis name -- so a new analysis name over the same libraries reuses the
    run (epicc output trying other DEG settings), a different set of libraries
    gets a run of its own, and a change to the dicer sizes or the loci file
    reruns it in place (Snakemake's params / input triggers)."""
    return (f"{RESULTS_DIR}/sRNA/shortstack/{ref_genome}__on_{target_name}__"
            f"{sample_set_digest(srna_libraries(ref_genome))}")

def define_srna_target_file(wildcards):
    tname = config['srna_target_file_label']
    if wildcards.target_name == "new_clusters":
        return []
    elif wildcards.target_name == "all_genes":
        return f"{RESULTS_DIR}/combined/bedfiles/{wildcards.ref_genome}__all_genes.bed"
    elif wildcards.target_name == "protein_coding_genes":
        return f"{RESULTS_DIR}/combined/bedfiles/{wildcards.ref_genome}__protein_coding_genes.bed"
    elif te_suffix_from_target(wildcards.target_name) is not None:
        return te_bed_path(GENOMES_DIR, wildcards.ref_genome, te_suffix_from_target(wildcards.target_name))
    elif wildcards.target_name == tname:
        return config['srna_target_file']
    else:
        raise ValueError(   
            f"{wildcards.target_name} does not match possible files." 
            "It can be 'all_genes', 'protein_coding_genes' or the value of "
            "'srna_target_file_name' in the options file"
        )

def define_final_srna_output(ref_genome):
    analysis = config['full_analysis']
    te_analysis = config['te_analysis']
    analysis_name = config['analysis_name']
    map_files = []
    bigwig_files = []
    qc_files = []
    deg_files = []
    analysis_files = []
    te_analysis_files = []
    te_target = te_target_for(ref_genome)
    
    filtered_rep_samples = samples[ (samples['env'] == 'sRNA') & (samples['ref_genome'] == ref_genome) ].copy()
    for _, row in filtered_rep_samples.iterrows():
        sname = row['sample_name']
        mname = row['mapped_name']
        # Size stats are computed from the ALIGNED condensed BAM, not the FASTQ,
        # so they are genome-specific despite sitting beside the QC reports
        # (a BAM used as it is: its mapped reads only,
        # make_srna_size_stats_imported).
        map_files.append(f"{RESULTS_DIR}/sRNA/reports/sizes_stats__{mname}.txt")
        # fastp's trimming report, copied from the sample cache with its
        # name in (copy_trim_report), which a BAM used as it is has none of
        if not bam_input(row):
            map_files += [f"{RESULTS_DIR}/sRNA/reports/trim_se__{sname}.{ext}" for ext in ("json", "html")]
        qc_files += [f for pair in read_qc(row) for f in pair]
        
        for size in SRNA_TRACK_SIZES:
            bigwig_files.append(f"{RESULTS_DIR}/sRNA/tracks/{mname}__{size}nt__plus.bw")
            bigwig_files.append(f"{RESULTS_DIR}/sRNA/tracks/{mname}__{size}nt__minus.bw")
        
    filtered_analysis_samples = analysis_samples[ (analysis_samples['env'] == 'sRNA') & (analysis_samples['ref_genome'] == ref_genome) ].copy()
    for _, row in filtered_analysis_samples.iterrows():
        spname = row['sample_name']
        rep_ids = get_replicate_sample_ids(row['sample_name'], samples)
        if len(rep_ids) >= 2:
            for size in SRNA_TRACK_SIZES:
                bigwig_files.append(f"{RESULTS_DIR}/sRNA/tracks/{row['mapped_name']}__{size}nt__plus.bw")
                bigwig_files.append(f"{RESULTS_DIR}/sRNA/tracks/{row['mapped_name']}__{size}nt__minus.bw")
    
    if len(filtered_analysis_samples) >= 2 and any(len(get_replicate_sample_ids(row['sample_name'], samples)) >= 2 for _, row in filtered_analysis_samples.iterrows()):
        analysis_files.append(f"{RESULTS_DIR}/sRNA/chkpts/calling_differential_sRNA_clusters__{analysis_name}__{ref_genome}__on_new_clusters.done")
        analysis_files.append(f"{RESULTS_DIR}/sRNA/chkpts/calling_differential_sRNA_clusters__{analysis_name}__{ref_genome}__on_all_genes.done")
        te_analysis_files.append(f"{RESULTS_DIR}/sRNA/chkpts/calling_differential_sRNA_clusters__{analysis_name}__{ref_genome}__on_{te_target}.done")
    elif len(filtered_analysis_samples) >= 1:
        analysis_files.append(f"{RESULTS_DIR}/sRNA/clusters/{analysis_name}__{ref_genome}__on_new_clusters/Counts.txt")
        analysis_files.append(f"{RESULTS_DIR}/sRNA/clusters/{analysis_name}__{ref_genome}__on_all_genes/Counts.txt")
        te_analysis_files.append(f"{RESULTS_DIR}/sRNA/clusters/{analysis_name}__{ref_genome}__on_{te_target}/Counts.txt")
    
    results = map_files + bigwig_files

    results += qc_files
        
    if analysis:
        results += analysis_files
   
    if te_analysis:
        results += te_analysis_files

    return results

def get_structural_rna_fasta(wildcards):
    """Resolve structural RNA FASTA: user-provided file or auto-derived via Infernal.

    A user-provided file is used as given; structural_rna_classes applies only
    to the auto-derived one (select_structural_rna_classes).
    """
    if wildcards.source == "fafile":
        return resolve_repo_data(config["genomes"][wildcards.ref_genome]["structural_rna_fafile"])
    return f"{GENOMES_DIR}/structural_RNAs/{wildcards.ref_genome}/{wildcards.source}/structural_rnas_selected.fa"

rule make_bt2_indices_for_structural_RNAs:
    input:
        fasta = get_structural_rna_fasta
    output:
        temp_fasta = temp(f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/{{source}}/temp.fa"),
        indices = directory(f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/{{source}}/structural_rnas_bt2_index")
    wildcard_constraints:
        ref_genome = "[^/]+",
        # structural_rna_source: the genome's own FASTA, or an Rfam release
        source = r"fafile|rfam_\d+\.\d+"
    log:
        temp(os.path.join(REPO_FOLDER, RESULTS_DIR, "logs", "structural_RNA_bt2_index_{ref_genome}_{source}.log"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        if [[ {input.fasta} == *.gz ]]; then
            printf "Fasta of structural RNAs for {wildcards.ref_genome} is gzipped file: {input.fasta}\n"
            gunzip {input.fasta} -c > {output.temp_fasta}
        else
            printf "Fasta of structural RNAs for {wildcards.ref_genome} is unzipped file: {input.fasta}\n"
            cp {input.fasta} {output.temp_fasta}
        fi
        mkdir -p "{output.indices}"
        # No sequence line (cmscan found no structural RNA, the class
        # selection kept none, or the genome's own FASTA has none):
        # bowtie2-build fails on such a FASTA, so the index is a marker that
        # deplete_structural_rnas reads as "nothing to deplete". This log is
        # temp; each depletion job's kept log repeats the warning.
        if ! grep -q '^[^>[:space:]]' "{output.temp_fasta}"; then
            printf "WARNING: no structural RNA sequence for {wildcards.ref_genome} in {input.fasta}: its sRNA reads will not be depleted.\n" >&2
            touch "{output.indices}/{NO_STRUCTURAL_RNAS}"
        else
            printf "\nBuilding Bowtie2 index for {wildcards.ref_genome}\n"
            bowtie2-build --threads {threads} "{output.temp_fasta}" "{output.indices}/{wildcards.ref_genome}"
        fi
        }} 2>&1 | tee -a "{log}"
        """

rule make_bowtie1_indices:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa"
    output:
        indices = multiext(f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa", ".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt")
    log:
        temp(os.path.join(REPO_FOLDER, RESULTS_DIR,"logs","bt1_index_{ref_genome}.log"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "\nMaking Bowtie1 indices for {wildcards.ref_genome}\n"
        bowtie-build {input.fasta} {input.fasta}
        }} 2>&1 | tee -a "{log}"
        """

rule make_bowtie1_indices_large:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa"
    output:
        indices = multiext(f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa", ".1.ebwtl", ".2.ebwtl", ".3.ebwtl", ".4.ebwtl", ".rev.1.ebwtl", ".rev.2.ebwtl")
    log:
        temp(os.path.join(REPO_FOLDER, RESULTS_DIR,"logs","large_bt1_index_{ref_genome}.log"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "\nMaking large Bowtie1 indices for {wildcards.ref_genome}\n"
        bowtie-build {input.fasta} {input.fasta}
        }} 2>&1 | tee -a "{log}"
        """
        
rule dispatch_srna_alignment:
    # The library's ShortStack alignment and clusters (map_srna, in the
    # sample cache), linked under its mapped_name, where the size filter,
    # cluster beds, stats and the joint ShortStack run read them. The joint
    # run names its Counts.txt columns after these links. The rest of
    # ShortStack's output (de novo miRNAs in MIRNAs/, Results.gff3, the
    # strucVis plots; files named after the UID) is linked as shortstack/:
    # map_srna always leaves that directory, but it is not declared, as a
    # directory output that is a link would be rmtree'd by Snakemake.
    input:
        bam = lambda wildcards: f"{srna_dirs(wildcards.sample_name)['kdir']}/condensed.bam",
        csi = lambda wildcards: f"{srna_dirs(wildcards.sample_name)['kdir']}/condensed.bam.csi",
        results = lambda wildcards: f"{srna_dirs(wildcards.sample_name)['kdir']}/Results.txt",
        log = lambda wildcards: f"{srna_dirs(wildcards.sample_name)['kdir']}/logs/shortstack.log"
    output:
        bam = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam",
        csi = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi",
        results = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/Results.txt",
        # ShortStack's log, which names its files after the UID, copied with
        # the sample's name in (name_report.py)
        log = f"{RESULTS_DIR}/sRNA/logs/shortstack__{{sample_name}}.log",
        touch_file = f"{RESULTS_DIR}/sRNA/chkpts/map_sRNA__{{sample_name}}.done"
    params:
        target = _rel_link,
        names = lambda wildcards, input: report_names(wildcards.sample_name, input.log),
        shortstack = lambda wildcards, output: os.path.relpath(
            f"{srna_dirs(wildcards.sample_name)['kdir']}/shortstack",
            os.path.dirname(output.results))
    localrule: True
    shell:
        """
        targets=({params.target})
        ln -sfn "${{targets[0]}}" "{output.bam}"
        ln -sfn "${{targets[1]}}" "{output.csi}"
        ln -sfn "${{targets[2]}}" "{output.results}"
        ln -sfn "{params.shortstack}" "$(dirname "{output.results}")/shortstack"
        python3 "{NAME_REPORT}" "{input.log}" "{output.log}" {params.names}
        touch "{output.touch_file}"
        """

rule make_cluster_bedfiles:
    input:
        count_file = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/Results.txt"
    output:
        cluster_bedfile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clusters.bed"
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        # size classes are ShortStack's DicerCall, so the Dicer range of
        # shortstack_params, not the track sizes (srna_min/max_size). The
        # param names are kept so the shell text, and so the code rerun
        # trigger, are unchanged.
        srna_min = SHORTSTACK_DICER[0],
        srna_max = SHORTSTACK_DICER[1]
    log:
        temp(return_log_smallrna("{sample_name}", "make_cluster_bedfiles", "all"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        ## To create a bedfile of clusters for Upset plots
        awk -v OFS="\t" -v m={params.srna_min} -v n={params.srna_max} 'NR==1 {{for (i=1; i<=NF; i++) {{if ($i=="DicerCall") dicer_col=i; if ($i=="MIRNA") mirna_col=i}}}} NR>1 {{if ($mirna_col=="Y") t="MIRNA"; else if ($dicer_col>=m && $dicer_col<=n) t=$dicer_col"nt"; else t="Others"; print $3, $4-1, $5, t}}' {input.count_file} > {output.cluster_bedfile}
        }} 2>&1 | tee -a "{log}"
        """
        
def srna_size_stats_inputs(wildcards):
    """The read-length tables make_srna_size_stats folds in, from the sample
    cache: trimmed reads always, deduplicated (NEXTflex) and depleted reads
    when those steps are on."""
    d = srna_dirs(wildcards.sample_name)
    tables = {"trimmed": f"{d['tdir']}/trim_lengths.txt"}
    if NEXTFLEX_DEDUP:
        tables["deduplicated"] = f"{d['tdir']}/nextflex/lengths.txt"
    if d["ddir"]:
        tables["filtered"] = f"{d['ddir']}/lengths.txt"
    return tables

rule make_srna_size_stats:
    input:
        unpack(srna_size_stats_inputs),
        bamfile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam",
        baifile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi"
    output:
        report = f"{RESULTS_DIR}/sRNA/reports/sizes_stats__{{sample_name}}.txt"
    wildcard_constraints:
        # a BAM used as it is has no read-length tables
        # (make_srna_size_stats_imported)
        sample_name = NOT_IMPORTED_NAME_WC
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        nextflex = "true" if NEXTFLEX_DEDUP else "false",
        # deduplicate_srna's insert cutoff: the sRNA min read length, at least
        # 1. Read only when NEXTflex runs, which is never with trimmed_fastqs
        # (nextflex_dedup), and srna_size_settings checks it as a whole number
        # on every run without trimmed_fastqs.
        min_length = lambda wildcards: max(1, int(trimming_setting(config, "min_read_length", "sRNA", "sRNA"))) if NEXTFLEX_DEDUP else 1,
        deduplicated = lambda wildcards, input: input.get("deduplicated", ""),
        filtered = lambda wildcards, input: input.get("filtered", "")
    log:
        temp(return_log_smallrna("{sample_name}", "make_srna_stats", "all"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "\nGetting stats for {params.sample_name}\n"
        printf "Sample\tType\tSize\tCount\n" > {output.report}
        # Each table is "length<TAB>count" for one read set (sample_tree.smk);
        # every row is labelled with this sample's mapped name, so the plot
        # keeps one series per mapped sample.
        label() {{ awk -F"\t" -v OFS="\t" -v n={params.sample_name} -v t="$1" '{{print n, t, $1, $2}}'; }}
        if [[ -n "{params.deduplicated}" ]]; then
            label deduplicated < "{params.deduplicated}" >> "{output.report}"
        fi
        if [[ "{params.nextflex}" == true ]]; then
            # NEXTflex reads still carry their 4-nt random adapters on both
            # ends: count them at their insert length, at least the min read
            # length, as deduplicate_srna keeps them.
            awk -F"\t" -v OFS="\t" -v m={params.min_length} '$1 - 8 >= m {{print $1 - 8, $2}}' "{input.trimmed}" | label trimmed >> "{output.report}"
        else
            label trimmed < "{input.trimmed}" >> "{output.report}"
        fi
        if [[ -n "{params.filtered}" ]]; then
            label filtered < "{params.filtered}" >> "{output.report}"
        fi
        samtools view {input.bamfile} | awk '$2==0 || $2==16 {{print length($10)"_"$1}}' | sort -u | awk -F'_' '{{print $1,$NF}}' | sort -n | awk -v OFS="\t" -v n={params.sample_name} '{{sum[$1]+=$2}} END {{for (i in sum) print n,"mapped",i,sum[i]}}' >> "{output.report}"
        }} 2>&1 | tee -a "{log}"
        """

rule make_srna_size_stats_imported:
    # The size stats of an sRNA replicate whose BAM is used as it is: its
    # reads by size, every primary record (unmapped ones included) as
    # "trimmed", the reads it went in with, and the mapped ones as "mapped",
    # so the plot shows its unmapped reads. Reads are counted as
    # make_srna_size_stats counts them: one per record of the tagged import,
    # or a ShortStack BAM's counts through its _Cd<n>_<count> names.
    # prepping_srna_sizes_stats marks the sample pre-aligned.
    input:
        bamfile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam",
        baifile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi"
    output:
        report = f"{RESULTS_DIR}/sRNA/reports/sizes_stats__{{sample_name}}.txt"
    wildcard_constraints:
        sample_name = IMPORTED_NAME_WC
    params:
        sample_name = lambda wildcards: wildcards.sample_name
    log:
        temp(return_log_smallrna("{sample_name}", "make_srna_stats", "all"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "Sample\tType\tSize\tCount\n" > {output.report}
        # size_unmapped(0/1)_name, once per read placed several times; the
        # count is the name's last field
        samtools view -F 0x900 {input.bamfile} | awk '{{print length($10) "_" int($2 / 4) % 2 "_" $1}}' | sort -u \
            | awk -F'_' -v OFS="\t" -v n={params.sample_name} '{{all[$1] += $NF; if ($2 == 0) mapped[$1] += $NF}}
                  END {{for (i in all) print n, "trimmed", i, all[i]; for (i in mapped) print n, "mapped", i, mapped[i]}}' \
            | sort -k2,2 -k3,3n >> "{output.report}"
        }} 2>&1 | tee -a "{log}"
        """

rule filter_size_srna_sample:
    input:
        bamfile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam",
        baifile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi"
    output:
        filtered_file = temp(f"{RESULTS_DIR}/sRNA/mapped/sized__{{size}}nt__{{sample_name}}.bam"),
        index_file = temp(f"{RESULTS_DIR}/sRNA/mapped/sized__{{size}}nt__{{sample_name}}.bam.bai")
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        size = lambda wildcards: wildcards.size
    log:
        temp(return_log_smallrna("{sample_name}", "filter_size_srna", "{size}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "Filtering only {params.size} nucleotides sRNAs for {params.sample_name}\n"
        samtools view -h {input.bamfile} | awk -v n={params.size} '(length($10) == n) || $1 ~ /^@/' | samtools view -bS - > {output.filtered_file}
        samtools index -@ {threads} {output.filtered_file}
        }} 2>&1 | tee -a "{log}"
        """

rule merging_srna_replicates:
    input:
        bamfiles = lambda wildcards: [f"{RESULTS_DIR}/sRNA/mapped/sized__{wildcards.size}nt__{sid}.bam"
                                      for sid in get_replicate_sample_ids(wildcards.sample_name, samples)]
    output:
        tempfile = temp(f"{RESULTS_DIR}/sRNA/mapped/temp__{{size}}nt__{{sample_name}}.bam"),
        mergefile = temp(f"{RESULTS_DIR}/sRNA/mapped/merged__{{size}}nt__{{sample_name}}.bam"),
        indexfile = temp(f"{RESULTS_DIR}/sRNA/mapped/merged__{{size}}nt__{{sample_name}}.bam.bai")
    params:
        sname = lambda wildcards: wildcards.sample_name,
        size = lambda wildcards: wildcards.size
    log:
        temp(return_log_smallrna("{sample_name}", "merging_srna_reps", "{size}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "\nMerging replicates of {params.sname} {params.size}\n"
        samtools merge -@ {threads} {output.tempfile} {input.bamfiles}
        samtools sort -@ {threads} -T "$TMPDIR/merge.sort" -o {output.mergefile} {output.tempfile}
        samtools index -@ {threads} {output.mergefile}
        }} 2>&1 | tee -a "{log}"
        """

rule track_merged_srna:
    input: 
        bamfile = lambda wildcards: f"{RESULTS_DIR}/sRNA/mapped/{'merged' if parse_sample_name(wildcards.sample_name)['replicate'] == 'merged' else 'sized'}__{wildcards.size}nt__{wildcards.sample_name}.bam",
        baifile = lambda wildcards: f"{RESULTS_DIR}/sRNA/mapped/{'merged' if parse_sample_name(wildcards.sample_name)['replicate'] == 'merged' else 'sized'}__{wildcards.size}nt__{wildcards.sample_name}.bam.bai",
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['ref_genome']}/chrom.sizes"
    output:
        temp_folder = temp(directory(f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}")),
        temp_minus = temp(f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}/{{sample_name}}__{{size}}nt__minus.bg"),
        temp_minus_rev = temp(f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}/{{sample_name}}__{{size}}nt__minus_rev.bg"),
        temp_minus_sort = temp(f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}/{{sample_name}}__{{size}}nt__minus_sort.bg"),
        bw_plus = f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}nt__plus.bw",
        bw_minus = f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}nt__minus.bw"
    wildcard_constraints:
        # merged replicates: a replicate's tracks are made in the sample
        # cache (sample_tracks.smk) and linked
        sample_name = MERGED_TRACK_NAME,
        size = r"\d+"
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        size = lambda wildcards: wildcards.size,
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        bg2bw = os.path.join(REPO_FOLDER, "workflow", "scripts", "bedgraph_to_bigwig.sh")
    log:
        temp(return_log_smallrna("{sample_name}", "making_bigiwig", "{size}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "Getting stranded coverage for {params.sample_name} {params.size}nt\n"
        input_bamfile="{input.bamfile}"
        basename=${{input_bamfile%.bam}}
        ShortTracks --mode simple --stranded --bamfile {input.bamfile}

        # Handle empty wig files (zero reads at this size) — create empty bigwigs
        if [[ ! -f "${{basename}}_p.bw" ]]; then
            printf "No plus-strand reads at {params.size}nt — creating empty bigwig\n"
            touch {output.temp_minus}
            touch {output.temp_minus_rev}
            touch {output.temp_minus_sort}
            # An empty bedGraph converts to an all-zero track spanning every
            # chromosome, which computeMatrix can still query.
            bash "{params.bg2bw}" {output.temp_minus_sort} {input.chrom_sizes} {output.bw_plus}
            cp {output.bw_plus} {output.bw_minus}
        else
            # ShortTracks writes the plus-strand bigwig itself, so re-derive it
            # through the padding converter: chromosomes with no reads at this
            # size are otherwise missing from the header and make deeptools 4
            # abort on any region that lands there.
            bigWigToBedGraph ${{basename}}_p.bw "${{basename}}_p.bg"
            bash "{params.bg2bw}" "${{basename}}_p.bg" {input.chrom_sizes} {output.bw_plus}
            rm -f "${{basename}}_p.bg"
            printf "Inverting minus strand (back to positive values)\n"
            bigWigToBedGraph ${{basename}}_m.bw {output.temp_minus}
            awk -v OFS="\t" '{{print $1,$2,$3,-$4}}' {output.temp_minus} > {output.temp_minus_rev}
            bedSort {output.temp_minus_rev} {output.temp_minus_sort}
            bash "{params.bg2bw}" {output.temp_minus_sort} {input.chrom_sizes} {output.bw_minus}
        fi
        rm -f ${{basename}}_m*
        rm -f ${{basename}}_p*
        }} 2>&1 | tee -a "{log}"
        """

rule analyze_all_srna_samples_on_target_file:
    input:
        bamfiles = lambda wildcards: define_input_for_grouped_analysis(wildcards.ref_genome),
        fasta = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/{wildcards.ref_genome}.fa",
        target_file = lambda wildcards: define_srna_target_file(wildcards)
    output:
        count_file = f"{RESULTS_DIR}/sRNA/shortstack/{{ref_genome}}__on_{{target_name}}__{{sample_set}}/Counts.txt"
    wildcard_constraints:
        ref_genome = r"[^/]+",
        sample_set = r"[0-9a-f]{10}"
    params:
        outdir = lambda wildcards, output: os.path.dirname(output.count_file),
        libraries = lambda wildcards: srna_libraries(wildcards.ref_genome),
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name,
        # the per-sample runs' Dicer range (shortstack_params), not the
        # track sizes (srna_min/max_size). The param names are kept so the
        # shell text, and so the code rerun trigger, are unchanged.
        srna_min = SHORTSTACK_DICER[0],
        srna_max = SHORTSTACK_DICER[1]
    log:
        temp(return_log_smallrna("{ref_genome}", "shortstack_{sample_set}", "{target_name}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        rm -rf "{params.outdir}"
        if [[ "{params.target_name}" == "new_clusters" ]]; then
            printf "\nAnalyzing all sRNA samples on {params.ref_genome} with Shortstack version:\n"
            ShortStack --version
            # ShortStack's cluster cutoff, round(mincov x reads / 1e6), is 0
            # under 500,000 reads in all: whole chromosomes would be clusters.
            # shortstack_mincov.py gives the lowest --mincov that makes it 1
            # in that case, else ShortStack's default (as map_srna does).
            mincov=$(python3 "{SHORTSTACK_MINCOV}" "" {input.bamfiles})
            ShortStack --bamfile {input.bamfiles} --genomefile {input.fasta} --threads {threads} --dicermin {params.srna_min} --dicermax {params.srna_max} --mincov "$mincov" --outdir "{params.outdir}"
        else
            printf "\nAnalyzing all sRNA samples on {params.ref_genome} limited to {params.target_name} with Shortstack version:\n"
            ShortStack --version
            ShortStack --bamfile {input.bamfiles} --genomefile {input.fasta} --threads {threads} --dicermin {params.srna_min} --dicermax {params.srna_max} --locifile {input.target_file} --outdir "{params.outdir}"
        fi
        if [[ ! -e {output.count_file} ]]; then
            touch {output.count_file}
        fi
        printf "%s\n" {params.libraries} > "{params.outdir}/libraries.txt"
        }} 2>&1 | tee -a "{log}"
        """

rule collect_srna_target_results:
    # The analysis's copy of the shared ShortStack run: its edgeR inputs and
    # outputs live beside it, under the analysis name.
    input:
        count_file = lambda wildcards: f"{shortstack_dir(wildcards.ref_genome, wildcards.target_name)}/Counts.txt"
    output:
        count_file = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/Counts.txt",
        results_file = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/Results.txt"
    wildcard_constraints:
        ref_genome = r"[^/]+"
    params:
        shortstack_dir = lambda wildcards, input: os.path.dirname(input.count_file)
    log:
        temp(return_log_smallrna("{ref_genome}", "{analysis_name}_collect", "{target_name}"))
    shell:
        """
        {{
        cp "{input.count_file}" "{output.count_file}"
        if [[ -e "{params.shortstack_dir}/Results.txt" ]]; then
            cp "{params.shortstack_dir}/Results.txt" "{output.results_file}"
        else
            touch "{output.results_file}"
        fi
        }} 2>&1 | tee -a "{log}"
        """

rule prep_files_for_differential_srna_clusters:
    input: 
        count_file = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/Counts.txt"        
    output:
        srna_samples = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/samples_for_edgeR.txt",
        srna_counts = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/counts_for_edgeR.txt"
    params:
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name
    log:
        temp(return_log_smallrna("{ref_genome}", "{analysis_name}_prep", "{target_name}"))
    run:
        # The edgeR inputs, as for RNA-seq (deg_inputs.py): ShortStack names
        # its count columns after the merged BAMs, which
        # define_input_for_grouped_analysis builds from mapped_name
        # ('{Sample_ID}__{Genome}'); they are renamed to the Replicate names.
        filtered_samples = samples[ (samples['env'] == 'sRNA') & (samples['ref_genome'] == params.ref_genome) ]
        sRNA_samples, mapped = edger_samples(filtered_samples)
        sRNA_samples.to_csv(output.srna_samples, sep="\t", index=False)
        srna_counts(input.count_file, sRNA_samples, mapped).to_csv(output.srna_counts, sep="\t", index=False)

rule call_all_differential_srna_clusters:
    input:
        srna_samples = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/samples_for_edgeR.txt",
        srna_counts = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/counts_for_edgeR.txt"
    output:
        mdsplot = f"{RESULTS_DIR}/combined/plots/MDS_sRNA_{{analysis_name}}_{{ref_genome}}__on_{{target_name}}.pdf",
        touch = f"{RESULTS_DIR}/sRNA/chkpts/calling_differential_sRNA_clusters__{{analysis_name}}__{{ref_genome}}__on_{{target_name}}.done"
    params:
        script = os.path.join(REPO_FOLDER,"workflow","scripts","R_call_srna_DEGs.R"),
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name,
        region_file = lambda wildcards: f"{RESULTS_DIR}/sRNA/clusters/{analysis_name}__{wildcards.ref_genome}__on_{wildcards.target_name}/Results.txt" if define_srna_target_file(wildcards) == [] else define_srna_target_file(wildcards),
        deg = DEG_ARGS_SRNA
    log:
        temp(return_log_smallrna("{ref_genome}", "{analysis_name}_cluster_degs", "{target_name}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        printf "running edgeR for all samples in {params.ref_genome}\n"
        Rscript "{params.script}" "{input.srna_counts}" "{input.srna_samples}" "{params.analysis_name}" "{params.ref_genome}" "{params.target_name}" "{params.region_file}" "{config[output_dir]}" "{config[genome_dir]}" {params.deg}
        touch {output.touch}
        """

rule all_srna:
    input:
        final = lambda wildcards: define_final_srna_output(wildcards.ref_genome)
    output:
        touch = f"{RESULTS_DIR}/sRNA/chkpts/sRNA_analysis__{{analysis_name}}__{{ref_genome}}.done"
    localrule: True
    shell:
        """
        touch {output.touch}
        """
