import shutil
from scripts.deg_inputs import clear_comparison, comparable, edger_samples, srna_counts, write_table

def return_log_smallrna(sample_name, step, size):
    return os.path.join(RESULTS_DIR, "sRNA","logs",f"tmp__{sample_name}__{step}__{size}.log")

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
    filtered_rep_samples = samples[ (samples['env'] == 'sRNA') & (samples['Genome'] == ref_genome) ].copy()
    for _, row in filtered_rep_samples.iterrows():
        mname = row['mapped_name']
        bamfiles.append(f"{RESULTS_DIR}/sRNA/mapped/{mname}/clean__{mname}_condensed.bam")
    
    return bamfiles
    
def srna_libraries(ref_genome):
    """Genome-qualified names of the sRNA libraries mapped to ref_genome."""
    return sorted(samples.loc[(samples['env'] == 'sRNA') & (samples['Genome'] == ref_genome),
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
            f"Unknown target '{wildcards.target_name}': expected 'new_clusters', "
            f"'all_genes', 'protein_coding_genes', a TE target or '{tname}', the "
            "value of srna_target_file_label in the options file"
        )

def srna_region_table(wildcards):
    """The names and coordinates edgeR's tables give the regions of a target:
    the BED file of genes or TEs, else ShortStack's Results.txt, which names
    the regions as its counts do whatever the format of the loci file."""
    if wildcards.target_name in ("new_clusters", config['srna_target_file_label']):
        return (f"{RESULTS_DIR}/sRNA/clusters/{analysis_name}__{wildcards.ref_genome}"
                f"__on_{wildcards.target_name}/Results.txt")
    return define_srna_target_file(wildcards)

def define_final_srna_output(ref_genome):
    analysis = config['full_analysis']
    te_analysis = config['te_analysis']
    analysis_name = config['analysis_name']
    map_files = []
    bigwig_files = []
    qc_files = []
    analysis_files = []
    te_analysis_files = []
    te_target = te_target_for(ref_genome)
    
    filtered_rep_samples = samples[ (samples['env'] == 'sRNA') & (samples['Genome'] == ref_genome) ].copy()
    for _, row in filtered_rep_samples.iterrows():
        sname = row['Sample_ID']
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
        
    filtered_analysis_samples = analysis_samples[ (analysis_samples['env'] == 'sRNA') & (analysis_samples['Genome'] == ref_genome) ].copy()
    for _, row in filtered_analysis_samples.iterrows():
        rep_ids = get_replicate_sample_ids(row['mapped_name'], samples)
        if len(rep_ids) >= 2:
            for size in SRNA_TRACK_SIZES:
                bigwig_files.append(f"{RESULTS_DIR}/sRNA/tracks/{row['mapped_name']}__{size}nt__plus.bw")
                bigwig_files.append(f"{RESULTS_DIR}/sRNA/tracks/{row['mapped_name']}__{size}nt__minus.bw")
    
    if (analysis or te_analysis) and compared(
            filtered_rep_samples, ref_genome, "sRNA", "the differential sRNA clusters are skipped"):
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
        temp(os.path.join(RESULTS_DIR, "logs", "structural_RNA_bt2_index_{ref_genome}_{source}.log"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        if [[ {input.fasta} == *.gz ]]; then
            printf "Fasta of structural RNAs for {wildcards.ref_genome} is gzipped file: %s\n" "{input.fasta}"
            gunzip {input.fasta} -c > {output.temp_fasta}
        else
            printf "Fasta of structural RNAs for {wildcards.ref_genome} is unzipped file: %s\n" "{input.fasta}"
            cp {input.fasta} {output.temp_fasta}
        fi
        mkdir -p "{output.indices}"
        # No sequence line (cmscan found no structural RNA, the class
        # selection kept none, or the genome's own FASTA has none):
        # bowtie2-build fails on such a FASTA, so the index is a marker that
        # deplete_structural_rnas reads as "nothing to deplete". This log is
        # temp; each depletion job's kept log repeats the warning.
        if ! grep -q '^[^>[:space:]]' "{output.temp_fasta}"; then
            printf "WARNING: no structural RNA sequence for {wildcards.ref_genome} in %s: its sRNA reads will not be depleted.\n" "{input.fasta}" >&2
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
        temp(os.path.join(RESULTS_DIR, "logs","bt1_index_{ref_genome}.log"))
    resources:
        mem_mb = lambda wildcards, input, attempt: step_mem_mb("bowtie-build", input.fasta, attempt)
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
        temp(os.path.join(RESULTS_DIR, "logs","large_bt1_index_{ref_genome}.log"))
    resources:
        mem_mb = lambda wildcards, input, attempt: step_mem_mb("bowtie-build", input.fasta, attempt)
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
        # size classes are ShortStack's DicerCall: the Dicer range of
        # shortstack_params, not the track sizes (srna_min/max_size)
        dicer_min = SHORTSTACK_DICER[0],
        dicer_max = SHORTSTACK_DICER[1]
    log:
        temp(return_log_smallrna("{sample_name}", "make_cluster_bedfiles", "all"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        ## To create a bedfile of clusters for Upset plots
        awk -F"\t" -v OFS="\t" -v m={params.dicer_min} -v n={params.dicer_max} 'NR==1 {{for (i=1; i<=NF; i++) {{if ($i=="DicerCall") dicer_col=i; if ($i=="MIRNA") mirna_col=i}}}} NR>1 {{if ($mirna_col=="Y") t="MIRNA"; else if ($dicer_col>=m && $dicer_col<=n) t=$dicer_col"nt"; else t="Others"; print $3, $4-1, $5, t}}' {input.count_file} > {output.cluster_bedfile}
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
        csifile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi"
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
        csifile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi"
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
        csifile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam.csi"
    output:
        filtered_file = temp(f"{RESULTS_DIR}/sRNA/mapped/sized__{{size}}nt__{{sample_name}}.bam"),
        index_file = temp(f"{RESULTS_DIR}/sRNA/mapped/sized__{{size}}nt__{{sample_name}}.bam.csi")
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        size = lambda wildcards: wildcards.size
    log:
        temp(return_log_smallrna("{sample_name}", "filter_size_srna", "{size}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "Filtering only {params.size} nucleotides sRNAs for {params.sample_name}\n"
        samtools view -h -F 4 {input.bamfile} | awk -v n={params.size} '(length($10) == n) || $1 ~ /^@/' | samtools view -bS - > {output.filtered_file}
        samtools index -c -@ {threads} {output.filtered_file}
        }} 2>&1 | tee -a "{log}"
        """

rule merging_srna_replicates:
    input:
        bamfiles = lambda wildcards: [f"{RESULTS_DIR}/sRNA/mapped/sized__{wildcards.size}nt__{sid}.bam"
                                      for sid in get_replicate_sample_ids(wildcards.sample_name, samples)]
    output:
        tempfile = temp(f"{RESULTS_DIR}/sRNA/mapped/temp__{{size}}nt__{{sample_name}}.bam"),
        mergefile = temp(f"{RESULTS_DIR}/sRNA/mapped/merged__{{size}}nt__{{sample_name}}.bam"),
        indexfile = temp(f"{RESULTS_DIR}/sRNA/mapped/merged__{{size}}nt__{{sample_name}}.bam.csi")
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
        samtools index -c -@ {threads} {output.mergefile}
        }} 2>&1 | tee -a "{log}"
        """

# The mapped reads of a condensed BAM: one stands for as many as its XW tag
# says, one without the tag (a BAM not made by ShortStack) for itself.
SRNA_COUNT_READS = """count_reads() {{
            samtools view -F 0x904 "$1" | awk '{{w = 1; for (i = 12; i <= NF; i++) if ($i ~ /^XW:i:/) {{w = substr($i, 6); break}}; n += w}} END {{printf "%.0f\\n", n}}'
        }}
        """

# The two strands of "$work/sized.bam", the mapped reads of one size, as bigwigs
# (track_merged_srna, and track_srna in sample_tracks.smk), in reads per
# million mapped reads of the library, all sizes: "${whole[@]}" are the
# condensed BAMs those reads come from. ShortTracks scales to the BAM it is
# given, a million reads of that size, which hides the loss of a whole size
# class and gives sizes that don't compare; "scale" undoes it.
SRNA_STRAND_TRACKS = SRNA_COUNT_READS + """sized=$(count_reads "$work/sized.bam")
        total=0
        for bam in "${{whole[@]}}"; do
            n=$(count_reads "$bam")
            total=$((total + n))
        done
        scale=$(awk -v s="$sized" -v t="$total" 'BEGIN {{printf "%.10g", (t > 0 ? s / t : 0)}}')
        printf "%s of the %s mapped reads are {wildcards.size}nt long\\n" "$sized" "$total"
        ShortTracks --mode simple --stranded --bamfile "$work/sized.bam"
        # Each strand on its own: ShortTracks writes no bigwig for a strand
        # with no reads at this size, and the other strand may still have
        # some. ShortTracks also writes chromosomes with reads only, so both
        # tracks are re-derived through the padding converter.
        for s in p m; do
            if [[ -f "$work/sized_$s.bw" ]]; then
                bigWigToBedGraph "$work/sized_$s.bw" "$work/$s.raw.bg"
                awk -F"\\t" -v OFS="\\t" -v f="$scale" '{{print $1, $2, $3, $4 * f}}' "$work/$s.raw.bg" > "$work/$s.bg"
            else
                printf "No %s-strand reads at {wildcards.size}nt: all-zero track\n" "$s"
                : > "$work/$s.bg"
            fi
        done
        bash "{BG2BW}" "$work/p.bg" "{input.chrom_sizes}" "$work/plus.bw"
        awk -v OFS="\\t" '{{print $1,$2,$3,-$4}}' "$work/m.bg" > "$work/m_rev.bg"
        if [[ -s "$work/m_rev.bg" ]]; then
            bedSort "$work/m_rev.bg" "$work/m_sort.bg"
        else
            : > "$work/m_sort.bg"
        fi
        bash "{BG2BW}" "$work/m_sort.bg" "{input.chrom_sizes}" "$work/minus.bw"
        mv "$work/plus.bw" "{output.plus}"
        mv "$work/minus.bw" "{output.minus}"
"""

rule track_merged_srna:
    # As track_srna (sample_tracks.smk), from the replicates merged at one size.
    input:
        bam = f"{RESULTS_DIR}/sRNA/mapped/merged__{{size}}nt__{{sample_name}}.bam",
        csi = f"{RESULTS_DIR}/sRNA/mapped/merged__{{size}}nt__{{sample_name}}.bam.csi",
        whole = lambda wildcards: [f"{RESULTS_DIR}/sRNA/mapped/{sid}/clean__{sid}_condensed.bam"
                                   for sid in get_replicate_sample_ids(wildcards.sample_name, samples)],
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['Genome']}/chrom.sizes"
    output:
        plus = f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}nt__plus.bw",
        minus = f"{RESULTS_DIR}/sRNA/tracks/{{sample_name}}__{{size}}nt__minus.bw"
    wildcard_constraints:
        # merged replicates: a replicate's tracks are made in the sample
        # cache (sample_tracks.smk) and linked
        sample_name = MERGED_TRACK_NAME,
        size = r"\d+"
    log:
        temp(return_log_smallrna("{sample_name}", "making_bigwig", "{size}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "Getting stranded coverage for {wildcards.sample_name} {wildcards.size}nt\n"
        ln -s "$(realpath "{input.bam}")" "$TMPDIR/sized.bam"
        ln -s "$(realpath "{input.csi}")" "$TMPDIR/sized.bam.csi"
        work="$TMPDIR"
        whole=({input.whole})
        """ + SRNA_STRAND_TRACKS + """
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
        # track sizes (srna_min/max_size)
        dicer_min = SHORTSTACK_DICER[0],
        dicer_max = SHORTSTACK_DICER[1]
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
            ShortStack --bamfile {input.bamfiles} --genomefile {input.fasta} --threads {threads} --dicermin {params.dicer_min} --dicermax {params.dicer_max} --mincov "$mincov" --outdir "{params.outdir}"
        else
            printf "\nAnalyzing all sRNA samples on {params.ref_genome} limited to {params.target_name} with Shortstack version:\n"
            ShortStack --version
            # ShortStack reads the format of the loci file from its name
            loci="{input.target_file}"
            if [[ "$loci" == *.gz ]]; then
                loci="$TMPDIR/$(basename "$loci" .gz)"
                gzip -dc "{input.target_file}" > "$loci"
            fi
            ShortStack --bamfile {input.bamfiles} --genomefile {input.fasta} --threads {threads} --dicermin {params.dicer_min} --dicermax {params.dicer_max} --locifile "$loci" --outdir "{params.outdir}"
        fi
        if [[ ! -e {output.count_file} ]]; then
            touch {output.count_file}
        fi
        printf "%s\n" {params.libraries} > "{params.outdir}/libraries.txt"
        }} 2>&1 | tee -a "{log}"
        """

rule collect_srna_target_results:
    # The analysis's copy of the shared ShortStack run: its edgeR inputs and
    # outputs live beside it, under the analysis name. Those of an earlier
    # comparison go when the samples are no longer compared: every run with
    # other libraries comes here, a full one that then runs no edgeR included.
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
    run:
        shutil.copyfile(input.count_file, output.count_file)
        results = Path(params.shortstack_dir, "Results.txt")
        if results.exists():
            shutil.copyfile(results, output.results_file)
        else:
            Path(output.results_file).touch()
        if not comparable(samples[(samples['env'] == 'sRNA') & (samples['Genome'] == wildcards.ref_genome)]):
            clear_comparison(RESULTS_DIR, wildcards.analysis_name, wildcards.ref_genome, wildcards.target_name)

rule count_mapped_srna_reads:
    # The library size of srna_deg_options.normalization: mapped_reads, the
    # total the tracks are scaled to.
    input:
        bamfile = f"{RESULTS_DIR}/sRNA/mapped/{{sample_name}}/clean__{{sample_name}}_condensed.bam"
    output:
        temp(f"{RESULTS_DIR}/sRNA/mapped/mapped_reads__{{sample_name}}.txt")
    log:
        temp(return_log_smallrna("{sample_name}", "count_mapped_reads", "all"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        """ + SRNA_COUNT_READS + """count_reads "{input.bamfile}" > "{output}"
        }} 2>&1 | tee -a "{log}"
        """

rule prep_files_for_differential_srna_clusters:
    input:
        count_file = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/Counts.txt",
        mapped_reads = lambda wildcards: [f"{RESULTS_DIR}/sRNA/mapped/mapped_reads__{name}.txt"
                                          for name in srna_libraries(wildcards.ref_genome)] if SRNA_DEG_BY_MAPPED_READS else []
    output:
        srna_samples = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/samples_for_edgeR.txt",
        srna_counts = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/counts_for_edgeR.txt"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome
    log:
        temp(return_log_smallrna("{ref_genome}", "{analysis_name}_prep", "{target_name}"))
    run:
        # The edgeR inputs, as for RNA-seq (deg_inputs.py): ShortStack names
        # its count columns after the merged BAMs, which
        # define_input_for_grouped_analysis builds from mapped_name
        # ('{Sample_ID}__{Genome}'); they are renamed to the Replicate names.
        filtered_samples = samples[ (samples['env'] == 'sRNA') & (samples['Genome'] == params.ref_genome) ]
        sRNA_samples, mapped = edger_samples(filtered_samples)
        if input.mapped_reads:
            reads = {name: int(Path(f).read_text())
                     for name, f in zip(srna_libraries(params.ref_genome), input.mapped_reads)}
            sRNA_samples["Mapped_reads"] = [reads[mapped[r]] for r in sRNA_samples["Replicate"]]
        write_table(sRNA_samples, output.srna_samples)
        write_table(srna_counts(input.count_file, sRNA_samples, mapped), output.srna_counts)

rule call_all_differential_srna_clusters:
    input:
        srna_samples = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/samples_for_edgeR.txt",
        srna_counts = f"{RESULTS_DIR}/sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/counts_for_edgeR.txt"
    output:
        mdsplot = f"{RESULTS_DIR}/combined/plots/MDS_sRNA_{{analysis_name}}_{{ref_genome}}__on_{{target_name}}.pdf",
        touch = f"{RESULTS_DIR}/sRNA/chkpts/calling_differential_sRNA_clusters__{{analysis_name}}__{{ref_genome}}__on_{{target_name}}.done"
    params:
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name,
        region_file = lambda wildcards: srna_region_table(wildcards),
        deg = DEG_ARGS_SRNA
    log:
        temp(return_log_smallrna("{ref_genome}", "{analysis_name}_cluster_degs", "{target_name}"))
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        printf "running edgeR for all samples in {params.ref_genome}\n"
        Rscript "{SCRIPTS_FOLDER}/R_call_srna_DEGs.R" "{input.srna_counts}" "{input.srna_samples}" "{params.analysis_name}" "{params.ref_genome}" "{params.target_name}" "{params.region_file}" "{config[output_dir]}" "{config[genome_dir]}" {params.deg}
        touch {output.touch}
        }} 2>&1 | tee -a "{log}"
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
