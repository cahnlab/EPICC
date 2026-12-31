from scripts.deg_inputs import clear_comparison, comparable, edger_samples, rna_tables, write_table

_NO_REPLICATES = set()

def compared(rows, ref_genome, assay, skipped):
    """Whether the samples of `rows`, the libraries of one assay on one genome,
    are compared with edgeR in a full run. Several samples without a replicate
    are not, and the run says so once."""
    if comparable(rows):
        return True
    if (rows['levels_label'].nunique() >= 2 and workflow.is_main_process
            and (assay, ref_genome) not in _NO_REPLICATES):
        _NO_REPLICATES.add((assay, ref_genome))
        print(f"WARNING: no {assay} sample on {ref_genome} has a replicate, and edgeR needs one to compare "
              f"samples: {skipped}. To have them, add a second replicate of at least one sample: a row with "
              "the same Levels and another Replicate_ID.", file=sys.stderr)
    return False

def return_log_rna(sample_name, step, paired):
    return os.path.join(RESULTS_DIR, "RNA","logs",f"tmp__{sample_name}__{step}__{paired}.log")

def define_RNA_input_for_degs(ref_genome):
    filtered_samples = samples[(samples['Assay'] == 'RNAseq') & (samples['Genome'] == ref_genome)]
    # Per-replicate counts come out of alignment, so they carry the genome.
    return [f"{RESULTS_DIR}/RNA/DEG/counts__{mname}.tab" for mname in filtered_samples['mapped_name']]

def define_rnaseq_target_file(wildcards):
    tname = config['rnaseq_target_file_label']
    if wildcards.target_name == tname:
        return config['rnaseq_target_file']
    elif wildcards.target_name == "unique_DEGs":
        return f"{RESULTS_DIR}/RNA/DEG/unique_DEGs__{wildcards.analysis_name}__{wildcards.ref_genome}.txt"
    else:
        raise ValueError(
            f"Unknown target '{wildcards.target_name}': expected 'unique_DEGs' or "
            f"'{tname}', the value of rnaseq_target_file_label in the options file"
        )

def define_rnaseq_background_file(wildcards):
    tname = config['rnaseq_target_file_label']
    bgfile = config['rnaseq_background_file']
    if wildcards.target_name == "unique_DEGs":
        return f"{RESULTS_DIR}/RNA/DEG/counts__{wildcards.analysis_name}__{wildcards.ref_genome}.txt"
    elif wildcards.target_name == tname and os.path.exists(bgfile):
        return config['rnaseq_background_file']
    else:
        return f"{RESULTS_DIR}/combined/bedfiles/{wildcards.ref_genome}__all_genes.bed"

def go_setting(ref_genome, field):
    """A setting of the genome's entry that the GO analysis needs. Checked here
    too: check_genome_config looks at them only with GO on, and `epicc output
    --plot-type go` runs without."""
    entry = config["genomes"][ref_genome]
    missing = [f for f in ("genus", "species", "gaf_file", "gene_info_file") if not entry.get(f)]
    if missing:
        sys.exit(f"Error: a GO analysis on {ref_genome} needs {', '.join(missing)}: add "
                 f"{'it' if len(missing) == 1 else 'them'} under genomes: {ref_genome}: in the options file.")
    problem = go_name_problem(str(entry[field])) if field in ("genus", "species") else None
    if problem:
        sys.exit(f"Error: genomes.{ref_genome}.{field} {entry[field]!r} {problem}")
    return entry[field]

def get_go_database(ref_genome):
    species = go_setting(ref_genome, 'species')
    genus = go_setting(ref_genome, 'genus')
    return f"{GENOMES_DIR}/{ref_genome}/GO/org.{genus[0]}{species}.eg.db"

def rampage_controls(sample_name):
    """The BAM names (without .bam) of the RNA-seq a RAMPAGE sample is compared with."""
    controls = rampage_control_bams(sample_name, samples)
    if not controls:
        raise ValueError(f"RAMPAGE sample '{sample_name}' has no RNA-seq sample to call its TSS against: "
                         "name one in its Control column")
    return controls

def define_final_rna_output(ref_genome):
    analysis = config['full_analysis']
    analysis_name = config['analysis_name']
    go_analysis = config['GO']
    map_files = []
    bigwig_files = []
    qc_files = []
    deg_files = []
    tss_files = []
    filtered_rep_samples = samples[(samples['env'] == 'RNA') & (samples['Genome'] == ref_genome)].copy()

    for _, row in filtered_rep_samples.iterrows():
        mname = row['mapped_name']
        qc_files += [f for pair in read_qc(row) for f in pair]
        paired = row['Read_layout']
        # mapping stats come from the trimming and STAR reports, which an
        # aligned BAM has none of
        if not bam_input(row):
            map_files.append(f"{RESULTS_DIR}/RNA/logs/process_rna_{paired.lower()}_sample__{mname}.log")
        map_files += imported_bam_reports(row)
        # the BAM link (and its LINKED marker, which keep_final_bams: false
        # needs to release the cached BAM): tracks and counts read the cache,
        # so nothing else asks for it unless the replicate is merged
        map_files.append(f"{RESULTS_DIR}/RNA/chkpts/map_RNA__{mname}.done")

        strand = config['rna_tracks'][row['Assay']]['strandedness']
        if strand == "unstranded":
            bigwig_files.append(f"{RESULTS_DIR}/RNA/tracks/{mname}__unstranded.bw")
        else:
            bigwig_files.append(f"{RESULTS_DIR}/RNA/tracks/{mname}__plus.bw")
            bigwig_files.append(f"{RESULTS_DIR}/RNA/tracks/{mname}__minus.bw")

    filtered_analysis_samples = analysis_samples[(analysis_samples['env'] == 'RNA') & (analysis_samples['Genome'] == ref_genome)].copy()
    for _, row in filtered_analysis_samples.iterrows():
        strand = config['rna_tracks'][row['Assay']]['strandedness']
        akey = build_analysis_key(row)
        if len(analysis_to_replicates.get(akey, [])) >= 2:
            aname = row['mapped_name']
            if strand == "unstranded":
                bigwig_files.append(f"{RESULTS_DIR}/RNA/tracks/{aname}__unstranded.bw")
            else:
                bigwig_files.append(f"{RESULTS_DIR}/RNA/tracks/{aname}__plus.bw")
                bigwig_files.append(f"{RESULTS_DIR}/RNA/tracks/{aname}__minus.bw")

    filtered_samples2 = samples[(samples['Assay'] == 'RNAseq') & (samples['Genome'] == ref_genome)].copy()
    if len(filtered_samples2):
        deg_files.append(f"{RESULTS_DIR}/RNA/DEG/genes_rpkm__{analysis_name}__{ref_genome}.txt")
    if analysis and compared(filtered_samples2, ref_genome, "RNAseq",
                             "the differentially expressed genes, their plots and their GO analysis are skipped"):
        deg_files.append(f"{RESULTS_DIR}/RNA/chkpts/calling_DEGs__{analysis_name}__{ref_genome}.done")
        deg_files.append(f"{RESULTS_DIR}/RNA/plots/plot_expression__{analysis_name}__{ref_genome}__unique_DEGs.pdf")

        if go_analysis:
            deg_files.append(f"{RESULTS_DIR}/RNA/GO/TopGO__{analysis_name}__{ref_genome}__unique_DEGs.done")

    results = map_files + bigwig_files

    results += qc_files

    if analysis:
        # TSS of the RAMPAGE samples with an RNA-seq sample to call them against
        for file_type, table in [("final", samples), ("merged", analysis_samples)]:
            rampage = table[(table['Assay'] == 'RAMPAGE') & (table['Genome'] == ref_genome)]
            tss_files += [f"{RESULTS_DIR}/RNA/TSS/TSS__{file_type}__{m}_peaks.narrowPeak"
                          for m in rampage['mapped_name'] if rampage_control_bams(m, samples)]
        results += deg_files + tss_files

    return results

rule make_STAR_indices:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa",
        gtf = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gtf",
        genome_stats = f"{GENOMES_DIR}/{{ref_genome}}/genome_stats.json"
    output:
        indices = directory(f"{GENOMES_DIR}/{{ref_genome}}/STAR_index")
    params:
        star_index_override = lambda wildcards: config["genomes"][wildcards.ref_genome].get('star_index', ''),
        # Explicit STAR scratch — STAR insists the directory not exist
        # at startup, so we rm -rf before the call. Routing into the
        # genomes/ tree keeps temp work off any tmpfs/$TMPDIR.
        outtmpdir = f"{GENOMES_DIR}/{{ref_genome}}/STAR_index_tmp"
    resources:
        mem_mb = lambda wildcards, input, attempt: star_index_mem_mb(input.fasta, attempt)
    log:
        temp(os.path.join(RESULTS_DIR, "logs","STAR_index_{ref_genome}.log"))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        if [[ -n "{params.star_index_override}" ]]; then
            star_idx="{params.star_index_override}"
        else
            nbases=$(python3 -c "import json; print(json.load(open('{input.genome_stats}'))['star_sa_index_nbases'])")
            star_idx="--genomeSAindexNbases $nbases"
        fi
        # before the alignments: featureCounts would stop after them
        python3 "{SCRIPTS_FOLDER}/normalize_gtf.py" --check "{input.gtf}"
        printf "\nBuilding STAR index directory for {wildcards.ref_genome} ($star_idx)\n"
        mkdir "{output.indices}"
        rm -rf "{params.outtmpdir}"
        STAR --runThreadN {threads} --runMode genomeGenerate --genomeDir "{output.indices}" --genomeFastaFiles "{input.fasta}" --sjdbGTFfile "{input.gtf}" --outTmpDir "{params.outtmpdir}" --limitGenomeGenerateRAM $(({resources.mem_mb} * 1000000)) $star_idx
        rm -rf "{params.outtmpdir}"
        }} 2>&1 | tee -a "{log}"
        """

# STAR alignment options per layout. They are part of the STAR align digest
# (_star_settings in the Snakefile), so a change realigns into a new cache
# directory. The alignment itself is align_rna (sample_tree.smk). Gene counts
# are not STAR's (--quantMode GeneCounts counts before duplicates are
# marked): count_rna runs featureCounts on the final BAM.
_STAR_COMMON = ("--alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFilterMismatchNmax 999 "
                "--outFilterMismatchNoverReadLmax 0.04")
STAR_ALIGN_OPTIONS = {
    "PE": f"{_STAR_COMMON} --alignIntronMin 20 --alignIntronMax 1000000 "
          "--alignMatesGapMax 1000000 --outFilterMultimapNmax 20",
    "SE": f"{_STAR_COMMON} --outFilterMultimapNmax 20",
}
# Reads (pairs, for PE) on the exons of exactly one gene; multi-mappers,
# ambiguous reads and marked duplicates (0x400) are left out. Part of the
# align digest.
FEATURECOUNTS_OPTIONS = "-t exon -g gene_id --ignoreDup"

def rna_stats_inputs(wildcards, layout):
    """A replicate's trimming report, STAR report and cache logs."""
    mname = wildcards.sample_name
    return {"metrics_trim": f"{RESULTS_DIR}/RNA/reports/trim_{layout}__{base_sample(mname)}.json",
            "metrics_map": f"{RESULTS_DIR}/RNA/reports/star_{layout}__{mname}.txt",
            "logs": tree_logs(mname)}

RNA_STATS_SHELL = """
        printf "\\nMaking mapping statistics summary\\n"
        if [[ "{params.trimmed_fastq}" == "False" ]]; then
            tot=$(python3 -c "import json; print(json.load(open('{input.metrics_trim}'))['summary']['before_filtering']['total_reads'] // {params.reads_per_fragment})")
        else
            tot=$(grep "Number of input reads" "{input.metrics_map}" | awk '{{print $NF}}')
        fi
        filt=$(grep "Number of input reads" "{input.metrics_map}" | awk '{{print $NF}}')
        multi=$(grep "Number of reads mapped to multiple loci" "{input.metrics_map}" | awk '{{print $NF}}')
        single=$(grep "Uniquely mapped reads number" "{input.metrics_map}" | awk '{{print $NF}}')
        allmap=$((multi+single))
        printf "Group\\tLevels\\tSample\\tRep\\tReference_genome\\tTotal_reads\\tPassing_filtering\\tAll_mapped_reads\\tUniquely_mapped_reads\\n" > {output.stat_file}
        awk -v OFS="\\t" -v l={params.group} -v t={params.levels} -v m={params.sample_type} -v r={params.replicate} -v g={params.ref_genome} -v a=${{tot}} -v b=${{filt}} -v c=${{allmap}} -v d=${{single}} 'BEGIN {{print l,t,m,r,g,a,b" ("b/a*100"%)",c" ("c/a*100"%)",d" ("d/a*100"%)"}}' >> "{output.stat_file}"
        # the cache logs, with the sample's name for its UID
        for f in {input.logs}; do python3 "{NAME_REPORT}" "$f" - {params.log_names}; done > "{output.log}"
        """

rule make_rna_stats_pe:
    input:
        unpack(lambda wildcards: rna_stats_inputs(wildcards, "pe"))
    output:
        stat_file = f"{RESULTS_DIR}/RNA/reports/summary_RNA_PE_mapping_stats_{{sample_name}}.txt",
        log = f"{RESULTS_DIR}/RNA/logs/process_rna_pe_sample__{{sample_name}}.log"
    wildcard_constraints:
        # a BAM used as it is has no trimming or STAR report
        # (make_imported_mapping_stats)
        sample_name = NOT_IMPORTED_NAME_WC
    params:
        group = lambda wildcards: parse_sample_name(wildcards.sample_name)['line'],
        levels = lambda wildcards: parse_sample_name(wildcards.sample_name)['levels_label'],
        sample_type = lambda wildcards: parse_sample_name(wildcards.sample_name)['sample_type'],
        replicate = lambda wildcards: parse_sample_name(wildcards.sample_name)['Replicate_ID'],
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['Genome'],
        trimmed_fastq = config['trimmed_fastqs'],
        log_names = lambda wildcards, input: report_names(wildcards.sample_name, *input.logs),
        reads_per_fragment = 2
    shell:
        RNA_STATS_SHELL

rule make_rna_stats_se:
    input:
        unpack(lambda wildcards: rna_stats_inputs(wildcards, "se"))
    output:
        stat_file = f"{RESULTS_DIR}/RNA/reports/summary_RNA_SE_mapping_stats_{{sample_name}}.txt",
        log = f"{RESULTS_DIR}/RNA/logs/process_rna_se_sample__{{sample_name}}.log"
    wildcard_constraints:
        # a BAM used as it is has no trimming or STAR report
        # (make_imported_mapping_stats)
        sample_name = NOT_IMPORTED_NAME_WC
    params:
        group = lambda wildcards: parse_sample_name(wildcards.sample_name)['line'],
        levels = lambda wildcards: parse_sample_name(wildcards.sample_name)['levels_label'],
        sample_type = lambda wildcards: parse_sample_name(wildcards.sample_name)['sample_type'],
        replicate = lambda wildcards: parse_sample_name(wildcards.sample_name)['Replicate_ID'],
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['Genome'],
        trimmed_fastq = config['trimmed_fastqs'],
        log_names = lambda wildcards, input: report_names(wildcards.sample_name, *input.logs),
        reads_per_fragment = 1
    shell:
        RNA_STATS_SHELL

rule dispatch_rna_alignment:
    # Relative links into the sample cache: the BAM and its index. Under
    # keep_final_bams: false they are temp files, and the Snakefile's
    # onsuccess deletes the cache BAM behind them (release_cached, which
    # needs the LINKED marker).
    input:
        bam = lambda wildcards: f"{tree_align_dir(wildcards.sample_name)}/final.bam",
        csi = lambda wildcards: f"{tree_align_dir(wildcards.sample_name)}/final.bam.csi"
    output:
        bam_file = maybe_temp(f"{RESULTS_DIR}/RNA/mapped/final__{{sample_name}}.bam", config.get('keep_final_bams', True)),
        csi_file = maybe_temp(f"{RESULTS_DIR}/RNA/mapped/final__{{sample_name}}.bam.csi", config.get('keep_final_bams', True)),
        touch = f"{RESULTS_DIR}/RNA/chkpts/map_RNA__{{sample_name}}.done"
    params:
        target = _rel_link,
        marker = lambda wildcards, input: os.path.join(os.path.dirname(input.bam), LINKED)
    localrule: True
    shell:
        """
        targets=({params.target})
        ln -sfn "${{targets[0]}}" "{output.bam_file}"
        ln -sfn "${{targets[1]}}" "{output.csi_file}"
        touch "{params.marker}"
        touch {output.touch}
        """

rule link_rna_counts:
    # The gene counts, linked on their own: the DEG steps need no BAM, so a
    # renamed sample whose BAM keep_final_bams: false released realigns
    # nothing for its counts.
    input:
        lambda wildcards: f"{tree_align_dir(wildcards.sample_name)}/counts.tab"
    output:
        f"{RESULTS_DIR}/RNA/DEG/counts__{{sample_name}}.tab"
    params:
        target = _rel_link
    localrule: True
    shell:
        """
        ln -sfn "{params.target}" "{output}"
        """

rule merging_rna_replicates:
    input:
        bamfiles = lambda wildcards: [
            f"{RESULTS_DIR}/RNA/mapped/final__{sid}.bam"
            for sid in get_replicate_sample_ids(wildcards.sample_name, samples)
        ]
    output:
        mergefile = maybe_temp(f"{RESULTS_DIR}/RNA/mapped/merged__{{sample_name}}.bam", config.get('keep_merged_bams', False)),
        mergecsi = maybe_temp(f"{RESULTS_DIR}/RNA/mapped/merged__{{sample_name}}.bam.csi", config.get('keep_merged_bams', False))
    params:
        sname = lambda wildcards: wildcards.sample_name
    log:
        temp(return_log_rna("{sample_name}", "merging_rna_reps", ""))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        printf "\nMerging replicates of {params.sname}\n"
        samtools merge -u -@ {threads} - {input.bamfiles} | samtools sort -@ {threads} -T "$TMPDIR/merge.sort" -o {output.mergefile}
        samtools index -c -@ {threads} {output.mergefile}
        }} 2>&1 | tee -a "{log}"
        """

rule track_merged_rna_stranded:
    input:
        bamfile = lambda wildcards: f"{RESULTS_DIR}/RNA/mapped/merged__{wildcards.sample_name}.bam",
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['Genome']}/chrom.sizes"
    output:
        bw_plus = f"{RESULTS_DIR}/RNA/tracks/{{sample_name}}__plus.bw",
        bw_minus = f"{RESULTS_DIR}/RNA/tracks/{{sample_name}}__minus.bw"
    wildcard_constraints:
        # merged replicates: a replicate's tracks are made in the sample
        # cache (sample_tracks.smk) and linked
        sample_name = MERGED_TRACK_NAME
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        param_bg = lambda wildcards: config['rna_tracks'][parse_sample_name(wildcards.sample_name)['sample_type']]['param_bg'],
        strandedness = lambda wildcards: config['rna_tracks'][parse_sample_name(wildcards.sample_name)['sample_type']]['strandedness'],
        multimap = lambda wildcards: config['rna_tracks'][parse_sample_name(wildcards.sample_name)['sample_type']]['multimap'],
    log:
        temp(return_log_rna("{sample_name}", "making_bigwig", ""))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        ### Making BedGraph files
        printf "\nMaking bedGraph files\n"
        STAR --runMode inputAlignmentsFromBAM --runThreadN {threads} --inputBAMfile "{input.bamfile}" --outWigStrand Stranded {params.param_bg} --outFileNamePrefix "{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_"
        ### Converting to bigwig files
        printf "\nConverting bedGraphs to bigWigs\n"
        if [[ "{params.multimap}" == "multiple" ]]; then
            bed1="{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.UniqueMultiple.str1.out.bg"
            bed2="{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.UniqueMultiple.str2.out.bg"
        elif [[ "{params.multimap}" == "unique" ]]; then
            bed1="{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.Unique.str1.out.bg"
            bed2="{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.Unique.str2.out.bg"
        fi
        bedSort ${{bed1}} "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str1.out.bg"
        bedSort ${{bed2}} "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str2.out.bg"
        if [[ "{params.strandedness}" == "forward" ]]; then
            bash "{SCRIPTS_FOLDER}/bedgraph_to_bigwig.sh" "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str1.out.bg" "{input.chrom_sizes}" "{output.bw_plus}"
            bash "{SCRIPTS_FOLDER}/bedgraph_to_bigwig.sh" "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str2.out.bg" "{input.chrom_sizes}" "{output.bw_minus}"
        elif [[ "{params.strandedness}" == "reverse" ]]; then
            bash "{SCRIPTS_FOLDER}/bedgraph_to_bigwig.sh" "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str1.out.bg" "{input.chrom_sizes}" "{output.bw_minus}"
            bash "{SCRIPTS_FOLDER}/bedgraph_to_bigwig.sh" "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str2.out.bg" "{input.chrom_sizes}" "{output.bw_plus}"
        fi
        # Anchored on the delimiter STAR puts after the prefix: bg_<name>_* also
        # matched another sample named <name>_<more> (a second genome, say).
        rm -rf {config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.* {config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Log.* {config[output_dir]}/RNA/tracks/bg_{params.sample_name}__STARtmp {config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.*
        }} 2>&1 | tee -a "{log}"
        """

rule track_merged_rna_unstranded:
    input:
        bamfile = lambda wildcards: f"{RESULTS_DIR}/RNA/mapped/merged__{wildcards.sample_name}.bam",
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['Genome']}/chrom.sizes"
    output:
        bw_unstranded = f"{RESULTS_DIR}/RNA/tracks/{{sample_name}}__unstranded.bw"
    wildcard_constraints:
        # merged replicates: a replicate's tracks are made in the sample
        # cache (sample_tracks.smk) and linked
        sample_name = MERGED_TRACK_NAME
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        param_bg = lambda wildcards: config['rna_tracks'][parse_sample_name(wildcards.sample_name)['sample_type']]['param_bg'],
        multimap = lambda wildcards: config['rna_tracks'][parse_sample_name(wildcards.sample_name)['sample_type']]['multimap'],
    log:
        temp(return_log_rna("{sample_name}", "making_bigwig", ""))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        ### Making BedGraph files
        printf "\nMaking bedGraph files\n"
        STAR --runMode inputAlignmentsFromBAM --runThreadN {threads} --inputBAMfile "{input.bamfile}" --outWigStrand Unstranded {params.param_bg} --outFileNamePrefix "{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_"
        printf "\nConverting bedGraphs to bigWigs\n"
        if [[ "{params.multimap}" == "multiple" ]]; then
            bed1="{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.UniqueMultiple.str1.out.bg"
        elif [[ "{params.multimap}" == "unique" ]]; then
            bed1="{config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.Unique.str1.out.bg"
        fi
        bedSort ${{bed1}} "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str1.out.bg"
        bash "{SCRIPTS_FOLDER}/bedgraph_to_bigwig.sh" "{config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.sorted.str1.out.bg" "{input.chrom_sizes}" "{output.bw_unstranded}"
        # Anchored on the delimiter STAR puts after the prefix: bg_<name>_* also
        # matched another sample named <name>_<more> (a second genome, say).
        rm -rf {config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Signal.* {config[output_dir]}/RNA/tracks/bg_{params.sample_name}_Log.* {config[output_dir]}/RNA/tracks/bg_{params.sample_name}__STARtmp {config[output_dir]}/RNA/tracks/{params.sample_name}_Signal.*
        }} 2>&1 | tee -a "{log}"
        """

rule prep_files_for_DEGs:
    # The edgeR inputs (deg_inputs.py, shared with the sRNA clusters): the
    # samples table, the counts with one column per library named by its
    # Replicate, and the genes featureCounts counted (coordinates and Length)
    # for the FC/DEG tables and RPKM.
    input:
        lambda wildcards: define_RNA_input_for_degs(wildcards.ref_genome)
    output:
        rna_samples = temp(f"{RESULTS_DIR}/RNA/DEG/samples__{{analysis_name}}__{{ref_genome}}.txt"),
        rna_counts = temp(f"{RESULTS_DIR}/RNA/DEG/counts__{{analysis_name}}__{{ref_genome}}.txt"),
        genes = temp(f"{RESULTS_DIR}/RNA/DEG/genes__{{analysis_name}}__{{ref_genome}}.txt")
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        strand = config['rna_tracks']['RNAseq']['strandedness']
    log:
        temp(return_log_rna("{ref_genome}", "prep_for_DEGs", "{analysis_name}"))
    run:
        # Grouped by the full factor-level combination (see
        # define_final_rna_output).
        filtered_samples = samples[(samples['Assay'] == 'RNAseq') & (samples['Genome'] == params.ref_genome)]
        # Every run with other libraries comes here, a full one that then
        # calls no DEG included.
        if not comparable(filtered_samples):
            clear_comparison(RESULTS_DIR, wildcards.analysis_name, wildcards.ref_genome)
        rna_samples, mapped = edger_samples(filtered_samples)
        # mapped_name, not Sample_ID: the per-replicate counts are a
        # post-alignment product, so they carry the genome.
        rna_counts, genes = rna_tables(rna_samples, mapped,
                                       lambda mname: f"{RESULTS_DIR}/RNA/DEG/counts__{mname}.tab",
                                       params.strand)
        write_table(rna_samples, output.rna_samples)
        write_table(rna_counts, output.rna_counts)
        write_table(genes, output.genes)

rule call_all_DEGs:
    input:
        samples = f"{RESULTS_DIR}/RNA/DEG/samples__{{analysis_name}}__{{ref_genome}}.txt",
        counts = f"{RESULTS_DIR}/RNA/DEG/counts__{{analysis_name}}__{{ref_genome}}.txt",
        genes = f"{RESULTS_DIR}/RNA/DEG/genes__{{analysis_name}}__{{ref_genome}}.txt"
    output:
        # Kept, not temp: `epicc output --plot-type rnaseq-histogram` reads it,
        # and as a temp file it was gone after the run, so plotting a handful of
        # genes reran edgeR for the whole analysis. It is small (a few hundred
        # kB), and `deg_inputs.clear_comparison` removes it when the samples are
        # no longer compared, so a stale one is never left behind.
        rdata = f"{RESULTS_DIR}/RNA/DEG/ReadyToPlot__{{analysis_name}}__{{ref_genome}}.RData",
        unique_degs = f"{RESULTS_DIR}/RNA/DEG/unique_DEGs__{{analysis_name}}__{{ref_genome}}.txt",
        mds_plot = f"{RESULTS_DIR}/combined/plots/MDS_RNAseq_{{analysis_name}}_{{ref_genome}}.pdf",
        touch = f"{RESULTS_DIR}/RNA/chkpts/calling_DEGs__{{analysis_name}}__{{ref_genome}}.done"
    params:
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        deg = DEG_ARGS_RNA
    log:
        temp(return_log_rna("{ref_genome}", "call_DEGs", "{analysis_name}"))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        printf "running edgeR for all samples in {params.ref_genome}\n"
        Rscript "{SCRIPTS_FOLDER}/R_call_DEGs.R" "{input.counts}" "{input.samples}" "{params.analysis_name}" "{params.ref_genome}" "{input.genes}" "{config[output_dir]}" {params.deg}
        touch {output.touch}
        }} 2>&1 | tee -a "{log}"
        """

# RPKM per replicate on its own library size (summed gene counts) and
# featureCounts' gene Length, then the mean per sample.
rule gather_gene_expression_rpkm:
    input:
        samples = f"{RESULTS_DIR}/RNA/DEG/samples__{{analysis_name}}__{{ref_genome}}.txt",
        counts = f"{RESULTS_DIR}/RNA/DEG/counts__{{analysis_name}}__{{ref_genome}}.txt",
        genes = f"{RESULTS_DIR}/RNA/DEG/genes__{{analysis_name}}__{{ref_genome}}.txt"
    output:
        rpkm = f"{RESULTS_DIR}/RNA/DEG/genes_rpkm__{{analysis_name}}__{{ref_genome}}.txt"
    params:
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome
    log:
        temp(return_log_rna("{ref_genome}", "gene_expression", "{analysis_name}"))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        printf "Gathering gene expression levels (RPKM) for samples from {params.analysis_name} mapping to {params.ref_genome}\n"
        Rscript "{SCRIPTS_FOLDER}/R_gene_expression_rpkm.R" "{input.counts}" "{input.samples}" "{input.genes}" "{output.rpkm}"
        }} 2>&1 | tee -a "{log}"
        """

rule plot_expression_levels:
    input:
        rdata = f"{RESULTS_DIR}/RNA/DEG/ReadyToPlot__{{analysis_name}}__{{ref_genome}}.RData",
        target_file = lambda wildcards: define_rnaseq_target_file(wildcards)
    output:
        plot = f"{RESULTS_DIR}/RNA/plots/plot_expression__{{analysis_name}}__{{ref_genome}}__{{target_name}}.pdf"
    params:
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name
    log:
        temp(return_log_rna("{ref_genome}", "plot_expression_{target_name}", "{analysis_name}"))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        printf "running plot expression levels for %s (from {params.analysis_name} and {params.ref_genome})\n" "{input.target_file}"
        Rscript "{SCRIPTS_FOLDER}/R_plot_expression_level.R" "{params.analysis_name}" "{params.ref_genome}" "{input.target_file}" "{params.target_name}" "{config[output_dir]}"
        }} 2>&1 | tee -a "{log}"
        """

rule create_GO_database:
    input:
        taxid_file = f"{GENOMES_DIR}/{{ref_genome}}/taxid.json"
    output:
        godb = directory(f"{GENOMES_DIR}/{{ref_genome}}/GO/{{dbname}}"),
        gaf = f"{GENOMES_DIR}/{{ref_genome}}/GO/{{dbname}}_gaf_file.tab",
        geneinfo = f"{GENOMES_DIR}/{{ref_genome}}/GO/{{dbname}}_gene_info.tab"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        species = lambda wildcards: go_setting(wildcards.ref_genome, 'species'),
        genus = lambda wildcards: go_setting(wildcards.ref_genome, 'genus'),
        gaffile = lambda wildcards: go_setting(wildcards.ref_genome, 'gaf_file'),
        geneinfofile = lambda wildcards: go_setting(wildcards.ref_genome, 'gene_info_file')
    resources:
        # Where the two files of the params are: in the EPICC folder for those
        # of data/, a place that must not rerun the job when it changes.
        gaf_place = lambda wildcards: resolve_repo_data(go_setting(wildcards.ref_genome, 'gaf_file')),
        geneinfo_place = lambda wildcards: resolve_repo_data(go_setting(wildcards.ref_genome, 'gene_info_file'))
    log:
        temp(return_log_rna("{ref_genome}", "build_GO", "{dbname}"))
    conda: CONDA_ENV_RNA
    shell:
        """
        (
        rm -rf {output.godb}
        # gaf_file / gene_info_file may be HTTP(S) URLs: fetched to a temp file,
        # then read like a local one, gzipped or plain.
        gaf_src="{resources.gaf_place}"
        geneinfo_src="{resources.geneinfo_place}"
        gaf_tmp="" ; geneinfo_tmp=""
        trap 'rm -f "$gaf_tmp" "$geneinfo_tmp" 2>/dev/null || true' EXIT
        if [[ "$gaf_src" == http://* || "$gaf_src" == https://* ]]; then
            printf "\nDownloading GO gaf_file from URL: %s\n" "$gaf_src"
            gaf_tmp=$(mktemp --suffix=.gaf.dl)
            curl --fail --silent --show-error --location --max-redirs 5 \
                 --retry 3 --retry-delay 5 --connect-timeout 30 --max-time 1800 \
                 --proto '=https,http' -o "$gaf_tmp" "$gaf_src"
            gaf_src="$gaf_tmp"
        fi
        if [[ "$geneinfo_src" == http://* || "$geneinfo_src" == https://* ]]; then
            printf "\nDownloading GO gene_info_file from URL: %s\n" "$geneinfo_src"
            geneinfo_tmp=$(mktemp --suffix=.geneinfo.dl)
            curl --fail --silent --show-error --location --max-redirs 5 \
                 --retry 3 --retry-delay 5 --connect-timeout 30 --max-time 1800 \
                 --proto '=https,http' -o "$geneinfo_tmp" "$geneinfo_src"
            geneinfo_src="$geneinfo_tmp"
        fi
        if file "$gaf_src" | grep -q 'gzip compressed'; then
            gunzip -c "$gaf_src" > {output.gaf}
        else
            cp "$gaf_src" {output.gaf}
        fi
        if file "$geneinfo_src" | grep -q 'gzip compressed'; then
            gunzip -c "$geneinfo_src" > {output.geneinfo}
        else
            cp "$geneinfo_src" {output.geneinfo}
        fi
        ncbi_taxid=$(python3 -c "import json; print(json.load(open('{input.taxid_file}'))['ncbi_taxid'])")
        printf "Creating GO database for {params.ref_genome} (TaxId: $ncbi_taxid)\n"
        Rscript "{SCRIPTS_FOLDER}/R_build_GO_database.R" "{output.gaf}" "{output.geneinfo}" "{params.ref_genome}" "{params.genus}" "{params.species}" "$ncbi_taxid"
        ) 2>&1 | tee -a "{log}"
        """

rule perform_GO_on_target_file:
    input:
        godb = lambda wildcards: directory(get_go_database(wildcards.ref_genome)),
        gaf = lambda wildcards: f"{get_go_database(wildcards.ref_genome)}_gaf_file.tab",
        geneinfo = lambda wildcards: f"{get_go_database(wildcards.ref_genome)}_gene_info.tab",
        target_file = lambda wildcards: define_rnaseq_target_file(wildcards),
        background_file = lambda wildcards: define_rnaseq_background_file(wildcards)
    output:
        touch = f"{RESULTS_DIR}/RNA/GO/TopGO__{{analysis_name}}__{{ref_genome}}__{{target_name}}.done"
    params:
        dbname = lambda wildcards: os.path.basename(get_go_database(wildcards.ref_genome)),
        analysis_name = config['analysis_name'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name
    log:
        temp(return_log_rna("{ref_genome}", "GO_{target_name}", "{analysis_name}"))
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        printf "running GO analysis for %s (from {params.analysis_name} and {params.ref_genome})\n" "{input.target_file}"
        Rscript "{SCRIPTS_FOLDER}/R_GO_analysis.R" "{params.dbname}" "{params.analysis_name}" "{params.ref_genome}" "{input.target_file}" "{input.background_file}" "{params.target_name}" "{config[output_dir]}" "{config[genome_dir]}"
        touch {output.touch}
        }} 2>&1 | tee -a "{log}"
        """

rule call_rampage_TSS:
    input:
        ipfile = lambda wildcards: f"{RESULTS_DIR}/RNA/mapped/{wildcards.file_type}__{wildcards.sample_name}.bam",
        inputfiles = lambda wildcards: [f"{RESULTS_DIR}/RNA/mapped/{bam}.bam" for bam in rampage_controls(wildcards.sample_name)],
        genome_stats = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['Genome']}/genome_stats.json"
    output:
        peakfile = f"{RESULTS_DIR}/RNA/TSS/TSS__{{file_type}}__{{sample_name}}_peaks.narrowPeak"
    wildcard_constraints:
        file_type = "final|merged"
    params:
        ipname = lambda wildcards: wildcards.sample_name,
        inputname = lambda wildcards: ", ".join(rampage_controls(wildcards.sample_name)),
        filetype = lambda wildcards: wildcards.file_type,
        params = config["rampage_calltss"]['params'],
        genomesize_override = lambda wildcards: config["genomes"][parse_sample_name(wildcards.sample_name)['Genome']].get('genomesize', '')
    log:
        temp(return_log_rna("{sample_name}", "{file_type}__TSS_calling", "SE"))
    conda: CONDA_ENV_CHIP
    shell:
        """
        {{
        if [[ -n "{params.genomesize_override}" ]]; then
            gsize="{params.genomesize_override}"
        else
            gsize=$(python3 -c "import json; print(json.load(open('{input.genome_stats}'))['effective_size'])")
        fi
        printf "\nCalling TSS (narrow peaks) for {params.ipname} (vs {params.inputname}) using macs2 version:\n"
        macs2 --version
        macs2 callpeak -t {input.ipfile} -c {input.inputfiles} -f BAM -g $gsize {params.params} -n TSS__{params.filetype}__{params.ipname} --outdir {config[output_dir]}/RNA/TSS/
        }} 2>&1 | tee -a "{log}"
        """

rule all_rna:
    input:
        final = lambda wildcards: define_final_rna_output(wildcards.ref_genome)
    output:
        touch = f"{RESULTS_DIR}/RNA/chkpts/RNA_analysis__{{analysis_name}}__{{ref_genome}}.done"
    localrule: True
    shell:
        """
        touch {output.touch}
        """
