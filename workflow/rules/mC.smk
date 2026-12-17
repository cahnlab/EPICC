import json as _json

from scripts.config_validation import (
    CONVERSION_CONTROL_DEFAULT, conversion_controls, false_positive_method)


# Build wildcard constraint patterns for dmC vs bisulfite rule routing.
# dmC samples (Assay == "dmC") use modkit/ONT pipeline; all others use Bismark.
# Both the bare Sample_ID (pre-alignment paths) and the genome-qualified
# mapped_name (post-alignment paths) must match, or a qualified token silently
# fails the constraint and its producing rule never fires.
_dmc_ids = sorted(set(samples.loc[samples["Assay"] == "dmC", "Sample_ID"]).union(
    samples.loc[samples["Assay"] == "dmC", "mapped_name"]
    if "mapped_name" in samples.columns else []
))
if _dmc_ids:
    _DMC_WC = "(?:" + "|".join(re.escape(s) for s in _dmc_ids) + ")"
    # The name is always followed by more of the path (".txt", ".bam",
    # "__R1_..."), so the lookahead ends on that delimiter: with "$" it
    # never matched and excluded nothing, and every dmC target also matched
    # the bisulfite rules (ruleorder hid it, after a failed input function).
    _NON_DMC_WC = "(?!(?:" + "|".join(re.escape(s) for s in _dmc_ids) + r")(?:\.|__|$)).*"
else:
    _DMC_WC = "(?!x)x"  # matches nothing
    _NON_DMC_WC = ".*"

# Bisulfite rows imported from a Bismark BAM (used as it is) have no Bismark
# reports: their stats file comes from make_mc_stats_imported, and
# make_mc_stats_pe/se, which read those reports, leave them out
# (_ALIGNED_MC_WC also excludes dmC). Names end on the same delimiter as above.
_imported_mc_ids = sorted(set(IMPORTED_NAMES) & set(samples.loc[samples["env"] == "mC", "mapped_name"]))
_IMPORTED_MC_WC = ("(?:" + "|".join(re.escape(s) for s in _imported_mc_ids) + ")"
                   if _imported_mc_ids else "(?!x)x")
_ALIGNED_MC_WC = ("(?!(?:" + "|".join(re.escape(s) for s in _dmc_ids + _imported_mc_ids)
                  + r")(?:\.|__|$)).*") if _dmc_ids or _imported_mc_ids else ".*"

# dmC-specific rules take priority over bisulfite rules when both match
ruleorder: make_mc_stats_dmc > make_mc_stats_se

# Conversion-control chromosomes per genome (genomes.<G>.conversion_control_chroms),
# checked at startup. They give the mC stats files' False_positive_rate.
try:
    CONVERSION_CONTROLS = conversion_controls(
        config, set(samples.loc[samples["env"] == "mC", "ref_genome"]))
except ValueError as e:
    sys.exit(f"ERROR: {e}")

# Named in the stats rules' shell text, never a param, so a moved checkout
# reruns no stats job (as JASPAR_SCRIPT does for tomtom).
MC_STATS_AWK = os.path.join(REPO_FOLDER, "workflow", "scripts", "mc_stats.awk")

def conversion_control_names(sample_name, direct=False):
    """The conversion-control chromosomes of a sample's genome, joined by
    spaces for mc_stats.awk. A dmC sample (direct) gets them only when its
    genome sets the key: the default plastid names are a bisulfite habit, and
    a direct call has no conversion to check."""
    genome = parse_sample_name(sample_name)['ref_genome']
    names, given = CONVERSION_CONTROLS.get(genome, (CONVERSION_CONTROL_DEFAULT, False))
    return "" if direct and not given else " ".join(names)

def return_log_mc(sample_name, step, paired):
    return os.path.join(REPO_FOLDER, RESULTS_DIR,"mC","logs",f"tmp__{sample_name}__{step}__{paired}.log")

def parameters_for_mc(sample_name):
    assay = get_sample_info_from_name(sample_name, samples, 'Assay')
    options = {"WGBS", "WGBS_nd", "PBAT", "EMseq", "dmC"}
    return assay if assay in options else "default"

def is_dmc_sample(sample_name):
    """Check if a sample uses direct methylation (dmC) workflow (vs bisulfite)."""
    return get_sample_info_from_name(sample_name, samples, 'Assay') == "dmC"

def define_cx_report_input(wildcards):
    """Get CX_report path for a sample (used by bigwig generation and replicate merging).

    Routes to appropriate path based on sample_type:
    - Bismark samples: {config[output_dir]}/mC/methylcall/...deduplicated.CX_report.txt.gz
    - dmC (direct methylation): {config[output_dir]}/mC/dmc/cx_report__...CX_report.txt.gz
    - Merged replicates: {config[output_dir]}/mC/methylcall/...merged.CX_report.txt.gz
    """
    sname = wildcards.sample_name
    parsed = parse_sample_name(sname)
    if parsed['replicate'] == "merged":
        return f"{RESULTS_DIR}/mC/methylcall/{sname}.merged.CX_report.txt.gz"
    elif is_dmc_sample(sname):
        # dmC samples: use converted CX_report from bedMethyl
        return f"{RESULTS_DIR}/mC/dmc/cx_report__{sname}.CX_report.txt.gz"
    else:
        # Bismark samples: use deduplicated CX_report
        return f"{RESULTS_DIR}/mC/methylcall/{sname}.deduplicated.CX_report.txt.gz"

def cx_report_for_rep_sid(rep_sid):
    """Per-replicate CX_report path (Bismark deduplicated vs dmC converted)."""
    if is_dmc_sample(rep_sid):
        return f"{RESULTS_DIR}/mC/dmc/cx_report__{rep_sid}.CX_report.txt.gz"
    return f"{RESULTS_DIR}/mC/methylcall/{rep_sid}.deduplicated.CX_report.txt.gz"

def define_DMR_samples(sample_name):
    """Get CX_report files for DMR analysis.

    For Bismark samples: returns deduplicated CX_report files
    For dmC samples: returns converted CX_report files (from bedMethyl)
    Uses get_replicate_sample_ids() to find per-replicate Sample_IDs.
    """
    rep_sids = get_replicate_sample_ids(sample_name, samples)
    if not rep_sids:
        # sample_name is itself a per-replicate name, not an analysis name
        rep_sids = [sample_name]
    return [cx_report_for_rep_sid(sid) for sid in rep_sids]

def rep_rds_for_group(group_name, mc_context):
    """Per-(replicate, context) RDS cache paths for one analysis group."""
    rep_sids = get_replicate_sample_ids(group_name, samples)
    if not rep_sids:
        rep_sids = [group_name]
    return [f"{RESULTS_DIR}/mC/pools/per_rep/{sid}__{mc_context}.rds" for sid in rep_sids]


def call_dmrs_pair_script():
    """Resolve the per-(pair, context) DMR-call script based on dmr_caller config.

    Both scripts share the same CLI signature, so the rule's shell line
    is identical regardless of caller — only the script path differs.
    """
    caller = config.get('dmr_caller', 'metilene')
    if caller == 'metilene':
        return os.path.join(REPO_FOLDER, "workflow", "scripts", "R_call_DMRs_pair_metilene.R")
    if caller == 'dmrcaller':
        return os.path.join(REPO_FOLDER, "workflow", "scripts", "R_call_DMRs_pair.R")
    raise ValueError(
        f"Unknown dmr_caller: {caller!r}. Expected 'metilene' or 'dmrcaller'."
    )


_DMR_THRESHOLD_DEFAULTS = {
    'min_diff':      {'CG': 0.3, 'CHG': 0.2, 'CHH': 0.1},
    'min_cytosines': 5,
    'bin_size':      200,
    'q_value':       0.01,
    'min_gap':       200,
    'min_size':      50,
    'min_reads':     3,
    'maxdist':       300,
    'valley':        {'CG': 0.7, 'CHG': 0.7, 'CHH': 0.3},
    'maxseg':        {'CG': -1,  'CHG': -1,  'CHH': 10000},
}

def get_dmr_threshold(key, context=None):
    """Return a DMR threshold from config, falling back to plant-tuned defaults."""
    thresholds = config.get('dmr_thresholds', {})
    val = thresholds.get(key, _DMR_THRESHOLD_DEFAULTS[key])
    if isinstance(val, dict):
        default_per_ctx = _DMR_THRESHOLD_DEFAULTS[key]
        return val.get(context, default_per_ctx.get(context)) if context else val
    return val


# True when the user has requested data-driven min_diff calibration.
_dmr_min_diff_auto = (
    str(config.get('dmr_thresholds', {}).get('min_diff', '')).lower() == 'auto'
)


def get_methylation_contexts():
    """Return the list of methylation contexts to analyze (subset of CG, CHG, CHH).

    Configured via ``methylation_contexts: ["CG", "CHG", "CHH"]`` — a list
    of contexts to generate bigwigs for, call DMRs in, and run PCA on.
    Animal genomes can pass ``["CG"]`` to skip empty mCHG/mCHH plots.
    Defaults to the full plant set when the key is not set. Output order
    is normalized to CG → CHG → CHH.

    Subcontexts beyond CG/CHG/CHH (CAG, CAA, etc.) are not yet supported
    and raise an error.
    """
    valid = ["CG", "CHG", "CHH"]
    contexts = config.get("methylation_contexts", valid)
    if not isinstance(contexts, list) or not contexts:
        raise ValueError(
            "methylation_contexts must be a non-empty list, e.g. "
            "[\"CG\", \"CHG\", \"CHH\"] or [\"CG\"] for animal genomes"
        )
    valid_set = set(valid)
    for c in contexts:
        if c not in valid_set:
            raise ValueError(
                f"methylation_contexts entry '{c}' not in {valid} "
                "(CAG/CAA and other subcontexts are not yet supported; "
                "support deferred to a future PR)"
            )
    return [c for c in valid if c in contexts]

def define_final_mC_output(ref_genome):
    analysis = config['full_analysis']
    map_files = []
    dmr_files = []
    bigwig_files = []
    qc_files = []
    ont_files = []
    filtered_rep_samples = samples[ (samples['env'] == 'mC') & (samples['ref_genome'] == ref_genome) ].copy()

    for _, row in filtered_rep_samples.iterrows():
        sname = row['sample_name']
        mname = row['mapped_name']
        qc_files += [f for pair in read_qc(row) for f in pair]
        paired = row['paired']
        assay = row['Assay']

        # dmC samples use direct methylation workflow
        if assay == "dmC":
            bigwig_files.append(f"{RESULTS_DIR}/mC/chkpts/bigwig__{mname}.done")
            ont_files.append(f"{RESULTS_DIR}/mC/dmc/summary__{mname}.txt")  # modkit summary
            if config.get('keep_dmc_intermediates', False):
                ont_files.append(f"{RESULTS_DIR}/mC/dmc/pileup__{mname}.bedmethyl.gz")
                if dmc_dirs(mname)["mdir"]:
                    ont_files.append(f"{RESULTS_DIR}/mC/dmc/aligned__{mname}.bam")
        else:
            # Bismark workflow
            bigwig_files.append(f"{RESULTS_DIR}/mC/chkpts/bigwig__{mname}.done")
            if config.get('keep_final_bams', True):
                map_files.append(f"{RESULTS_DIR}/mC/mapped/final__{mname}.bam")
            # bismark2report reads the trimming and Bismark reports, which
            # an aligned BAM has none of
            if not bam_input(row):
                map_files.append(f"{RESULTS_DIR}/mC/reports/final_report_{paired.lower()}__{mname}.html")
            map_files += imported_bam_reports(row)

    filtered_analysis_samples = analysis_samples[ (analysis_samples['env'] == 'mC') & (analysis_samples['ref_genome'] == ref_genome) ].copy()
    for _, row in filtered_analysis_samples.iterrows():
        aname = row['sample_name']
        rep_sids = get_replicate_sample_ids(aname, samples)
        if len(rep_sids) >= 2:
            bigwig_files.append(f"{RESULTS_DIR}/mC/chkpts/bigwig__{aname}.done") # merged bigwig files

    # DMR analysis: all sample types use DMRcaller via unified CX_report format
    for a, b in combinations(filtered_analysis_samples.itertuples(index=False), 2):
        a_dict = a._asdict()
        b_dict = b._asdict()
        sample1 = a_dict['sample_name']
        sample2 = b_dict['sample_name']
        dmr_files.append(f"{RESULTS_DIR}/mC/DMRs/summary__{sample1}__vs__{sample2}__DMRs.txt")

    results = map_files + bigwig_files + ont_files

    results += qc_files

    if analysis:
        results += dmr_files

    return results

rule make_bismark_indices:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa"
    output:
        indices = directory(f"{GENOMES_DIR}/{{ref_genome}}/Bisulfite_Genome")
    params:
        limthreads = lambda wildcards, threads: max(1, threads // 2)
    log:
        temp(os.path.join(REPO_FOLDER, RESULTS_DIR,"logs","bismark_index_{ref_genome}.log"))
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        printf "\nBuilding bismark index directory for {wildcards.ref_genome}\n"
        if [[ {params.limthreads} -gt 1 ]]; then
            bismark_genome_preparation --parallel {params.limthreads} --bowtie2 --genomic_composition {config[genome_dir]}/{wildcards.ref_genome}
        else
            bismark_genome_preparation --bowtie2 --genomic_composition {config[genome_dir]}/{wildcards.ref_genome}
        fi
        }} 2>&1 | tee -a "{log}"
        """

def mc_stats_inputs(wildcards, layout):
    """A bisulfite replicate's trimming report (copied with its name in,
    copy_trim_report), its CX report (the results link), and the Bismark
    reports in the sample cache."""
    mname = wildcards.sample_name
    adir, xdir = tree_align_dir(mname), tree_extract_dir(mname)
    return {
        "metrics_trim": f"{RESULTS_DIR}/mC/reports/trim_{layout}__{base_sample(mname)}.json",
        "metrics_map": f"{adir}/align.txt",
        "metrics_dedup": f"{adir}/dedup.txt",
        "nucleotide_stats": f"{adir}/nucleotide_stats.txt",
        "splitting_report": f"{xdir}/splitting.txt",
        "mbias_report": f"{xdir}/mbias.txt",
        "cx_report": f"{RESULTS_DIR}/mC/methylcall/{mname}.deduplicated.CX_report.txt.gz",
        "chrom_sizes": f"{GENOMES_DIR}/{parse_sample_name(mname)['ref_genome']}/chrom.sizes",
    }

rule dispatch_mc_alignment:
    # A relative link into the sample cache (extract_bismark): the CX report,
    # where every mC step reads it. Only the CX report: a renamed sample then
    # needs nothing from the alignment, so under keep_final_bams: false (its
    # BAM released) it still reruns nothing. Under keep_cx_reports: false the
    # link is temp, and the Snakefile's onsuccess deletes the cached report
    # behind it (release_cached). The LINKED marker goes in both the
    # extraction and the alignment directory: the BAM has served its purpose
    # once its CX report is linked, so keep_final_bams: false releases it
    # whether or not a final__ link (link_mc_bam) was ever made.
    input:
        cx_report = lambda wildcards: f"{tree_extract_dir(wildcards.sample_name)}/CX_report.txt.gz"
    output:
        cx_report = maybe_temp(f"{RESULTS_DIR}/mC/methylcall/{{sample_name}}.deduplicated.CX_report.txt.gz", config.get('keep_cx_reports', True)),
        touch = f"{RESULTS_DIR}/mC/chkpts/map_mC__{{sample_name}}.done"
    wildcard_constraints:
        sample_name = _NON_DMC_WC  # Exclude dmC (direct methylation) samples
    params:
        target = _rel_link,
        markers = lambda wildcards: [os.path.join(tree_extract_dir(wildcards.sample_name), LINKED),
                                     os.path.join(tree_align_dir(wildcards.sample_name), LINKED)]
    localrule: True
    shell:
        """
        ln -sfn "{params.target}" "{output.cx_report}"
        touch {params.markers}
        touch {output.touch}
        """

rule link_mc_bam:
    # The deduplicated BAM as final__, as in the other envs; asked for only
    # under keep_final_bams (define_final_mC_output, map_only_sample_targets).
    input:
        bam = lambda wildcards: f"{tree_align_dir(wildcards.sample_name)}/final.bam"
    output:
        bam = f"{RESULTS_DIR}/mC/mapped/final__{{sample_name}}.bam"
    wildcard_constraints:
        sample_name = _NON_DMC_WC
    params:
        target = _rel_link,
        marker = lambda wildcards: os.path.join(tree_align_dir(wildcards.sample_name), LINKED)
    localrule: True
    shell:
        """
        ln -sfn "{params.target}" "{output.bam}"
        touch "{params.marker}"
        """

def _bismark_report_names(wildcards, input):
    """name_report.py's arguments for a replicate's Bismark reports: the UID
    of the cache paths they give by the Sample_ID, and the BAM the
    extractor read (final.bam) by its results name."""
    m = wildcards.sample_name
    return report_names(m, input.metrics_map, extra=[("final.bam", f"final__{m}.bam")])

MC_STATS_SHELL = """
        {{
        printf "\\nMaking mapping statistics summary\\n"
        if [[ "{params.trimmed_fastq}" == "False" ]]; then
            tot=$(python3 -c "import json; print(json.load(open('{input.metrics_trim}'))['summary']['before_filtering']['total_reads'] // {params.reads_per_fragment})")
        else
            tot=$(grep "{params.total_label}" "{input.metrics_map}" | awk '{{print $NF}}')
        fi
        filt=$(grep "{params.total_label}" "{input.metrics_map}" | awk '{{print $NF}}')
        multi=$(grep "{params.multi_label}" "{input.metrics_map}" | awk '{{print $NF}}')
        single=$(grep "{params.unique_label}" "{input.metrics_map}" | awk '{{print $NF}}')
        uniq=$(grep "Total count of deduplicated leftover sequences" {input.metrics_dedup} | awk -v FS=":" 'END {{print $2}}' | awk '{{print $1}}')
        allmap=$((single+multi))
        # mc_stats.awk writes the header and the row; the control chromosomes
        # reach it through the environment, matched exactly on column 1.
        zcat {input.cx_report} | MC_CONTROLS={params.controls:q} awk -v mode=bisulfite -v l={params.group} -v t={params.levels} -v s={params.sample_type} -v r={params.replicate} -v g={params.ref_genome} -v x=${{tot}} -v y=${{filt}} -v z=${{allmap}} -v u=${{uniq}} -v name={params.sample_name} -v method={params.fp_method:q} -f "{MC_STATS_AWK}" > "{output.stat_file}"

        # The Bismark reports with the sample's names in (name_report.py),
        # under the names they had before the sample cache, and the html
        # report made from them
        python3 "{NAME_REPORT}" "{input.metrics_map}" "{output.map_report}" {params.names}
        python3 "{NAME_REPORT}" "{input.splitting_report}" "{output.splitting_copy}" {params.names}
        python3 "{NAME_REPORT}" "{input.mbias_report}" "{output.mbias_copy}" {params.names}
        python3 "{NAME_REPORT}" "{input.metrics_dedup}" "$TMPDIR/dedup.txt" {params.names}
        python3 "{NAME_REPORT}" "{input.nucleotide_stats}" "$TMPDIR/nucleotide_stats.txt" {params.names}
        printf "\\nMaking final html report for {params.sample_name}\\n"
        bismark2report -o "$(basename {output.reportfile})" --dir {config[output_dir]}/mC/reports/ --alignment_report "{output.map_report}" --dedup_report "$TMPDIR/dedup.txt" --splitting_report "{output.splitting_copy}" --mbias_report "{output.mbias_copy}" --nucleotide_report "$TMPDIR/nucleotide_stats.txt"
        }} 2>&1 | tee "{log}"
        """

rule make_mc_stats_pe:
    input:
        unpack(lambda wildcards: mc_stats_inputs(wildcards, "pe"))
    wildcard_constraints:
        # not dmC, nor a sample imported from a BAM (make_mc_stats_imported)
        sample_name = _ALIGNED_MC_WC
    output:
        stat_file = f"{RESULTS_DIR}/mC/reports/summary_mC_PE_mapping_stats_{{sample_name}}.txt",
        reportfile = f"{RESULTS_DIR}/mC/reports/final_report_pe__{{sample_name}}.html",
        map_report = f"{RESULTS_DIR}/mC/reports/trim__{{sample_name}}__R1_bismark_bt2_PE_report.txt",
        splitting_copy = f"{RESULTS_DIR}/mC/reports/PE__{{sample_name}}.deduplicated_splitting_report.txt",
        mbias_copy = f"{RESULTS_DIR}/mC/reports/PE__{{sample_name}}.deduplicated.M-bias.txt"
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        group = lambda wildcards: parse_sample_name(wildcards.sample_name)['line'],
        levels = lambda wildcards: parse_sample_name(wildcards.sample_name)['levels_label'],
        sample_type = lambda wildcards: parse_sample_name(wildcards.sample_name)['sample_type'],
        replicate = lambda wildcards: parse_sample_name(wildcards.sample_name)['replicate'],
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        controls = lambda wildcards: conversion_control_names(wildcards.sample_name),
        names = _bismark_report_names,
        fp_method = lambda wildcards: false_positive_method(parse_sample_name(wildcards.sample_name)['sample_type']),
        trimmed_fastq = config['trimmed_fastqs'],
        reads_per_fragment = 2,
        total_label = "Sequence pairs analysed in total",
        multi_label = "Sequence pairs did not map uniquely",
        unique_label = "Number of paired-end alignments with a unique best hit"
    log:
        # kept, under a plain name (tmp__ logs are scratch): it holds the
        # warning when listed conversion controls have no call
        os.path.join(REPO_FOLDER, RESULTS_DIR, "mC", "logs", "mapping_stats_PE__{sample_name}.log")
    conda: CONDA_ENV_MC
    shell:
        MC_STATS_SHELL

rule make_mc_stats_se:
    input:
        unpack(lambda wildcards: mc_stats_inputs(wildcards, "se"))
    wildcard_constraints:
        # not dmC, nor a sample imported from a BAM (make_mc_stats_imported)
        sample_name = _ALIGNED_MC_WC
    output:
        stat_file = f"{RESULTS_DIR}/mC/reports/summary_mC_SE_mapping_stats_{{sample_name}}.txt",
        reportfile = f"{RESULTS_DIR}/mC/reports/final_report_se__{{sample_name}}.html",
        map_report = f"{RESULTS_DIR}/mC/reports/trim__{{sample_name}}__R0_bismark_bt2_SE_report.txt",
        splitting_copy = f"{RESULTS_DIR}/mC/reports/SE__{{sample_name}}.deduplicated_splitting_report.txt",
        mbias_copy = f"{RESULTS_DIR}/mC/reports/SE__{{sample_name}}.deduplicated.M-bias.txt"
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        group = lambda wildcards: parse_sample_name(wildcards.sample_name)['line'],
        levels = lambda wildcards: parse_sample_name(wildcards.sample_name)['levels_label'],
        sample_type = lambda wildcards: parse_sample_name(wildcards.sample_name)['sample_type'],
        replicate = lambda wildcards: parse_sample_name(wildcards.sample_name)['replicate'],
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        controls = lambda wildcards: conversion_control_names(wildcards.sample_name),
        names = _bismark_report_names,
        fp_method = lambda wildcards: false_positive_method(parse_sample_name(wildcards.sample_name)['sample_type']),
        trimmed_fastq = config['trimmed_fastqs'],
        reads_per_fragment = 1,
        total_label = "Sequences analysed in total",
        multi_label = "Sequences did not map uniquely",
        unique_label = "Number of alignments with a unique best hit"
    log:
        # kept, under a plain name (tmp__ logs are scratch): it holds the
        # warning when listed conversion controls have no call
        os.path.join(REPO_FOLDER, RESULTS_DIR, "mC", "logs", "mapping_stats_SE__{sample_name}.log")
    conda: CONDA_ENV_MC
    shell:
        MC_STATS_SHELL

rule make_mc_stats_imported:
    # A bisulfite sample whose Bismark BAM is used as it is: no trimming or
    # Bismark report, so its reads are counted in the BAM (bam_read_counts.sh:
    # every read passes filtering, mapped as the BAM says, multi-mapped by its
    # flags, none for Bismark, which keeps unique best hits only); the
    # coverage columns and the False_positive_rate come from the CX report, as
    # for an aligned sample. prepping_mapping_stats marks the row pre-aligned.
    input:
        cx_report = f"{RESULTS_DIR}/mC/methylcall/{{sample_name}}.deduplicated.CX_report.txt.gz",
        bam = lambda wildcards: f"{tree_align_dir(wildcards.sample_name)}/final.bam"
    output:
        stat_file = f"{RESULTS_DIR}/mC/reports/summary_mC_{{layout}}_mapping_stats_{{sample_name}}.txt"
    wildcard_constraints:
        layout = "PE|SE",
        sample_name = _IMPORTED_MC_WC
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        group = lambda wildcards: parse_sample_name(wildcards.sample_name)['line'],
        levels = lambda wildcards: parse_sample_name(wildcards.sample_name)['levels_label'],
        sample_type = lambda wildcards: parse_sample_name(wildcards.sample_name)['sample_type'],
        replicate = lambda wildcards: parse_sample_name(wildcards.sample_name)['replicate'],
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        controls = lambda wildcards: conversion_control_names(wildcards.sample_name),
        fp_method = lambda wildcards: false_positive_method(parse_sample_name(wildcards.sample_name)['sample_type'])
    log:
        # kept, under a plain name, as the other mC stats logs (it holds the
        # warning when listed conversion controls have no call)
        os.path.join(REPO_FOLDER, RESULTS_DIR, "mC", "logs", "mapping_stats_{layout}__{sample_name}.log")
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        printf "\nMaking mapping statistics summary of a BAM used as it is\n"
        counts=$(bash "{BAM_READ_COUNTS}" "{input.bam}" "{wildcards.layout}")
        read -r tot mapped multi <<< "$counts"
        zcat {input.cx_report} | MC_CONTROLS={params.controls:q} awk -v mode=bisulfite -v l={params.group} -v t={params.levels} -v s={params.sample_type} -v r={params.replicate} -v g={params.ref_genome} -v x="$tot" -v y="$tot" -v z="$mapped" -v u=$((mapped - multi)) -v name={params.sample_name} -v method={params.fp_method:q} -f "{MC_STATS_AWK}" > "{output.stat_file}"
        }} 2>&1 | tee "{log}"
        """

def get_cx_reports_for_merging(wildcards):
    """Get CX_report paths for all replicates of a sample, for merging.

    Routes to appropriate paths based on sample_type:
    - Bismark samples: {config[output_dir]}/mC/methylcall/...deduplicated.CX_report.txt.gz
    - dmC (direct methylation): {config[output_dir]}/mC/dmc/cx_report__...CX_report.txt.gz
    """
    aname = wildcards.sample_name
    rep_sids = get_replicate_sample_ids(aname, samples)

    result = []
    for sid in rep_sids:
        if is_dmc_sample(sid):
            result.append(f"{RESULTS_DIR}/mC/dmc/cx_report__{sid}.CX_report.txt.gz")
        else:
            result.append(f"{RESULTS_DIR}/mC/methylcall/{sid}.deduplicated.CX_report.txt.gz")
    return result

rule merging_mc_replicates:
    input:
        report_files = get_cx_reports_for_merging
    output:
        mergefile = temp(f"{RESULTS_DIR}/mC/methylcall/{{sample_name}}.merged.CX_report.txt.gz")
    params:
        sname = lambda wildcards: wildcards.sample_name,
        merge_cx = os.path.join(REPO_FOLDER, "workflow", "scripts", "merge_cx_reports.sh")
    log:
        temp(return_log_mc("{sample_name}", "merging_reps", ""))
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        printf "\nMerging replicates of {params.sname}\n"
        bash "{params.merge_cx}" {threads} "{output.mergefile}" {input.report_files}
        }} 2>&1 | tee -a "{log}"
        """

rule track_merged_mc:
    """Generate bigwig files from CX_report data.

    Handles all sample types (Bismark and dmC) via unified CX_report format.
    """
    input:
        cx_report = define_cx_report_input,
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['ref_genome']}/chrom.sizes"
    output:
        bigwigcg = f"{RESULTS_DIR}/mC/tracks/{{sample_name}}__CG.bw",
        bigwigchg = f"{RESULTS_DIR}/mC/tracks/{{sample_name}}__CHG.bw",
        bigwigchh = f"{RESULTS_DIR}/mC/tracks/{{sample_name}}__CHH.bw",
        touch = f"{RESULTS_DIR}/mC/chkpts/bigwig__{{sample_name}}.done"
    wildcard_constraints:
        # merged replicates: a replicate's tracks are made in the sample
        # cache (sample_tracks.smk) and linked
        sample_name = MERGED_TRACK_NAME
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        # Space-separated list of contexts to actually generate bigwig
        # data for. Contexts NOT in the list still get an empty placeholder
        # bigwig (downstream rules require all three .bw outputs to exist).
        contexts = " ".join(get_methylation_contexts()),
        bg2bw = os.path.join(REPO_FOLDER, "workflow", "scripts", "bedgraph_to_bigwig.sh")
    log:
        temp(return_log_mc("{sample_name}", "bigwig", ""))
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        outdir="{config[output_dir]}/mC/tracks"
        sname="{params.sample_name}"
        active_contexts="{params.contexts}"

        # Pre-create empty bedGraph files so awk redirection doesn't leave
        # missing files when a context/strand has no data (e.g. combined-
        # strand dmC input has no minus-strand calls).
        for context in CG CHG CHH; do
            > "$outdir/${{sname}}__${{context}}.bedGraph"
            for strand in plus minus; do
                > "$outdir/${{sname}}__${{context}}__${{strand}}.bedGraph"
            done
        done

        # Demux methylation calls into per-context bedGraphs, combined and
        # per strand, in one pass over the CX report. Cheap to do for every
        # context; empty bedGraphs are dropped below for inactive contexts.
        zcat {input.cx_report} | awk -v OFS="\t" -v dir="$outdir" -v s="$sname" '
            ($4+$5) > 0 && ($6=="CG" || $6=="CHG" || $6=="CHH") {{
                a = $4+$5; v = $4/a*100
                print $1, $2-1, $2, v > (dir "/" s "__" $6 ".bedGraph")
                if ($3=="+") print $1, $2-1, $2, v > (dir "/" s "__" $6 "__plus.bedGraph")
                else if ($3=="-") print $1, $2-1, $2, v > (dir "/" s "__" $6 "__minus.bedGraph")
            }}'

        # A sample with no covered cytosine anywhere is a failed sample, not a
        # biological result: its bigwigs are flat, it contributes nothing but
        # missing values to the DMR input, and metilene segfaults on a group
        # whose every position is missing. Fail here, where the cause is
        # obvious, rather than several rules downstream.
        if ! [[ -s "$outdir/${{sname}}__CG.bedGraph" \
             || -s "$outdir/${{sname}}__CHG.bedGraph" \
             || -s "$outdir/${{sname}}__CHH.bedGraph" ]]; then
            printf "\nERROR: %s has no covered cytosine in any context.\n" "$sname"
            printf "The CX report is all-zero coverage, so mapping produced no usable reads.\n"
            printf "Check results/mC/reports for this sample: an empty input FASTQ (a run\n"
            printf "whose real layout does not match Read_layout is the usual cause) or a\n"
            printf "failed alignment both end up here.\n"
            exit 1
        fi

        for context in CG CHG CHH; do
            # Contexts the user didn't ask for still need their declared .bw
            # outputs (downstream heatmap/PCA rules gate on the files being
            # present), so truncate the demuxed bedGraph and let the converter
            # emit an all-zero track.
            if ! [[ " $active_contexts " == *" $context "* ]]; then
                printf "\nContext $context not in methylation_contexts; emitting empty placeholder bigwig\n"
                > "$outdir/${{sname}}__${{context}}.bedGraph"
                for strand in plus minus; do
                    > "$outdir/${{sname}}__${{context}}__${{strand}}.bedGraph"
                done
            else
                printf "\nMaking bigwig files of $context context for $sname\n"
            fi
            # bedgraph_to_bigwig.sh sorts, pads every chromosome absent from
            # the data with a zero-value base, and converts. The padding is
            # what keeps deeptools 4 from aborting computeMatrix with "The
            # passed chromosome (Chr2) was incorrect" on a track that happens
            # to have no calls on some chromosome.
            bash "{params.bg2bw}" "$outdir/${{sname}}__${{context}}.bedGraph" {input.chrom_sizes} "$outdir/${{sname}}__${{context}}.bw"
            for strand in plus minus; do
                bash "{params.bg2bw}" "$outdir/${{sname}}__${{context}}__${{strand}}.bedGraph" {input.chrom_sizes} "$outdir/${{sname}}__${{context}}__${{strand}}.bw"
            done
        done

        # Only this sample's nine bedGraphs: a *"$sname"* glob also took the
        # bedGraphs of any other sample whose name contains this one, while
        # that sample's bigwig job was still converting them.
        for context in CG CHG CHH; do
            rm -f "$outdir/${{sname}}__${{context}}.bedGraph" \
                  "$outdir/${{sname}}__${{context}}__plus.bedGraph" \
                  "$outdir/${{sname}}__${{context}}__minus.bedGraph"
        done
        touch {output.touch}
        }} 2>&1 | tee -a "{log}"
        """

if config.get('custom_script_dmrs', False):
    # Custom parameter-sweep mode — keep the single-job rule that
    # iterates parameter combinations inside R_call_DMRs_custom.R.
    rule call_DMRs_pairwise:
        """Call DMRs between two samples using DMRcaller's custom-sweep script."""
        input:
            sample1 = lambda wildcards: define_DMR_samples(wildcards.sample1),
            sample2 = lambda wildcards: define_DMR_samples(wildcards.sample2),
            chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{get_sample_info_from_name(wildcards.sample1, analysis_samples, 'ref_genome')}/chrom.sizes"
        output:
            dmr_summary = f"{RESULTS_DIR}/mC/DMRs/summary__{{sample1}}__vs__{{sample2}}__DMRs.txt"
        params:
            script = os.path.join(REPO_FOLDER, "workflow", "scripts", "R_call_DMRs_custom.R"),
            contexts = ",".join(get_methylation_contexts()),
            sample1 = lambda wildcards: wildcards.sample1,
            sample2 = lambda wildcards: wildcards.sample2,
            nb_sample1 = lambda wildcards: len(define_DMR_samples(wildcards.sample1)),
            nb_sample2 = lambda wildcards: len(define_DMR_samples(wildcards.sample2)),
            min_cytosines = get_dmr_threshold('min_cytosines'),
            q_value = get_dmr_threshold('q_value'),
            min_gap = get_dmr_threshold('min_gap'),
            min_size = get_dmr_threshold('min_size'),
            min_reads = get_dmr_threshold('min_reads'),
            # Per-context minProportionDifference. The custom sweep does not
            # support "auto" calibration (that lives in the default path), so
            # fall back to the plant-tuned defaults when min_diff is "auto".
            min_diff_spec = ",".join(
                f"{ctx}={_DMR_THRESHOLD_DEFAULTS['min_diff'][ctx] if _dmr_min_diff_auto else get_dmr_threshold('min_diff', ctx)}"
                for ctx in get_methylation_contexts()
            )
        log:
            temp(return_log_mc("{sample1}__vs__{sample2}", "DMRs", ""))
        conda: CONDA_ENV_MC
        shell:
            """
            {{
            printf "running DMRcaller for {params.sample1} vs {params.sample2}\n"
            Rscript "{params.script}" "{threads}" "{input.chrom_sizes}" "{params.contexts}" "{params.sample1}" "{params.sample2}" "{params.nb_sample1}" "{params.nb_sample2}" "{config[output_dir]}" "{params.min_cytosines}" "{params.q_value}" "{params.min_gap}" "{params.min_size}" "{params.min_reads}" "{params.min_diff_spec}" {input.sample1} {input.sample2}
            }} 2>&1 | tee -a "{log}"
            """
else:
    # Two-stage default: per-(replicate, context) caches keep replicates
    # separate so the per-pair rule can call computeDMRsReplicates with a
    # proper condition vector (beta-regression test with biological
    # variance). Pairs where either group has N<2 fall back to pooled
    # computeDMRs inside the R script. Adding a replicate to an existing
    # group creates 3 new caches and invalidates the ~9 pair rows that
    # involve that group (correct: the variance estimate changes);
    # adding a new group leaves the existing 45 pair outputs valid.
    rule cache_mc_replicate_for_context:
        """Cache one replicate's CX report filtered to one methylation
        context as an RDS, for the per-(pair, context) DMR rule.

        The script keeps the context's rows with pigz and awk before R
        parses anything, so each of a replicate's per-context jobs parses
        only its own rows, and writes the GRanges DMRcaller's readBismark
        gives, byte for byte (tests/unit/test_cache_mc_context.py). One job
        per context, rather than one per replicate writing every context,
        so a methylation_contexts change reruns only that context's jobs."""
        input:
            cx_report = lambda wildcards: cx_report_for_rep_sid(wildcards.rep_sid)
        output:
            rds = f"{RESULTS_DIR}/mC/pools/per_rep/{{rep_sid}}__{{mc_context}}.rds"
        wildcard_constraints:
            mc_context = "CG|CHG|CHH"
        params:
            script = os.path.join(REPO_FOLDER, "workflow", "scripts", "R_cache_mc_replicate_for_context.R")
        log:
            temp(return_log_mc("{rep_sid}", "cache_mc", "{mc_context}"))
        conda: CONDA_ENV_MC
        shell:
            """
            {{
            printf "Caching %s for context %s\n" "{wildcards.rep_sid}" "{wildcards.mc_context}"
            Rscript "{params.script}" "{wildcards.mc_context}" "{output.rds}" "{input.cx_report}"
            }} 2>&1 | tee -a "{log}"
            """

    rule calibrate_dmr_min_diff:
        """Estimate the noise-floor sigma for the auto min_diff calibration.

        Computes the SD of per-position between-group methylation differences.
        At most positions no real DMR exists, so the SD is measurement-noise
        dominated and naturally scales with the context's baseline methylation
        (CG > CHG > CHH). Threshold = sigma_n * sigma, floored at 0.05.
        Only triggered when dmr_thresholds.min_diff: "auto".
        """
        input:
            reps1 = lambda wildcards: rep_rds_for_group(wildcards.sample1, wildcards.mc_context),
            reps2 = lambda wildcards: rep_rds_for_group(wildcards.sample2, wildcards.mc_context),
        output:
            json = temp(f"{RESULTS_DIR}/mC/DMRs/.calib__{{sample1}}__vs__{{sample2}}__{{mc_context}}.json")
        wildcard_constraints:
            mc_context = "CG|CHG|CHH"
        params:
            script  = os.path.join(REPO_FOLDER, "workflow", "scripts", "R_calibrate_dmr_min_diff.R"),
            sigma_n = config.get('dmr_thresholds', {}).get('sigma_n', 3.0),
            n1      = lambda wildcards: len(rep_rds_for_group(wildcards.sample1, wildcards.mc_context)),
        log:
            temp(return_log_mc("{sample1}__vs__{sample2}", "DMR_calib", "{mc_context}"))
        conda: CONDA_ENV_MC
        shell:
            """
            {{
            printf "Calibrating min_diff for %s vs %s (%s)\n" "{wildcards.sample1}" "{wildcards.sample2}" "{wildcards.mc_context}"
            Rscript "{params.script}" "{wildcards.mc_context}" "{output.json}" "{params.sigma_n}" "{params.n1}" {input.reps1} {input.reps2}
            }} 2>&1 | tee -a "{log}"
            """

    rule call_DMRs_for_pair_context:
        """Call DMRs between two groups for one methylation context.

        Caller is selected by the `dmr_caller` config key (default
        "metilene"); the per-replicate RDS inputs from
        cache_mc_replicate_for_context are the same regardless. The
        metilene driver writes a TSV, calls the metilene binary, and
        parses its output; the dmrcaller driver uses
        computeDMRsReplicates (beta-regression with replicate variance,
        with pooled computeDMRs fallback when either group has N<2).
        Both scripts emit the same per-pair-context DMR table + counts
        tsv format, so the aggregator below is caller-agnostic.
        When dmr_thresholds.min_diff: "auto", the calibrate_dmr_min_diff
        rule runs first and its JSON output is read to set min_diff.
        """
        input:
            reps1 = lambda wildcards: rep_rds_for_group(wildcards.sample1, wildcards.mc_context),
            reps2 = lambda wildcards: rep_rds_for_group(wildcards.sample2, wildcards.mc_context),
            chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{get_sample_info_from_name(wildcards.sample1, analysis_samples, 'ref_genome')}/chrom.sizes",
            calib_json = lambda wildcards: (
                f"{RESULTS_DIR}/mC/DMRs/.calib__{wildcards.sample1}__vs__{wildcards.sample2}__{wildcards.mc_context}.json"
                if _dmr_min_diff_auto else []
            ),
        output:
            dmrs   = f"{RESULTS_DIR}/mC/DMRs/{{sample1}}__vs__{{sample2}}__{{mc_context}}_DMRs.txt",
            counts = temp(f"{RESULTS_DIR}/mC/DMRs/.counts__{{sample1}}__vs__{{sample2}}__{{mc_context}}.tsv")
        wildcard_constraints:
            mc_context = "CG|CHG|CHH"
        params:
            script         = call_dmrs_pair_script(),
            caller         = config.get('dmr_caller', 'metilene'),
            n1             = lambda wildcards: len(rep_rds_for_group(wildcards.sample1, wildcards.mc_context)),
            min_diff       = lambda wildcards, input: (
                _json.load(open(str(input.calib_json)))['min_diff']
                if _dmr_min_diff_auto
                else get_dmr_threshold('min_diff', wildcards.mc_context)
            ),
            min_cytosines  = get_dmr_threshold('min_cytosines'),
            bin_size       = get_dmr_threshold('bin_size'),
            q_value        = get_dmr_threshold('q_value'),
            min_gap        = get_dmr_threshold('min_gap'),
            min_size       = get_dmr_threshold('min_size'),
            min_reads      = get_dmr_threshold('min_reads'),
            maxdist        = get_dmr_threshold('maxdist'),
            valley         = lambda wildcards: get_dmr_threshold('valley',        wildcards.mc_context),
            maxseg         = lambda wildcards: get_dmr_threshold('maxseg',        wildcards.mc_context),
        log:
            temp(return_log_mc("{sample1}__vs__{sample2}", "DMRs", "{mc_context}"))
        conda: CONDA_ENV_MC
        shell:
            """
            {{
            printf "running %s for %s vs %s (%s)\n" "{params.caller}" "{wildcards.sample1}" "{wildcards.sample2}" "{wildcards.mc_context}"
            Rscript "{params.script}" "{threads}" "{wildcards.mc_context}" "{input.chrom_sizes}" "{output.dmrs}" "{output.counts}" \
              "{params.min_diff}" "{params.min_cytosines}" "{params.bin_size}" "{params.q_value}" "{params.min_gap}" "{params.min_size}" "{params.min_reads}" \
              "{params.maxdist}" "{params.valley}" "{params.maxseg}" \
              "{params.n1}" {input.reps1} {input.reps2}
            }} 2>&1 | tee -a "{log}"
            """

    rule aggregate_DMR_summaries:
        """Merge the per-context hyper/hypo counts into the per-pair
        summary file the downstream pipeline expects."""
        input:
            counts = lambda wildcards: [
                f"{RESULTS_DIR}/mC/DMRs/.counts__{wildcards.sample1}__vs__{wildcards.sample2}__{ctx}.tsv"
                for ctx in get_methylation_contexts()
            ]
        output:
            summary = f"{RESULTS_DIR}/mC/DMRs/summary__{{sample1}}__vs__{{sample2}}__DMRs.txt"
        localrule: True
        run:
            import pandas as pd
            sname = f"{wildcards.sample1}_vs_{wildcards.sample2}"
            merged = None
            for path in input.counts:
                df = pd.read_csv(path, sep='\t')
                merged = df if merged is None else merged.merge(df, on='Type')
            if merged is None:
                merged = pd.DataFrame({'Type': ['hyper', 'hypo']})
            merged.insert(0, 'Sample', sname)
            merged.to_csv(output.summary, sep='\t', index=False)

rule all_mc:
    input:
        final = lambda wildcards: define_final_mC_output(wildcards.ref_genome)
    output:
        touch = f"{RESULTS_DIR}/mC/chkpts/mC_analysis__{{analysis_name}}__{{ref_genome}}.done"
    localrule: True
    shell:
        """
        touch {output.touch}
        """

################################################################################
# Direct Methylation (dmC) Rules
# Handles both modBAM (direct methylation basecalls) and pre-computed bedMethyl inputs
################################################################################


rule download_modkit:
    """Download modkit binary from GitHub releases (not available via conda)."""
    output:
        binary = MODKIT_BIN
    params:
        version = MODKIT_VERSION
    log:
        f"{RESULTS_DIR}/logs/download_modkit_{MODKIT_VERSION}.log"
    shell:
        """
        {{
        bin_dir=$(dirname "{output.binary}")
        mkdir -p "$bin_dir"
        work=$(mktemp -d "$bin_dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT

        # u16 = Ubuntu 16 build, compatible with CentOS 7+
        MODKIT_URL="https://github.com/nanoporetech/modkit/releases/download/v{params.version}/modkit_v{params.version}_u16_x86_64.tar.gz"
        printf 'Downloading modkit v%s from %s\n' "{params.version}" "$MODKIT_URL"
        curl -fSL "$MODKIT_URL" -o "$work/modkit.tar.gz"
        tar -xzf "$work/modkit.tar.gz" -C "$work"

        # The tarball extracts to dist_modkit_v<version>_<hash>/modkit
        extracted=$(find "$work" -name modkit -type f)
        if [[ $(printf '%s\n' "$extracted" | grep -c .) -ne 1 ]]; then
            printf 'Error: expected one modkit binary in the release tarball, found:\n%s\n' "$extracted"
            exit 1
        fi
        chmod +x "$extracted"
        "$extracted" --version
        mv "$extracted" "{output.binary}"
        }} > "{log}" 2>&1
        """

def _dmc_markers(wildcards):
    d = dmc_dirs(wildcards.sample_name)
    return [os.path.join(x, LINKED) for x in (d["cdir"], d["mdir"]) if x]

rule dispatch_dmc:
    # The dmC CX report, linked from the sample cache (convert_dmc_cx) to
    # where merging, bigwigs, DMRs and stats read it. The markers go in the
    # CX and alignment directories: once the CX report is linked, the aligned
    # modBAM has served its purpose, so keep_dmc_intermediates: false lets
    # onsuccess release it (release_cached), as keep_cx_reports: false does
    # the CX report. The pileup stays cached either way, so a
    # methylation_contexts change reruns only the conversion.
    input:
        cx_report = lambda wildcards: f"{dmc_dirs(wildcards.sample_name)['cdir']}/CX_report.txt.gz"
    output:
        cx_report = maybe_temp(f"{RESULTS_DIR}/mC/dmc/cx_report__{{sample_name}}.CX_report.txt.gz", config.get('keep_cx_reports', True))
    wildcard_constraints:
        sample_name = _DMC_WC
    params:
        target = _rel_link,
        markers = _dmc_markers
    localrule: True
    shell:
        """
        ln -sfn "{params.target}" "{output.cx_report}"
        touch {params.markers}
        """

rule link_dmc_aligned:
    # Under keep_dmc_intermediates: the aligned modBAM, for IGV or modkit.
    input:
        bam = lambda wildcards: f"{dmc_dirs(wildcards.sample_name)['mdir']}/aligned.bam",
        bai = lambda wildcards: f"{dmc_dirs(wildcards.sample_name)['mdir']}/aligned.bam.bai"
    output:
        bam = f"{RESULTS_DIR}/mC/dmc/aligned__{{sample_name}}.bam",
        bai = f"{RESULTS_DIR}/mC/dmc/aligned__{{sample_name}}.bam.bai"
    wildcard_constraints:
        sample_name = _DMC_WC
    params:
        target = _rel_link
    localrule: True
    shell:
        """
        targets=({params.target})
        ln -sfn "${{targets[0]}}" "{output.bam}"
        ln -sfn "${{targets[1]}}" "{output.bai}"
        """

rule link_dmc_pileup:
    # Under keep_dmc_intermediates: the bedMethyl pileup (always cached;
    # linked into results/ only on request).
    input:
        lambda wildcards: f"{dmc_dirs(wildcards.sample_name)['pdir']}/pileup.bedmethyl.gz"
    output:
        f"{RESULTS_DIR}/mC/dmc/pileup__{{sample_name}}.bedmethyl.gz"
    wildcard_constraints:
        sample_name = _DMC_WC
    params:
        target = _rel_link
    localrule: True
    shell:
        """
        ln -sfn "{params.target}" "{output}"
        """

def _dmc_summary_input(wildcards):
    d = dmc_dirs(wildcards.sample_name)
    return [f"{d['mdir']}/summary.txt"] if d["mdir"] else []

rule dmc_summary:
    # modkit summary of the aligned modBAM (summarize_modbam), linked; a
    # pre-computed bedMethyl has none, and gets a note saying so.
    input:
        _dmc_summary_input
    output:
        f"{RESULTS_DIR}/mC/dmc/summary__{{sample_name}}.txt"
    wildcard_constraints:
        sample_name = _DMC_WC
    params:
        target = lambda wildcards, input, output: (
            os.path.relpath(input[0], os.path.dirname(output[0])) if input else "")
    localrule: True
    shell:
        """
        if [[ -n "{params.target}" ]]; then
            ln -sfn "{params.target}" "{output}"
        else
            printf "Sample: {wildcards.sample_name}\nInput type: pre-computed bedMethyl\nNote: Limited statistics available for bedMethyl input\n" > "{output}"
        fi
        """

def _dmc_counts_input(wildcards):
    d = dmc_dirs(wildcards.sample_name)
    return {"counts": f"{d['mdir']}/read_counts.txt"} if d["mdir"] else {}

rule make_mc_stats_dmc:
    """Generate mapping stats for dmC samples in Bismark-compatible format.

    Produces stats file compatible with prepping_mapping_stats rule for combined reports.
    Uses CX_report file (unified format) for coverage statistics.
    """
    input:
        unpack(_dmc_counts_input),
        cx_report = f"{RESULTS_DIR}/mC/dmc/cx_report__{{sample_name}}.CX_report.txt.gz",
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{parse_sample_name(wildcards.sample_name)['ref_genome']}/chrom.sizes"
    output:
        stat_file = f"{RESULTS_DIR}/mC/reports/summary_mC_SE_mapping_stats_{{sample_name}}.txt"
    wildcard_constraints:
        sample_name = _DMC_WC
    params:
        sample_name = lambda wildcards: wildcards.sample_name,
        group = lambda wildcards: parse_sample_name(wildcards.sample_name)['line'],
        levels = lambda wildcards: parse_sample_name(wildcards.sample_name)['levels_label'],
        sample_type = "dmC",
        replicate = lambda wildcards: parse_sample_name(wildcards.sample_name)['replicate'],
        ref_genome = lambda wildcards: parse_sample_name(wildcards.sample_name)['ref_genome'],
        counts = lambda wildcards, input: input.get("counts", ""),
        controls = lambda wildcards: conversion_control_names(wildcards.sample_name, direct=True),
        fp_method = false_positive_method("dmC")
    log:
        # kept, under a plain name (tmp__ logs are scratch): it holds the
        # warning when listed conversion controls have no call
        os.path.join(REPO_FOLDER, RESULTS_DIR, "mC", "logs", "mapping_stats_dmC__{sample_name}.log")
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        printf "\nMaking mapping statistics summary for dmC sample {params.sample_name}\n"

        genome_size=$(awk '{{sum+=$2}} END {{print sum}}' {input.chrom_sizes})

        # Read counts of a modBAM, taken when it was aligned (prepare_modbam);
        # a pre-computed bedMethyl has none (tot empty: NA columns).
        # Nothing filters dmC reads, so all pass (Passing_filtering 100%).
        counts="{params.counts}"
        tot=""; mapped=""; uniq=""
        if [[ -n "$counts" ]]; then
            tot=$(awk 'NR==2 {{print $1}}' "$counts")
            mapped=$(awk 'NR==2 {{print $2}}' "$counts")
            uniq=$(awk 'NR==2 {{print $3}}' "$counts")
        fi

        # mc_stats.awk writes the header and the row: coverage over CG calls
        # and the genome size, and the False_positive_rate on the control
        # chromosomes, which reach it through the environment (empty when the
        # genome sets none: not applicable).
        zcat {input.cx_report} | MC_CONTROLS={params.controls:q} awk -v mode=dmc -v l={params.group} -v t={params.levels} -v s={params.sample_type} -v r={params.replicate} -v g={params.ref_genome} -v x="$tot" -v z="$mapped" -v u="$uniq" -v gs="$genome_size" -v name={params.sample_name} -v method={params.fp_method:q} -f "{MC_STATS_AWK}" > "{output.stat_file}"

        printf "\ndmC stats complete\\n"
        }} 2>&1 | tee "{log}"
        """

