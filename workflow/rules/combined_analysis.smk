
import re
from scripts.config_validation import upset_settings
from scripts.target_regions import (
    group_labels as target_group_labels,
    group_renames as target_group_renames,
    header_flag as target_header_flag,
    internal_labels as target_internal_labels,
    passes as target_passes,
    strand_classes as target_strand_classes_of,
)

# Scripts the matrix rules run, named in their shell text rather than as
# params: a moved checkout or a reinstalled epicc changes the path, and a
# param would rerun every computeMatrix (as JASPAR_SCRIPT does for tomtom).
TARGET_REGIONS_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "target_regions.py")
MATRIX_GROUP_ORDER_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "matrix_group_order.py")

# UpSet plot options, checked at startup.
try:
    UPSET = upset_settings(config)
except ValueError as e:
    sys.exit(f"ERROR: {e}")

def return_log_combined(analysis_name, genome, types):
    return os.path.join(REPO_FOLDER, RESULTS_DIR,"combined","logs",f"tmp__{analysis_name}__{genome}__{types}.log")

def heatmap_target_files():
    """heatmap_target_file as a list: one path, or several (`epicc output
    --input-file a.bed,b.bed`), each a region group of the heatmap/profile."""
    value = config['heatmap_target_file']
    if isinstance(value, (list, tuple)):
        return [str(v) for v in value]
    return [str(value)]

def heatmap_target_labels():
    """heatmap_target_labels (`epicc output --region-labels`): one region
    label per heatmap target file, or None for the default names."""
    value = config.get('heatmap_target_labels')
    if value in (None, "", []):
        return None
    if isinstance(value, str):
        # blank entries dropped, as --region-labels and the builder do
        value = [v.strip() for v in value.split(",") if v.strip()]
    if not isinstance(value, (list, tuple)):
        sys.exit(f"ERROR: heatmap_target_labels must be a list of labels, got {value!r}")
    if any(not isinstance(v, str) for v in value):
        sys.exit("ERROR: heatmap_target_labels: put the labels in quotes in the options file; YAML takes "
                 f"some names as numbers or dates, got {value!r}")
    return list(value)

def define_combined_target_files(wildcards):
    """The BED file(s) of a matrix target, one per region group, in order."""
    if wildcards.target_name == config['heatmap_target_file_label']:
        return heatmap_target_files()
    return [define_combined_target_file(wildcards)]

def target_region_groups(wildcards):
    """[(path, group label)] of a matrix target (target_regions.group_labels)."""
    paths = define_combined_target_files(wildcards)
    given = heatmap_target_labels() if wildcards.target_name == config['heatmap_target_file_label'] else None
    # Checked here, when a target needs the groups, not at startup: a run
    # that never draws the heatmap target isn't stopped by its files or
    # labels. An exit, not a ValueError, so the message comes without a
    # Snakemake traceback.
    try:
        labels = target_group_labels(paths, wildcards.target_name, given)
    except ValueError as e:
        sys.exit(f"ERROR: heatmap_target_file / heatmap_target_labels: {e}")
    return list(zip(paths, labels))

def define_combined_target_file(wildcards):
    heatname = config['heatmap_target_file_label']
    browsername = config['browser_target_file_label']
    target_name = wildcards.target_name
    ref_genome = wildcards.ref_genome
    
    if target_name == heatname:
        files = heatmap_target_files()
        if len(files) > 1:
            raise ValueError(
                f"{target_name}: several heatmap target files make region groups of a "
                "heatmap or profile only; give one file for other plots.")
        return files[0]
    elif target_name == browsername:
        return config['browser_target_file']
    elif target_name == "full_chromosomes":
        return f"{RESULTS_DIR}/combined/bedfiles/full_chromosomes__{ref_genome}.bed"
    elif target_name.startswith("combined_peaks"):
        file = f"{RESULTS_DIR}/combined/bedfiles/{target_name}__{ref_genome}.bed"
    elif target_name.startswith("combined_clusters"):
        file = f"{RESULTS_DIR}/combined/bedfiles/{target_name}__{ref_genome}.bed"
    elif target_name.startswith("combined_TSS"):
        file = f"{RESULTS_DIR}/combined/bedfiles/{target_name}__{ref_genome}.bed"
    elif target_name.startswith("all_genes") or target_name.startswith("protein_coding_genes"):
        file = f"{RESULTS_DIR}/combined/bedfiles/{ref_genome}__{target_name}.bed"
    elif te_suffix_from_target(target_name) is not None:
        # all_TEs -> <G>__TE_file.bed, all_TEs_<tag> -> <G>__TE_file_<tag>.bed
        file = te_bed_path(GENOMES_DIR, ref_genome, te_suffix_from_target(target_name))
    else:
        raise ValueError(   
            f"{target_name} does not match possible files. It can be 'combined_peaks', 'combined_clusters', 'all_genes', 'all_TEs'" 
            "'full_chromosomes' or the value of 'heatmap_target_file_label' or 'browser_target_file_label' in the options file"
        )
    
    return file

def get_heatmap_param(matrix, key):
    return config['heatmaps'][matrix][key]

def target_strand_classes(wildcards):
    """The strand classes is_stranded found in each file of a matrix target.

    A strand check older than its file is out of date (the file was edited
    since): the classes are then worked out from the file, as is_stranded
    does."""
    classes = []
    for path in define_combined_target_files(wildcards):
        check = checkpoints.is_stranded.get(bedfile=path).output[0]
        with open(check) as f:
            found = f.read().split()
        if os.path.getmtime(check) < os.path.getmtime(path):
            found = target_strand_classes_of(path, target_header_flag(path))
        classes.append(found)
    return classes

def target_matrix_passes(wildcards):
    """The computeMatrix strand passes of a matrix target (target_regions.passes)."""
    return target_passes(target_strand_classes(wildcards), stranded=config['stranded_heatmaps'])

def get_matrix_inputs(wildcards):
    # One matrix per strand pass: plus and minus fold into one group per
    # target file, regions with no strand ('.', '?') make a group of their own
    # -- see target_regions.py.
    prefix = f"{RESULTS_DIR}/combined/matrix/matrix_{wildcards.matrix_param}__{wildcards.env}__{wildcards.analysis_name}__{wildcards.ref_genome}__{wildcards.target_name}"
    return [f"{prefix}__{p}.gz" for p in target_matrix_passes(wildcards)]

def rampage_samples_with_tss(ref_genome):
    """The merged RAMPAGE samples of a genome that have an RNA-seq sample to
    call their TSS against."""
    rampage = analysis_samples[(analysis_samples['Assay'] == "RAMPAGE") & (analysis_samples['Genome'] == ref_genome)]
    return rampage[[bool(rampage_control_bams(m, samples)) for m in rampage['mapped_name']]].copy()

def define_samples_for_upset(wildcards, string):
    # One entry per UpSet sample: its label components (build_plot_labels),
    # file and type. type is None for sRNA, whose plotted columns are the label
    # per size class.
    entries = []
    types = set()
    ref_genome = wildcards.ref_genome
    globenv = wildcards.env
    allreps = UPSET['allreps']
    if globenv == "all_chip":
        filtered_analysis_samples = analysis_samples[ (analysis_samples['env'].isin(["ChIP","ATAC"])) & (analysis_samples['Genome'] == ref_genome) ].copy()
    elif globenv == "RAMPAGE":
        filtered_analysis_samples = rampage_samples_with_tss(ref_genome)
    else:
        filtered_analysis_samples = analysis_samples[ (analysis_samples['env'] == globenv) & (analysis_samples['Genome'] == ref_genome) ].copy()
    for _, row in filtered_analysis_samples.iterrows():
        if row.env in ["ChIP", "ATAC"]:
            if allreps:
                for sid in get_replicate_sample_ids(row['mapped_name'], samples):
                    peaktype = get_peaktype_for_env(row['mapped_name'], row.env)
                    file = (f"{RESULTS_DIR}/{row.env}/peaks/{_peak_prefix_for_sample(sid, row.env)}"
                            f"__final__{sid}_peaks.{peaktype}Peak")
                    rep = parse_sample_name(sid)['Replicate_ID']
                    entries.append(dict(levels=row.Levels, mark=row.sample_type, assay=row.Assay, replicate=rep,
                                        sid=sid, file=file, type=row.sample_type, group=row['mapped_name']))
                    types.add(row.sample_type)
            else:
                file = f"{RESULTS_DIR}/{row.env}/peaks/selected_peaks__{row['mapped_name']}.bedPeak"
                entries.append(dict(levels=row.Levels, mark=row.sample_type, assay=row.Assay,
                                    sid=row['mapped_name'], file=file, type=row.sample_type, group=row['mapped_name']))
                types.add(row.sample_type)
        elif globenv == "RAMPAGE":
            if allreps:
                for sid in get_replicate_sample_ids(row['mapped_name'], samples):
                    if not rampage_control_bams(sid, samples):
                        continue
                    file = f"{RESULTS_DIR}/RNA/TSS/TSS__final__{sid}_peaks.narrowPeak"
                    rep = parse_sample_name(sid)['Replicate_ID']
                    entries.append(dict(levels=row.Levels, mark=row.sample_type, assay=row.Assay, replicate=rep,
                                        sid=sid, file=file, type=row.levels_label, group=row['mapped_name']))
                    types.add(f"{row.levels_label}")
            else:
                file = f"{RESULTS_DIR}/RNA/TSS/TSS__merged__{row['mapped_name']}_peaks.narrowPeak"
                entries.append(dict(levels=row.Levels, mark=row.sample_type, assay=row.Assay,
                                    sid=row['mapped_name'], file=file, type=row.levels_label, group=row['mapped_name']))
                types.add(f"{row.levels_label}")
        elif row.env == "sRNA":
            for sid in get_replicate_sample_ids(row['mapped_name'], samples):
                file = f"{RESULTS_DIR}/sRNA/mapped/{sid}/clusters.bed"
                rep = parse_sample_name(sid)['Replicate_ID']
                entries.append(dict(levels=row.Levels, mark=row.sample_type, assay=row.Assay, replicate=rep,
                                    sid=sid, file=file, type=None, group=row['mapped_name']))

    labels = build_plot_labels(entries)
    check_unique_labels(labels, f"the {globenv} UpSet plot")
    files = [e["file"] for e in entries]
    # The merged peak/cluster/TSS file names each sample by its sample id, not
    # its label, so the expensive merge never depends on how labels are
    # spelled; plotting_upset_regions swaps the ids for labels ('relabel').
    keys = [e["sid"] for e in entries]
    names = [f"{key}:{file}" for key, file in zip(keys, files)]
    if globenv == "sRNA":
        # clusters.bed classes clusters by ShortStack's DicerCall
        dicer_min, dicer_max = SHORTSTACK_DICER
        types = [f"{s}nt" for s in range(dicer_min, dicer_max + 1)]
        types += ["MIRNA", "Others"]
        ordered = ":".join(types)
        # combine_clusterfiles suffixes each label with the cluster's size class
        # (clusters.bed column 4), so the plotted column is '{label}_{type}'.
        label_types = {f"{label}_{t}": t for label in labels for t in types}
    else:
        ordered = ":".join(sorted(types))
        label_types = {label: e["type"] for label, e in zip(labels, entries)}

    if string == "pairs":
        return names
    elif string == "labels":
        return labels
    elif string == "files":
        return files
    elif string == "types":
        return ordered
    elif string == "label_types":
        # Explicit label->type map for the UpSet scripts: a type can be a
        # substring of another (H3K9me / H3K9me2), so the scripts can't
        # recover it by matching on the label text.
        return ",".join(f"{label}={t}" for label, t in label_types.items())
    elif string == "sample_groups":
        # "set label=sample label": replicates of one sample share a band;
        # sample labels from one entry per sample, without the replicate.
        firsts = {}
        for e in entries:
            if e.get("group"):
                firsts.setdefault(e["group"], e)
        groups = list(firsts)
        sample_labels = build_plot_labels([dict(firsts[g], replicate="", sid=g) for g in groups])
        by_group = dict(zip(groups, sample_labels))
        return ",".join(f"{label}={by_group[e['group']]}"
                        for label, e in zip(labels, entries) if e.get("group"))
    elif string == "relabel":
        # "id=label,id=label" for the Samples column of the merged file
        # (recode_sample_ids in upset_common.R; sRNA's '{id}_{class}' columns
        # are resolved there).
        return ",".join(f"{key}={label}" for key, label in zip(keys, labels))

def define_upset_script(wildcards):
    globenv = wildcards.env
    if globenv in ["all_chip", "ChIP", "ATAC", "RAMPAGE"]:
        script = os.path.join(REPO_FOLDER,"workflow","scripts","R_Upset_plot_regions.R")
    elif globenv == "sRNA":
        script = os.path.join(REPO_FOLDER,"workflow","scripts","R_Upset_plot_clusters.R")

    return script

import shlex
from scripts.config_validation import browser_entry, range_for
from scripts.plot_colours import (annotation_colours, browser_track_palette,
                                  replicate_shades, track_colours)
# Genes and TEs tracks of the browsers: browser_colors over the defaults.
BROWSER_ANNOTATION_COLOURS = annotation_colours(BROWSER_COLORS)
from types import SimpleNamespace
from scripts.plot_order import (
    sample_keys as plot_sample_keys,
    column_key as plot_column_key,
    colour_order as plot_colour_order,
)

# Sample colours: matplotlib's tab10 for up to 10 samples (10 distinct hues),
# tab20 past that (which pairs a dark and a light shade of one hue for
# neighbouring samples), as hex
_PALETTES = {
    "tab10": [
        "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
        "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
    ],
    "tab20": [
        "#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c",
        "#98df8a", "#d62728", "#ff9896", "#9467bd", "#c5b0d5",
        "#8c564b", "#c49c94", "#e377c2", "#f7b6d2", "#7f7f7f",
        "#c7c7c7", "#bcbd22", "#dbdb8d", "#17becf", "#9edae5",
    ],
}

def sample_palette(n):
    """The palette that colours n samples: tab10 up to its 10 hues, else tab20."""
    return "tab10" if n <= len(_PALETTES["tab10"]) else "tab20"

def assign_colors(keys, cmap_name="tab20", ordered=False):
    """Palette colours in key order: sorted, or as given (`ordered`, keys
    already unique and in plot order)."""
    pal = _PALETTES[cmap_name]
    colors = {}
    for i, key in enumerate(keys if ordered else sorted(set(keys))):
        colors[key] = pal[i % len(pal)]
    return colors

def browser_marks(ref_genome):
    """The marks a genome's browsers can draw, in the browser's order (ChIP
    marks, ATAC, RNA assays, sRNA sizes, mC contexts, each alphabetical, as
    _plot_columns orders them): what the default track colours are assigned
    over."""
    g = analysis_samples[analysis_samples["Genome"] == ref_genome]
    envs = set(g["env"])
    return (sorted(set(g.loc[g["env"] == "ChIP", "sample_type"]))
            + (["ATAC"] if "ATAC" in envs else [])
            + sorted(set(g.loc[g["env"] == "RNA", "Assay"]))
            + (sorted(f"sRNA_{n}nt" for n in config["srna_heatmap_sizes"]) if "sRNA" in envs else [])
            + (sorted(f"m{c}" for c in get_methylation_contexts()) if "mC" in envs else []))

def define_key_for_plots(wildcards, string):
    if string == "display":
        # Display rows for the heatmap and profile plots, "key<TAB>label<TAB>
        # colour<TAB>track<TAB>series<TAB>type<TAB>row<TAB>colour_label<TAB>
        # dash_label<TAB>heatmap_min<TAB>heatmap_max<TAB>profile_min<TAB>
        # profile_max" per matrix column (type: the data type that picks a
        # heatmap column's colours and interpolation -- ChIP, ATAC, RNAseq,
        # RAMPAGE, sRNA, or the mC context; row: Profile__'s row of panels;
        # colour_label / dash_label: the profile legends; heatmap_* /
        # profile_*: the epicc output --heatmap-plot-range / --profile-plot-range
        # of the column, blank for none), looked up by key at plot time
        # (matrix_sample_labels.py). The plot rules don't know whether the
        # matrix came from the unstranded pass or the plus/minus/nostrand
        # passes, which carry different columns, so both are listed; keys they
        # share map to the same row. One pass per strand layout builds every
        # column at once.
        #
        # Rows come in plot order (plot_order), which matrix_sample_labels.py
        # keeps and the R plots draw in; the matrices keep their own column
        # order, so an order change reruns plots only. A column's sort key
        # does not depend on the pass, so merging both passes by key keeps
        # each matrix's columns in plot order.
        rows = {}
        for s in ("unstranded", "plus"):
            c = _plot_columns(SimpleNamespace(ref_genome=wildcards.ref_genome, env=wildcards.env, strand=s))
            for sortkey, key, *rest in zip(c["sortkeys"], c["keys"], c["labels"], c["colors"],
                                           c["tracks"], c["series"], c["dtypes"],
                                           c["panel_rows"], c["colour_labels"], c["dash_labels"],
                                           c["heatmap_min"], c["heatmap_max"],
                                           c["profile_min"], c["profile_max"]):
                rows.setdefault(key, (sortkey, rest))
        ordered = sorted(rows.items(), key=lambda kv: kv[1][0])
        return "\n".join("\t".join([key] + rest) for key, (_, rest) in ordered)
    c = _plot_columns(wildcards)
    if string == "table":
        # What prep_browser_on_region extracts: no labels or colours, so the
        # extraction never reruns over a label change.
        table_name = f"{RESULTS_DIR}/combined/matrix/sample_table__{wildcards.target_name}__{wildcards.regionID}__{wildcards.env}__{wildcards.analysis_name}__{wildcards.ref_genome}.tab"
        os.makedirs(os.path.dirname(table_name), exist_ok=True)
        tab = pd.DataFrame({
            "bigwigs": c["bigwigs"],
            "keys": c["keys"],
            "marks": c["tracks"],
        })
        tab.to_csv(table_name, sep="\t", index=False, header=False)
        return table_name
    if string == "browser_display":
        # "key<TAB>label<TAB>back<TAB>track<TAB>fill+<TAB>fill-<TAB>ymin<TAB>ymax"
        # per browser track, in plot order (plot_order), joined onto the
        # extracted tracks by make_single_loci_browser_plot, which draws them in
        # this order; ymin/ymax are the epicc output --browser-plot-range of the track
        # (blank: the range prep_browser_on_region worked out).
        rows = list(zip(c["keys"], c["labels"], c["colors"], c["trackcolors"],
                        c["fillcolorsplus"], c["fillcolorsminus"], c["browser_min"], c["browser_max"]))
        return "\n".join("\t".join(rows[i]) for i in c["plot_index"])
    return c[string]

def _plot_columns(wildcards):
    """Every per-column list of one plot, in column order, built in one pass:
    bigwigs, keys, labels, series, tracks (each column's mark: mCG, H3K9me2,
    RNAseq_plus, ...), colors (tab20 keyed on levels_label, the browser
    backgrounds too, so a genotype keeps one colour everywhere), and the
    browser's track/fill colours."""
    unique_chip = set()
    unique_rna = set()
    unique_srna = set()
    unique_mc = set()
    # One entry per plotted track, grouped by mark. Labels are made unique only
    # once every entry is in, so everything keyed by label is built afterwards
    # from these entries, in the same order as the bigwigs.
    grouped = defaultdict(list)
    srna_sizes = config['srna_heatmap_sizes']   # ints: the Snakefile writes back SRNA_HEATMAP_SIZES
    plot_allreps = config['plot_allreps']
    mc_contexts = get_methylation_contexts()
    ref_genome = wildcards.ref_genome
    globenv = wildcards.env
    strand = getattr(wildcards, "strand", "unstranded")
    # The 'nostrand' pass covers regions whose strand is '.' or '?', so sense is
    # undefined for them. rbind requires every matrix it merges to carry the same
    # samples in the same order, so this pass cannot emit both strands the way
    # 'unstranded' does -- it takes the plus track, the coordinate-forward one,
    # which is also the orientation computeMatrix gives an unstranded region.
    if strand == "nostrand":
        strand = "plus"

    def _data_type(row, mark):
        # The display table's type: picks a heatmap column's colours and
        # interpolation (theme: looked up by mark, then type, then mC for a
        # context, then default) and, under heatmaps_scales: default, the
        # columns that share a colour range. The env, the context for mC, and
        # for RNA the assay (RNAseq or RAMPAGE, whose signal ranges differ).
        if row.env == "mC":
            return mark
        if row.env == "RNA":
            return row.Assay
        return row.env

    # Replicate position of each Sample_ID of the row being added, for the
    # plot order of all-replicates plots.
    rep_pos = {}

    def add(group, row, sid, bw, mark, rep="", track=None, suffix=""):
        track = track or mark
        # The key names a column in every data file (matrix, browser scratch
        # tracks) so they never depend on the label. Its last '__' field is the
        # track, which computing_matrix_scales reads back.
        grouped[group].append({"bw": bw, "levels": row.Levels, "mark": mark,
                               "assay": row.Assay, "replicate": rep, "sid": sid,
                               "suffix": suffix, "track": track, "key": f"{sid}__{track}",
                               "type": row.levels_label,
                               "dtype": _data_type(row, mark),
                               # plot order (column_key in plot_order.py)
                               "name": row.mapped_name, "family": row.env,
                               "sheet_row": getattr(row, "sheet_row", None),
                               "rep": rep_pos.get(sid, 0),
                               "strand": 1 if suffix == "_minus" else 0})

    def add_pair(group, row, sid, bw1, bw2, mark, rep=""):
        add(group, row, sid, bw1, mark, rep, f"{mark}_plus", "_plus")
        add(group, row, sid, bw2, mark, rep, f"{mark}_minus", "_minus")

    if globenv == "all":
        filtered_analysis_samples = analysis_samples[ analysis_samples['Genome'] == ref_genome ].copy()
    elif globenv == "most":
        filtered_analysis_samples = analysis_samples[ (analysis_samples['env'] != "mC") & (analysis_samples['Genome'] == ref_genome) ].copy()
    else:
        filtered_analysis_samples = analysis_samples[ (analysis_samples['env'] == globenv) & (analysis_samples['Genome'] == ref_genome) ].copy()
    for _, row in filtered_analysis_samples.iterrows():
        name = row['mapped_name']
        rep_ids = get_replicate_sample_ids(name, samples)
        rep_pos = {sid: i for i, sid in enumerate(rep_ids)}
        if row.env == "ChIP":
            unique_chip.add(row.sample_type)
            if not plot_allreps:
                bw = f"{RESULTS_DIR}/{row.env}/tracks/FC__merged__{row['mapped_name']}.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/FC__final__{rep_ids[0]}.bw"
                add(f"chip_{row.sample_type}", row, name, bw, row.sample_type)
            else:
                for sid in rep_ids:
                    bw = f"{RESULTS_DIR}/{row.env}/tracks/FC__final__{sid}.bw"
                    rep = parse_sample_name(sid)['Replicate_ID']
                    add(f"chip_{row.sample_type}", row, sid, bw, row.sample_type, rep)

        elif row.env == "RNA":
            unique_rna.add(row.Assay)
            strandedness = config['rna_tracks'][row.Assay]['strandedness']
            if strandedness == "unstranded":
                if not plot_allreps:
                    bw = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__unstranded.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__unstranded.bw"
                    add(row.Assay, row, name, bw, row.Assay)
                else:
                    for sid in rep_ids:
                        bw = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__unstranded.bw"
                        rep = parse_sample_name(sid)['Replicate_ID']
                        add(row.Assay, row, sid, bw, row.Assay, rep)
            elif strand == "unstranded":
                if not plot_allreps:
                    bw1 = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__plus.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__plus.bw"
                    bw2 = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__minus.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__minus.bw"
                    add_pair(row.Assay, row, name, bw1, bw2, row.Assay)
                else:
                    for sid in rep_ids:
                        bw1 = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__plus.bw"
                        bw2 = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__minus.bw"
                        rep = parse_sample_name(sid)['Replicate_ID']
                        add_pair(row.Assay, row, sid, bw1, bw2, row.Assay, rep)
            else:
                if not plot_allreps:
                    bw = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__{strand}.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__{strand}.bw"
                    add(row.Assay, row, name, bw, row.Assay)
                else:
                    for sid in rep_ids:
                        bw = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__{strand}.bw"
                        rep = parse_sample_name(sid)['Replicate_ID']
                        add(row.Assay, row, sid, bw, row.Assay, rep)

        elif row.env == "sRNA":
            for size in srna_sizes:
                mark = f"sRNA_{size}nt"
                unique_srna.add(mark)
                if strand == "unstranded":
                    if not plot_allreps:
                        bw1 = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__{size}nt__plus.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__{size}nt__plus.bw"
                        bw2 = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__{size}nt__minus.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__{size}nt__minus.bw"
                        add_pair(mark, row, name, bw1, bw2, mark)
                    else:
                        for sid in rep_ids:
                            bw1 = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__{size}nt__plus.bw"
                            bw2 = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__{size}nt__minus.bw"
                            rep = parse_sample_name(sid)['Replicate_ID']
                            add_pair(mark, row, sid, bw1, bw2, mark, rep)
                else:
                    if not plot_allreps:
                        bw = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__{size}nt__{strand}.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__{size}nt__{strand}.bw"
                        add(mark, row, name, bw, mark)
                    else:
                        for sid in rep_ids:
                            bw = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__{size}nt__{strand}.bw"
                            rep = parse_sample_name(sid)['Replicate_ID']
                            add(mark, row, sid, bw, mark, rep)

        elif row.env == "mC":
            if not plot_allreps:
                for context in mc_contexts:
                    unique_mc.add(f"m{context}")
                    bw = f"{RESULTS_DIR}/{row.env}/tracks/{row['mapped_name']}__{context}.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/{row.env}/tracks/{rep_ids[0]}__{context}.bw"
                    add(f"m{context}", row, name, bw, f"m{context}")
            else:
                for sid in rep_ids:
                    for context in mc_contexts:
                        unique_mc.add(f"m{context}")
                        bw = f"{RESULTS_DIR}/{row.env}/tracks/{sid}__{context}.bw"
                        rep = parse_sample_name(sid)['Replicate_ID']
                        add(f"m{context}", row, sid, bw, f"m{context}", rep)

        elif row.env == "ATAC":
            if not plot_allreps:
                bw = f"{RESULTS_DIR}/ATAC/tracks/coverage__merged__{row['mapped_name']}.bw" if len(rep_ids) >=2 else f"{RESULTS_DIR}/ATAC/tracks/coverage__final__{rep_ids[0]}.bw"
                add("atac", row, name, bw, "ATAC")
            else:
                for sid in rep_ids:
                    bw = f"{RESULTS_DIR}/ATAC/tracks/coverage__final__{sid}.bw"
                    rep = parse_sample_name(sid)['Replicate_ID']
                    add("atac", row, sid, bw, "ATAC", rep)

    order = ( [f"chip_{chip}" for chip in sorted(unique_chip)] + ["atac"] + sorted(unique_rna) + sorted(unique_srna) + sorted(unique_mc) )
    entries = sum([grouped.get(group, []) for group in order], [])
    bigwigs = [e["bw"] for e in entries]
    keys = [e["key"] for e in entries]
    check_unique_labels(keys, f"the {globenv} plot keys")
    # A label shows each component that varies across this plot's samples
    # (build_plot_labels). Colour stays keyed on the full levels_label, so a
    # genotype keeps one colour across plots whatever its label shows.
    labels = build_plot_labels(entries)
    # The line name across the methylation-context panels of one plot
    # (plot_profile_by_context in plot_profile.R): the label without its mark.
    series = build_plot_labels(entries, omit=("mark",))
    check_unique_labels(labels, f"the {globenv} plots")

    # Plot order (plot_order): data steps take the lists above in this fixed
    # order; plots are drawn in sortkeys order. Sample keys and colours are
    # worked out over every analysis sample of the genome, so a sample keeps
    # its place and its colour in every plot of the run.
    genome_samples = analysis_samples[analysis_samples['Genome'] == ref_genome]
    genome_names = genome_samples["mapped_name"].tolist()
    sheet_rows = (genome_samples["sheet_row"].tolist() if "sheet_row" in genome_samples.columns
                  else [None] * len(genome_names))
    s_keys = plot_sample_keys(list(zip(genome_names, genome_samples["Levels"].tolist(), sheet_rows)),
                              PLOT_ORDER)
    first_row = {}
    for e in entries:
        if e["sheet_row"] is not None:
            first_row[e["mark"]] = min(first_row.get(e["mark"], e["sheet_row"]), e["sheet_row"])
    sortkeys = [plot_column_key(e, PLOT_ORDER, s_keys, first_row) for e in entries]
    plot_index = sorted(range(len(entries)), key=lambda i: sortkeys[i])
    types = plot_colour_order(genome_names, genome_samples["levels_label"].tolist(), PLOT_ORDER, s_keys)
    genome_types = types
    # tab20 repeats past 20 colours: when the genome has more levels than
    # that, colour each plot over its own samples (in the same order) so no
    # two of them share one, at the cost of a sample's colour across plots.
    if len(types) > len(_PALETTES["tab20"]):
        shown = {e["type"] for e in entries}
        types = [t for t in types if t in shown]

    back_palette = assign_colors(types, sample_palette(len(genome_types)), ordered=True)
    # Browser line colours, one per mark of the genome (not of this plot), so
    # a mark keeps its colour in every browser of the run: the palette of the
    # browser_colors `default` entry, Set2 then Dark2 without one.
    track_palette = browser_track_palette(browser_marks(ref_genome), BROWSER_COLORS.get("default"))

    backcolors = [back_palette[e["type"]] for e in entries]
    # All-replicates plots: one tab10 hue per sample and a shade per replicate
    # (plot_colours.py), worked out over every replicate of the genome so a
    # replicate keeps its shade in every plot; identical colours when the
    # shades can't stay nearer their own sample than any other.
    # Over the genome's samples, not only the plot's: past 10 of them (so past
    # tab20's 20 too) every replicate keeps its sample's colour.
    shades = replicate_colours(ref_genome, genome_types) if plot_allreps else None
    if shades:
        backcolors = [shades.get((e["type"], e["replicate"]), back_palette[e["type"]])
                      for e in entries]
    # The legends of the line-per-column profiles: colour = sample (with the
    # replicate when shaded), dash = mark (legend_labels); with replicates but
    # no shades (past 10 samples, or shades too close to another sample), the
    # replicate joins the dash, so a sample's replicates stay apart.
    colour_labels, dash_labels = legend_labels(
        entries, by_replicate=bool(shades), replicate_dash=bool(plot_allreps and not shades))
    # Profile__ draws a row of panels per mark (plot_order.group_by: mark) or
    # per sample (group_by: sample).
    panel_rows = [e["mark"] if PLOT_ORDER["group_by"] == "mark" else e["type"] for e in entries]
    # epicc output --heatmap-plot-range / --profile-plot-range /
    # --browser-plot-range: the axis range of a column's mark or type, per
    # kind of plot ("" = none).
    plot_ranges = {}
    for kind in ("heatmap", "profile", "browser"):
        rs = [range_for(PLOT_RANGES[kind], e["dtype"], e["mark"]) for e in entries]
        plot_ranges[f"{kind}_min"] = ["" if r is None else repr(r[0]) for r in rs]
        plot_ranges[f"{kind}_max"] = ["" if r is None else repr(r[1]) for r in rs]
    # Browser line and fills: the browser_colors entry of the mark, else of its
    # data type (browser_entry), its fields left out derived from the line as
    # the default palette's are (plot_colours.track_colours; RNA and sRNA fill
    # below the baseline, their minus strand, as above it).
    browser = [track_colours(browser_entry(BROWSER_COLORS, e["dtype"], e["mark"]),
                             track_palette[e["mark"]],
                             e["mark"] in unique_rna or e["mark"] in unique_srna)
               for e in entries]
    trackcolors = [b[0] for b in browser]
    fillcolorsplus = [b[1] for b in browser]
    fillcolorsminus = [b[2] for b in browser]
    alignedmarks = [e["track"] for e in entries]
    dtypes = [e["dtype"] for e in entries]

    return {
        "bigwigs": bigwigs, "keys": keys, "labels": labels, "series": series,
        "tracks": alignedmarks, "dtypes": dtypes, "colors": backcolors, "trackcolors": trackcolors,
        "fillcolorsplus": fillcolorsplus, "fillcolorsminus": fillcolorsminus,
        "sortkeys": sortkeys, "plot_index": plot_index,
        "colour_labels": colour_labels, "dash_labels": dash_labels, "panel_rows": panel_rows,
        **plot_ranges,
    }

def replicate_colours(ref_genome, types):
    """{(levels_label, replicate): colour} for all-replicates plots of a
    genome, over the samples in colour order `types`, or None
    (plot_colours.replicate_shades)."""
    genome_samples = analysis_samples[analysis_samples['Genome'] == ref_genome]
    reps = {t: [] for t in types}
    for name, label in zip(genome_samples["mapped_name"], genome_samples["levels_label"]):
        if label not in reps:
            continue
        for sid in get_replicate_sample_ids(name, samples):
            rep = parse_sample_name(sid)['Replicate_ID']
            if rep not in reps[label]:
                reps[label].append(rep)
    return replicate_shades([(t, sorted(r, key=natural_key)) for t, r in reps.items()])

def natural_key(text):
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", str(text))]

def define_browser_target_file(wildcards):
    """The regions of a browser plot. The browser's own file comes first: the
    heatmap's may have the same label."""
    if wildcards.target_name == config['browser_target_file_label']:
        return config['browser_target_file']
    return define_combined_target_file(wildcards)

def define_individual_browser_plots(wildcards):
    target_file = define_browser_target_file(wildcards)
    if target_file != config['browser_target_file']:
        # waits for a file the run makes
        checkpoints.is_stranded.get(bedfile=target_file)
    try:
        lines = browser_region_lines(target_file)
    except ValueError as e:
        sys.exit(f"Error: {e}")
    return [f"{RESULTS_DIR}/combined/plots/single_browser__{wildcards.target_name}__line{number}"
            f"__{wildcards.env}__{wildcards.analysis_name}__{wildcards.ref_genome}.pdf" for number in lines]

# User BED files drawn as extra annotation rows on every browser plot
# (browser_extra_tracks; validated at startup by check_extra_output_files).
from scripts.browser_extra_tracks import normalize_extra_tracks
BROWSER_EXTRA_TRACKS = [
    dict(t, file=resolve_repo_data(t["file"]))
    for t in normalize_extra_tracks(config.get("browser_extra_tracks"))
]

def get_TE_file(wildcards):
    ref_genome = wildcards.ref_genome
    if config['browser_TE_file'] and te_source_for(ref_genome):
        return te_bed_for(ref_genome)
    return []

def define_input_for_pca(wildcards, string):
    # One bigwig per replicate, controls included: for ChIP and ATAC the
    # replicate coverage track (CPM by default, chip_tracks / atac_tracks), so
    # libraries of different depths are comparable -- raw multiBamSummary
    # counts put the deepest library (a WCE) alone on PC1 -- and the BAMs,
    # which keep_final_bams: false releases, are not needed; for mC the
    # context track.
    tracks = []
    # keys name the samples in the summary matrix; labels are applied only by
    # plotPCA, so a label change reruns the plot, not the summary.
    keys = []
    entries = []
    groups = []
    ref_genome = wildcards.ref_genome
    globenv = wildcards.env

    if globenv in ["mCG", "mCHG", "mCHH"]:
        filtered_samples = samples[ (samples['env'] == "mC") & (samples['Genome'] == ref_genome) ]
        context = globenv[1:]
        for _, row in filtered_samples.iterrows():
            tracks.append(f"{RESULTS_DIR}/mC/tracks/{row['mapped_name']}__{context}.bw")
            keys.append(row['mapped_name'])
            entries.append(dict(levels=row.Levels, mark=globenv, assay=row.Assay,
                                replicate=row.Replicate_ID, sid=row.Sample_ID))
            groups.append(f"{row.levels_label}")
    elif globenv in ["ChIP", "ATAC", "all_chip"]:
        envs = ["ChIP", "ATAC"] if globenv == "all_chip" else [globenv]
        filtered_samples = samples[ (samples['env'].isin(envs)) & (samples['Genome'] == ref_genome) ]
        for _, row in filtered_samples.iterrows():
            name = row['mapped_name']
            tracks.append(f"{RESULTS_DIR}/ChIP/tracks/coverage__{name}.bw" if row.env == "ChIP"
                          else f"{RESULTS_DIR}/ATAC/tracks/coverage__final__{name}.bw")
            keys.append(row['mapped_name'])
            entries.append(dict(levels=row.Levels, mark=row.sample_type, assay=row.Assay,
                                replicate=row.Replicate_ID, sid=row.Sample_ID))
            groups.append(f"{row.sample_type}_{row.levels_label}")
    # PCA points are replicates, controls included, so two libraries can share
    # Levels, mark, assay and replicate (separate Inputs for two marks); the
    # builder falls back to the Sample_ID for those.
    labels = build_plot_labels(entries)
    check_unique_labels(labels, f"the {globenv} PCA")

    palette = assign_colors(groups, sample_palette(len(set(groups))))
    colors = [palette[group] for group in groups]

    if string == "tracks":
        return tracks
    elif string == "keys":
        return keys
    elif string == "labels":
        return labels
    elif string == "colors":
        return colors

def define_final_stats_output():
    stat_files = []
    stat_files += expand(f"{RESULTS_DIR}/combined/plots/mapping_stats_{{analysis_name}}_{{env}}.pdf", analysis_name = analysis_name, env=[env for env in UNIQUE_ENVS if env in ["ChIP", "ATAC", "RNA", "mC"]])
    stat_files += expand(f"{RESULTS_DIR}/combined/plots/srna_sizes_stats_{{analysis_name}}_{{env}}.pdf", analysis_name = analysis_name, env=[env for env in UNIQUE_ENVS if env in ["sRNA"]])
    stat_files += expand(f"{RESULTS_DIR}/combined/plots/peak_stats_{{analysis_name}}_{{env}}.pdf", analysis_name = analysis_name, env=[env for env in UNIQUE_ENVS if env in ["ChIP","ATAC"]])

    return stat_files

def define_final_combined_output(ref_genome):
    full_analysis = config['full_analysis']
    te_analysis = config['te_analysis']
    analysis_name = config['analysis_name']
    mc_contexts = get_methylation_contexts()
    plot_files = []
    te_plots = []
    te_target = te_target_for(ref_genome)
    
    all_analysis_samples = analysis_samples[ analysis_samples['Genome'] == ref_genome ].copy()
    chip_analysis_samples = analysis_samples[ (analysis_samples['env'] == 'ChIP') & (analysis_samples['Genome'] == ref_genome) ].copy()
    atac_analysis_samples = analysis_samples[ (analysis_samples['env'] == 'ATAC') & (analysis_samples['Genome'] == ref_genome) ].copy()
    srna_analysis_samples = analysis_samples[ (analysis_samples['env'] == 'sRNA') & (analysis_samples['Genome'] == ref_genome) ].copy()

    if len(all_analysis_samples) >=1:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Browser_full_chromosomes__all__{analysis_name}__{ref_genome}.pdf")
    
    if len(chip_analysis_samples) >=2:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Upset_combined_peaks__ChIP__{analysis_name}__{ref_genome}.pdf")

    peak_envs = sum(1 for s in [chip_analysis_samples, atac_analysis_samples] if len(s) >= 1)
    if peak_envs >= 2:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Upset_combined_peaks__all_chip__{analysis_name}__{ref_genome}.pdf")
    
    if len(srna_analysis_samples) >=1:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Upset_combined_clusters__sRNA__{analysis_name}__{ref_genome}.pdf")

    if len(atac_analysis_samples) >=2:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Upset_combined_peaks__ATAC__{analysis_name}__{ref_genome}.pdf")
    
    if len(rampage_samples_with_tss(ref_genome)) >=2:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Upset_combined_TSS__RAMPAGE__{analysis_name}__{ref_genome}.pdf")

    # One heatmap and one set of profiles per matrix kind and target, with
    # every data type: the all env, joined from the most and mC matrices
    # (joining_all_matrix), the heatmap's rows sorted on the non-mC columns.
    # The per-env plots (__mC__, __most__, ...) stay available on demand
    # (epicc output --env). plot_heatmaps / plot_profiles pick the matrix
    # kinds ([] = none); a matrix no plot asks for is never computed.
    for mp in PLOT_HEATMAPS:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Heatmap__{mp}__all__{analysis_name}__{ref_genome}__all_genes.pdf")
        te_plots.append(f"{RESULTS_DIR}/combined/plots/Heatmap__{mp}__all__{analysis_name}__{ref_genome}__{te_target}.pdf")
    for mp in PLOT_PROFILES:
        plot_files.append(f"{RESULTS_DIR}/combined/plots/Profile__{mp}__all__{analysis_name}__{ref_genome}__all_genes.pdf")
        te_plots.append(f"{RESULTS_DIR}/combined/plots/Profile__{mp}__all__{analysis_name}__{ref_genome}__{te_target}.pdf")

    mc_rep_samples = samples[ (samples['env'] == "mC") & (samples['Genome'] == ref_genome) ].copy()
    if len(mc_rep_samples) >=3:
        for ctxt in mc_contexts:
            plot_files.append(f"{RESULTS_DIR}/combined/plots/PCA__m{ctxt}__{analysis_name}__{ref_genome}.pdf")
    
    # ChIP and ATAC together only when there are both: otherwise it is the
    # PCA of the one env.
    all_chip_samples = samples[ (samples['env'].isin(["ChIP","ATAC"])) & (samples['Genome'] == ref_genome) ].copy()
    if len(all_chip_samples) >=3 and set(all_chip_samples['env']) == {"ChIP", "ATAC"}:
            plot_files.append(f"{RESULTS_DIR}/combined/plots/PCA__all_chip__{analysis_name}__{ref_genome}.pdf")

    for env in [e for e in UNIQUE_ENVS if e in ["ChIP", "ATAC"]]:
        env_rep_samples = samples[ (samples['env'] == env) & (samples['Genome'] == ref_genome) ].copy()
        if len(env_rep_samples) >=3:
            plot_files.append(f"{RESULTS_DIR}/combined/plots/PCA__{env}__{analysis_name}__{ref_genome}.pdf")

    results = []
    
    if full_analysis:
        results += plot_files
        
    if te_analysis:
        results += te_plots   
    
    return results

###
# rules to look for header or strandedness of bedfile
rule has_header:
    # "yes" when the first line that is not a comment ('#', 'track',
    # 'browser') is not a BED row, i.e. a column header.
    input:
        bedfile = "{bedfile}"
    output:
        file = temp("{bedfile}.header")
    localrule: True
    run:
        with open(output.file, "w") as out:
            out.write(target_header_flag(input.bedfile) + "\n")

checkpoint is_stranded:
    # The strand classes of the file's regions, space-separated: plus ('+'),
    # minus ('-'), nostrand (anything else, or no strand column). Comment lines
    # and a header are skipped. target_matrix_passes turns them into the
    # computeMatrix passes: a file with any '+'/'-' is stranded even with a few
    # '.' or '?' rows (631 of ColCEN's 42,927 TEs), which run as their own
    # 'nostrand' pass and region group, since sense is undefined for them.
    input:
        bedfile = "{bedfile}",
        header = "{bedfile}.header"
    output:
        file = temp("{bedfile}.stranded")
    localrule: True
    run:
        with open(input.header) as h:
            header = h.read().strip()
        with open(output.file, "w") as out:
            out.write(" ".join(target_strand_classes_of(input.bedfile, header)) + "\n")

###
# Rules to prep and then plot the mapping stats:
def sample_inputs(mapped_names):
    """How each replicate came, for the Input column of the combined stats
    tables, one word per name (spaces as _): "pre-aligned_BAM" for a BAM
    used as it is (bam_input), else "reads"."""
    imported = set(IMPORTED_NAMES)
    return " ".join("pre-aligned_BAM" if m in imported else "reads" for m in mapped_names)

rule prepping_mapping_stats:
    input:
        sample_stat_files = lambda wildcards: [ f"{RESULTS_DIR}/{wildcards.env}/reports/summary_{wildcards.env}_{get_sample_field(sample_name, samples, 'Read_layout')}_mapping_stats_{sample_name}.txt"
                                                for sample_name in get_mapped_names_by_env(wildcards.env, samples) ]
    output:
        temp_stat_file = temp(f"{RESULTS_DIR}/combined/reports/temp_summary_mapping_stats_{{analysis_name}}_{{env}}.txt"),
        stat_file = f"{RESULTS_DIR}/combined/reports/summary_mapping_stats_{{analysis_name}}_{{env}}.txt"
    params:
        # mC also keeps its False_positive_rate and False_positive_source
        # (columns 14-15 of every mC stats file, mc_stats.awk)
        extra_header = lambda wildcards: "\\tFalse_positive_rate\\tFalse_positive_source" if wildcards.env == "mC" else "",
        extra_columns = lambda wildcards: ",$14,$15" if wildcards.env == "mC" else "",
        # the last column, Input: how each sample came, in the order of the
        # stats files (a BAM used as it is is marked on the plot)
        inputs = lambda wildcards: sample_inputs(get_mapped_names_by_env(wildcards.env, samples))
    log:
        temp(return_log_combined("{analysis_name}", "{env}", "prep_mapping_stats"))
    shell:
        """
        printf "Group\tLevels\tSample\tRep\tReference_genome\tTotal_reads\tPassing_filtering\tAll_mapped_reads\tUniquely_mapped_reads{params.extra_header}\tInput\n" > "{output.stat_file}"
        inputs=({params.inputs})
        i=0
        for f in {input.sample_stat_files}
        do
            awk -F "\t" -v OFS="\t" -v how="${{inputs[$i]//_/ }}" 'NR>1 {{print $1,$2,$3,$4,$5,$6,$7,$8,$9{params.extra_columns},how}}' $f >> "{output.temp_stat_file}"
            i=$((i + 1))
        done
        sort {output.temp_stat_file} -u >> "{output.stat_file}"
        """
    
rule plotting_mapping_stats:
    input:
        summary_stats = f"{RESULTS_DIR}/combined/reports/summary_mapping_stats_{{analysis_name}}_{{env}}.txt"
    output:
        plot = f"{RESULTS_DIR}/combined/plots/mapping_stats_{{analysis_name}}_{{env}}.pdf"
    params:
        analysis_name = lambda wildcards: wildcards.analysis_name,
        script=os.path.join(REPO_FOLDER,"workflow","scripts","R_mapping_stats.R")
    log:
        temp(return_log_combined("{analysis_name}", "{env}", "plot_mapping_stats"))
    conda: CONDA_ENV
    shell:
        """
        Rscript "{params.script}" "{input.summary_stats}" "{params.analysis_name}" "{output.plot}"
        """
        
###
# Rules to prep and then plot the peak stats:
rule prepping_peak_stats:
    input:
        sample_stat_files = lambda wildcards: [ f"{RESULTS_DIR}/{wildcards.env}/reports/summary_{wildcards.env}_peak_stats_{sample_name}.txt" for sample_name in get_mapped_names_by_env(wildcards.env, analysis_samples) ]
    output:
        temp_stat_file = temp(f"{RESULTS_DIR}/combined/reports/temp_summary_peak_stats_{{analysis_name}}_{{env}}.txt"),
        stat_file = f"{RESULTS_DIR}/combined/reports/summary_peak_stats_{{analysis_name}}_{{env}}.txt"
    log:
        temp(return_log_combined("{analysis_name}", "{env}", "prep_peak_stats"))
    shell:
        """
        printf "Group\tLevels\tMark\tReference_genome\tPeaks_in_Rep1\tPeaks_in_Rep2\tPeaks_in_merged\tPeaks_in_pseudo_reps\tPeaks_in_idr\tSelected_peaks\n" > "{output.stat_file}"
        for f in {input.sample_stat_files}
        do
            awk 'NR>1' $f >> "{output.temp_stat_file}"
        done
        sort {output.temp_stat_file} -u >> "{output.stat_file}"
        """
    
rule plotting_peak_stats:
    input:
        summary_stats = f"{RESULTS_DIR}/combined/reports/summary_peak_stats_{{analysis_name}}_{{env}}.txt"
    output:
        plot = f"{RESULTS_DIR}/combined/plots/peak_stats_{{analysis_name}}_{{env}}.pdf"
    params:
        analysis_name = lambda wildcards: wildcards.analysis_name,
        env = lambda wildcards: wildcards.env,
        script=os.path.join(REPO_FOLDER,"workflow","scripts","R_peak_stats.R")
    log:
        temp(return_log_combined("{analysis_name}", "{env}", "plot_peak_stats"))
    conda: CONDA_ENV
    shell:
        """
        Rscript "{params.script}" "{input.summary_stats}" "{params.analysis_name}" "{output.plot}" "{params.env}"
        """

###
# Rules to prep and then plot the sizes stats for sRNA
rule prepping_srna_sizes_stats:
    input:
        sample_stat_files = lambda wildcards: [ f"{RESULTS_DIR}/sRNA/reports/sizes_stats__{sample_name}.txt"
                                                for sample_name in get_mapped_names_by_env(wildcards.env, samples) ]
    output:
        temp_stat_file = temp(f"{RESULTS_DIR}/combined/reports/temp_summary_sizes_stats_{{analysis_name}}_{{env}}.txt"),
        stat_file = f"{RESULTS_DIR}/combined/reports/summary_sizes_stats_{{analysis_name}}_{{env}}.txt"
    params:
        # the last column, Input: how each sample came (a BAM used as it is
        # is marked on the plot)
        inputs = lambda wildcards: sample_inputs(get_mapped_names_by_env(wildcards.env, samples))
    log:
        temp(return_log_combined("{analysis_name}", "{env}", "prep_srna_sizes"))
    shell:
        """
        printf "Sample\tType\tSize\tCount\tInput\n" > "{output.stat_file}"
        inputs=({params.inputs})
        i=0
        for f in {input.sample_stat_files}
        do
            awk -F "\t" -v OFS="\t" -v how="${{inputs[$i]//_/ }}" 'NR>1 {{print $0, how}}' $f >> "{output.temp_stat_file}"
            i=$((i + 1))
        done
        sort {output.temp_stat_file} -u >> "{output.stat_file}"
        """
    
rule plotting_srna_sizes_stats:
    input:
        summary_stats = f"{RESULTS_DIR}/combined/reports/summary_sizes_stats_{{analysis_name}}_{{env}}.txt"
    output:
        plot1 = f"{RESULTS_DIR}/combined/plots/srna_sizes_stats_{{analysis_name}}_{{env}}.pdf",
        plot2 = f"{RESULTS_DIR}/combined/plots/srna_sizes_stats_zoom_{{analysis_name}}_{{env}}.pdf"
    params:
        analysis_name = lambda wildcards: wildcards.analysis_name,
        script=os.path.join(REPO_FOLDER,"workflow","scripts","R_sizes_stats.R"),
        zoommin=config['srna_min_size'],
        zoommax=config['srna_max_size']
    log:
        temp(return_log_combined("{analysis_name}", "{env}", "plot_srna_sizes"))
    conda: CONDA_ENV
    shell:
        """
        Rscript "{params.script}" "{input.summary_stats}" "{params.analysis_name}" "{params.zoommin}" "{params.zoommax}" "{output.plot1}" "{output.plot2}"
        """

###
# Rules to prep and plot ChIP upset plots
rule combine_clusterfiles:
    input:
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/chrom.sizes",
        clusterfiles = lambda wildcards: define_samples_for_upset(wildcards, "files")
    output:
        temp1_file = temp(f"{RESULTS_DIR}/combined/bedfiles/temp1_combined_clusters__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        temp2_file = temp(f"{RESULTS_DIR}/combined/bedfiles/temp2_combined_clusters__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        merged_file = f"{RESULTS_DIR}/combined/bedfiles/combined_clusters__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        env = lambda wildcards: wildcards.env,
        names = lambda wildcards: define_samples_for_upset(wildcards, "pairs"),
        analysis_name = config['analysis_name']
    log:
        temp(return_log_combined("{analysis_name}", "{ref_genome}", "combined_clusters_{env}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Merging peakfiles for {params.env} {params.analysis_name} {params.ref_genome}\n"
        for pair in {params.names}; do
            label=$(echo ${{pair}} | cut -d":" -f1)
            file=$(echo ${{pair}} | cut -d":" -f2)
            awk -v OFS="\t" -v l=${{label}} '{{print $1,$2,$3,l"_"$4}}' ${{file}} >> {output.temp1_file}
        done
        sort -k1,1 -k2,2n {output.temp1_file} > {output.temp2_file}
        printf "Chr\tStart\tStop\tClusterID\tSamples\n" > {output.merged_file}
        bedtools merge -i {output.temp2_file} -c 4 -o distinct | bedtools sort -g {input.chrom_sizes} | awk -v OFS="\t" -v e={params.env} -v a={params.analysis_name} '{{print $1,$2,$3,"combined_clusters_"e"_"a"_"NR,$4}}' >> {output.merged_file}
        }} 2>&1 | tee -a "{log}"
        """
        
rule combine_peakfiles:
    input:
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/chrom.sizes",
        peakfiles = lambda wildcards: define_samples_for_upset(wildcards, "files")
    output:
        temp1_file = temp(f"{RESULTS_DIR}/combined/bedfiles/temp1_combined_peaks__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        temp2_file = temp(f"{RESULTS_DIR}/combined/bedfiles/temp2_combined_peaks__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        merged_file = f"{RESULTS_DIR}/combined/bedfiles/combined_peaks__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        env = lambda wildcards: wildcards.env,
        names = lambda wildcards: define_samples_for_upset(wildcards, "pairs"),
        analysis_name = config['analysis_name']
    log:
        temp(return_log_combined("{analysis_name}", "{ref_genome}", "combined_peaks_{env}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Merging peakfiles for {params.env} {params.analysis_name} {params.ref_genome}\n"
        for pair in {params.names}; do
            label=$(echo ${{pair}} | cut -d":" -f1)
            file=$(echo ${{pair}} | cut -d":" -f2)
            awk -v OFS="\t" -v l=${{label}} '{{print $1,$2,$3,l}}' ${{file}} >> {output.temp1_file}
        done
        sort -k1,1 -k2,2n {output.temp1_file} > {output.temp2_file}
        printf "Chr\tStart\tStop\tPeakID\tSamples\n" > {output.merged_file}
        bedtools merge -i {output.temp2_file} -c 4 -o distinct | bedtools sort -g {input.chrom_sizes} | awk -v OFS="\t" -v e={params.env} -v a={params.analysis_name} '{{print $1,$2,$3,"combined_peaks_"e"_"a"_"NR,$4}}' >> {output.merged_file}
        }} 2>&1 | tee -a "{log}"
        """
        
rule combine_TSS:
    input:
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/chrom.sizes",
        peakfiles = lambda wildcards: define_samples_for_upset(wildcards, "files")
    output:
        temp1_file = temp(f"{RESULTS_DIR}/combined/bedfiles/temp1_combined_TSS__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        temp2_file = temp(f"{RESULTS_DIR}/combined/bedfiles/temp2_combined_TSS__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        merged_file = f"{RESULTS_DIR}/combined/bedfiles/combined_TSS__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        env = lambda wildcards: wildcards.env,
        names = lambda wildcards: define_samples_for_upset(wildcards, "pairs"),
        analysis_name = config['analysis_name']
    log:
        temp(return_log_combined("{analysis_name}", "{ref_genome}", "combined_TSS_{env}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Merging TSS files for {params.env} {params.analysis_name} {params.ref_genome}\n"
        for pair in {params.names}; do
            label=$(echo ${{pair}} | cut -d":" -f1)
            file=$(echo ${{pair}} | cut -d":" -f2)
            awk -v OFS="\t" -v l=${{label}} '{{print $1,$2,$3,l}}' ${{file}} >> {output.temp1_file}
        done
        sort -k1,1 -k2,2n {output.temp1_file} > {output.temp2_file}
        printf "Chr\tStart\tStop\tTSSID\tSamples\n" > {output.merged_file}
        bedtools merge -i {output.temp2_file} -c 4 -o distinct | bedtools sort -g {input.chrom_sizes} | awk -v OFS="\t" -v a={params.analysis_name} '{{print $1,$2,$3,"combined_TSS_"a"_"NR,$4}}' >> {output.merged_file}
        }} 2>&1 | tee -a "{log}"
        """

rule get_annotations_for_bedfile:
    input:
        bedfile = lambda wildcards: define_combined_target_file(wildcards),
        region_file = lambda wildcards: f"{RESULTS_DIR}/combined/bedfiles/{wildcards.ref_genome}__all_genes.bed",
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/chrom.sizes",
        header = lambda wildcards: f"{define_combined_target_file(wildcards)}.header"
    output:
        temp_bedfile = temp(f"{RESULTS_DIR}/combined/bedfiles/temp__{{target_name}}__{{ref_genome}}.bed"),
        annotated_file = f"{RESULTS_DIR}/combined/bedfiles/annotated__{{target_name}}__{{ref_genome}}.bed"
    params:
        target_name = lambda wildcards: wildcards.target_name,
    log:
        temp(return_log_combined("{target_name}", "{ref_genome}", "annotate_bedfile"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Annotating {params.target_name} to the closest genes\n"
        header=$(cat {input.header})
        # Comment lines ('#', 'track', 'browser') are dropped, then the header
        # (the first line left) when has_header found one.
        awk -v OFS="\t" -v n={params.target_name} -v h="${{header}}" '
            /^[ \t]*(#|$)/ || $1=="track" || $1=="browser" {{next}}
            h=="yes" && !seen {{seen=1; next}}
            {{if ($4=="") $4=n"_"NR; print $1,$2,$3,$4}}' {input.bedfile} > {output.temp_bedfile}
        printf "Chr\tStart\tStop\tRegionID\tDistance\tGene_strand\tGID\tCategory\n" > {output.annotated_file}
        # Columns: 1-4 region, 5-10 gene (4: the GFF's attributes), 11 distance.
        # A region on a sequence without genes gets "." and -1 from bedtools.
        bedtools closest -a {output.temp_bedfile} -b {input.region_file} -g {input.chrom_sizes} -D ref | awk -F"\t" -v OFS="\t" '
            $5=="." {{print $1,$2,$3,$4,"NA",".","NA","No_gene"; next}}
            {{
                gid = $8
                sub(/^(.*;)?[ ]*ID=/, "", gid); sub(/;.*/, "", gid); sub(/^gene:/, "", gid)
                d = ($10=="+" ? $11 : 0-$11)
                if (d<-2000) c="Distal_downstream"; else if (d<0) c="Terminator"
                else if (d==0) c="Gene_body"; else if (d>2000) c="Distal_upstream"; else c="Promoter"
                print $1,$2,$3,$4,d,$10,gid,c
            }}' >> {output.annotated_file}
        }} 2>&1 | tee -a "{log}"
        """

rule plotting_upset_regions:
    input:
        mergedfile = f"{RESULTS_DIR}/combined/bedfiles/{{target_name}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bed",
        annotatedfile = f"{RESULTS_DIR}/combined/bedfiles/annotated__{{target_name}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"
    output:
        plot = f"{RESULTS_DIR}/combined/plots/Upset_{{target_name}}__{{env}}__{{analysis_name}}__{{ref_genome}}.pdf"
    params:
        env = lambda wildcards: wildcards.env,
        types = lambda wildcards: define_samples_for_upset(wildcards, "types"),
        label_types = lambda wildcards: define_samples_for_upset(wildcards, "label_types"),
        relabel = lambda wildcards: define_samples_for_upset(wildcards, "relabel"),
        n_intersections = UPSET['n_intersections'],
        # sRNA only, empty otherwise: a change reruns no peak or TSS plot
        allreps = lambda wildcards: UPSET['srna_allreps'] if wildcards.env == "sRNA" else "",
        require_all_reps = lambda wildcards: UPSET['srna_require_all_reps'] if wildcards.env == "sRNA" else "",
        sample_groups = lambda wildcards: define_samples_for_upset(wildcards, "sample_groups"),
        script = lambda wildcards: define_upset_script(wildcards)
    log:
        temp(return_log_combined("{analysis_name}", "{ref_genome}", "plot_upset_{target_name}_{env}"))
    conda: CONDA_ENV
    shell:
        """
        # The merged file names samples by id (see define_samples_for_upset);
        # the script swaps in the plot labels, so a label change reruns only
        # this plot.
        {{
        Rscript "{params.script}" "{input.mergedfile}" "{input.annotatedfile}" "{params.env}" "{params.types}" "{params.label_types}" "{params.relabel}" "{output.plot}" "{params.n_intersections}" "{params.allreps}" "{params.require_all_reps}" "{params.sample_groups}"
        }} 2>&1 | tee -a "{log}"
        """

###
# rule to plot heatmaps
def target_split_args(wildcards, input):
    """target_regions.py split's FILE HEADER NAME triples for a matrix target,
    shell-quoted. NAME is the group's internal name (g1, g2, ...), never its
    region label, which merging_matrix applies: a label change must not rerun
    computeMatrix."""
    paths = define_combined_target_files(wildcards)
    return " ".join(shlex.quote(x) for path, header, name in zip(
        paths, input.header, target_internal_labels(len(paths))) for x in (path, header, name))

def target_group_rename_args(wildcards):
    """matrix_group_order.py's NAME=LABEL list of a matrix target, in order."""
    labels = [lab for _, lab in target_region_groups(wildcards)]
    return " ".join(shlex.quote(f"{name}={label}") for name, label in target_group_renames(
        labels, target_matrix_passes(wildcards), target_strand_classes(wildcards)))

rule making_stranded_matrix_on_targetfile:
    input:
        bigwigs = lambda wildcards: define_key_for_plots(wildcards, "bigwigs"),
        target_file = lambda wildcards: define_combined_target_files(wildcards),
        header = lambda wildcards: [f"{p}.header" for p in define_combined_target_files(wildcards)]
    output:
        matrix = temp(f"{RESULTS_DIR}/combined/matrix/matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}__{{strand}}.gz")
    wildcard_constraints:
        strand = "plus|minus|nostrand|unstranded"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        env = lambda wildcards: wildcards.env,
        target_name = lambda wildcards: wildcards.target_name,
        # Columns are named by stable keys, not labels: labels and colours are
        # applied by the plot rules, so changing them never rebuilds a matrix.
        sample_keys = lambda wildcards: define_key_for_plots(wildcards, "keys"),
        # FILE HEADER NAME per target file: each file is a region group.
        groups = target_split_args,
        matrix = lambda wildcards: wildcards.matrix_param,
        strand = lambda wildcards: wildcards.strand,
        base = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'base'),
        bs = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'bs'),
        base_mc = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'base_mc'),
        bs_mc = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'bs_mc'),
        before = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'before'),
        after = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'after'),
        middle = lambda wildcards: get_heatmap_param(wildcards.matrix_param, 'middle')
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "making_matrix_{matrix_param}_{target_name}_{strand}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        # One BED per region group (target file) with regions in this pass:
        # comment lines ('#', 'track', 'browser', which deeptools 4 refuses)
        # and a header dropped, six columns, a strand other than '+', '-' or
        # '.' made '.' (computeMatrix panics on GFF3's '?'). Each file is
        # a -R of computeMatrix, so a group of the matrix, named g1, g2, ...
        # in file order; the strandless regions of a file that also has
        # stranded ones are 'gN_nostrand', those of a file with none keep
        # 'gN'. merging_matrix gives the groups their region labels.
        python3 "{TARGET_REGIONS_SCRIPT}" split "{params.strand}" "$TMPDIR/regions" {params.groups} > "$TMPDIR/groups.tsv"
        regions=() labels=()
        while IFS=$'\t' read -r region label; do
            regions+=("$region") labels+=("$label")
        done < "$TMPDIR/groups.tsv"
        printf "Making {params.strand} strand {params.matrix} matrix for {params.env} {params.target_name} on {params.ref_genome} (${{#regions[@]}} region group(s))\n"
        if [[ "{params.env}" == "mC" ]]; then
            computeMatrix {params.base_mc} -R "${{regions[@]}}" -S {input.bigwigs} --samplesLabel {params.sample_keys} -bs {params.bs_mc} -b {params.before} -a {params.after} {params.middle} -p {threads} -o "$TMPDIR/matrix.gz"
        else
            computeMatrix {params.base} -R "${{regions[@]}}" -S {input.bigwigs} --samplesLabel {params.sample_keys} -bs {params.bs} -b {params.before} -a {params.after} {params.middle} -p {threads} -o "$TMPDIR/matrix.gz"
        fi
        # computeMatrix names each group after its BED file, here a scratch
        # file: give it its group name.
        computeMatrixOperations relabel -m "$TMPDIR/matrix.gz" --groupLabels "${{labels[@]}}" -o {output.matrix}
        }} 2>&1 | tee -a "{log}"
        """

rule merging_matrix:
    input:
        get_matrix_inputs
    output:
        f"{RESULTS_DIR}/combined/matrix/final_matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.gz"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        env = lambda wildcards: wildcards.env,
        target_name = lambda wildcards: wildcards.target_name,
        matrix = lambda wildcards: wildcards.matrix_param,
        # NAME=LABEL per group, in target-file order, each group followed by
        # its nostrand group.
        renames = target_group_rename_args
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "merging_{matrix_param}_{target_name}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        nfile=$(echo {input} | wc -w)
        if [[ ${{nfile}} -eq 1 ]]; then
            merged={input}
        else
            printf "\nMerging stranded matrices aligned by {params.matrix} for {params.env} {params.target_name} on {params.ref_genome}\n"
            # The passes arrive with their groups named g1, g2, ... after the
            # target files (making_stranded_matrix_on_targetfile): rbind folds
            # the plus and minus halves of a group, which share its name, into
            # one, and keeps each 'gN_nostrand' group apart -- regions whose
            # strand is '.' or '?', for which sense is undefined.
            computeMatrixOperations rbind -m {input} -o "$TMPDIR/merged.gz"
            merged="$TMPDIR/merged.gz"
        fi
        # rbind lists groups in order of first appearance, so a group with no
        # plus-strand region would come last: put them back in target-file
        # order, and name each after its region label.
        python3 "{MATRIX_GROUP_ORDER_SCRIPT}" "$merged" {output} {params.renames}
        }} 2>&1 | tee -a "{log}"
        """

def get_all_matrix_inputs(wildcards):
    # The 'all' matrix is the join of the 'most' (non-mC) and mC matrices, each
    # built with its own computeMatrix options; either is absent when the
    # genome has no samples of that kind.
    prefix = f"{RESULTS_DIR}/combined/matrix/final_matrix_{wildcards.matrix_param}"
    suffix = f"{wildcards.analysis_name}__{wildcards.ref_genome}__{wildcards.target_name}.gz"
    envs = set(analysis_samples.loc[analysis_samples['Genome'] == wildcards.ref_genome, 'env'])
    inputs = {}
    if envs - {"mC"}:
        inputs["most"] = f"{prefix}__most__{suffix}"
    if "mC" in envs:
        inputs["mc"] = f"{prefix}__mC__{suffix}"
    return inputs

# merging_matrix's output pattern also matches env 'all'; that one is joined.
ruleorder: joining_all_matrix > merging_matrix

rule joining_all_matrix:
    # Not computed from the bigwigs: computeMatrix takes one set of options per
    # run, and the non-mC ones (--missingDataAsZero --skipZeros, bin size 'bs')
    # read an uncovered cytosine as 0 % methylation. Joining the two matrices
    # keeps NaN in the mC columns and each half's own values; the join puts every
    # column on one bin size (the gcd of 'bs' and 'bs_mc', bins repeated).
    input:
        unpack(get_all_matrix_inputs)
    output:
        f"{RESULTS_DIR}/combined/matrix/final_matrix_{{matrix_param}}__all__{{analysis_name}}__{{ref_genome}}__{{target_name}}.gz"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name,
        matrix = lambda wildcards: wildcards.matrix_param,
        args = lambda wildcards, input: " ".join(f"--{k} {v}" for k, v in input.items()),
        script = os.path.join(REPO_FOLDER, "workflow", "scripts", "matrix_join_all.py")
    log:
        temp(return_log_combined("{analysis_name}", "all_{ref_genome}", "joining_{matrix_param}_{target_name}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Joining most and mC {params.matrix} matrices for all {params.target_name} on {params.ref_genome}\n"
        python3 "{params.script}" -o {output} {params.args}
        }} 2>&1 | tee -a "{log}"
        """

rule computing_matrix_scales:
    input:
        matrix = f"{RESULTS_DIR}/combined/matrix/final_matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.gz"
    output:
        params_heatmap = temp(f"{RESULTS_DIR}/combined/matrix/params_heatmap_final_matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.txt")
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        env = lambda wildcards: wildcards.env,
        target_name = lambda wildcards: wildcards.target_name,
        matrix = lambda wildcards: wildcards.matrix_param,
        scales = config['heatmaps_scales'],
        scales_script = os.path.join(REPO_FOLDER, "workflow", "scripts", "R_matrix_scales.R"),
        cg_scale = config['heat_mcg'],
        chg_scale = config['heat_mchg'],
        chh_scale = config['heat_mchh']
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "getting_scales_matrix_{matrix_param}_{target_name}"))
    conda: CONDA_ENV_PLOTS
    shell:
        """
        {{
        # One --zMin/--zMax value per matrix column, in column order
        # (heatmaps_scales: type = one range per mark; sample = one per column;
        # default, shared = an empty file), from the matrix (plot_scales.R).
        printf "Getting scales ({params.scales}) for {params.matrix} matrix for {params.env} {params.target_name} on {params.ref_genome}\n"
        Rscript "{params.scales_script}" {input.matrix} "{params.scales}" \
            "{params.cg_scale}" "{params.chg_scale}" "{params.chh_scale}" \
            {output.params_heatmap}
        }} 2>&1 | tee -a "{log}"
        """

rule plotting_heatmap_on_targetfile:
    input:
        matrix = f"{RESULTS_DIR}/combined/matrix/final_matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.gz",
        params_heatmap = f"{RESULTS_DIR}/combined/matrix/params_heatmap_final_matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.txt"
    output:
        plot = f"{RESULTS_DIR}/combined/plots/Heatmap__{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.pdf",
        sorted_regions = f"{RESULTS_DIR}/combined/matrix/Heatmap__{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}_sorted_regions.bed"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name,
        matrix = lambda wildcards: wildcards.matrix_param,
        env = lambda wildcards: wildcards.env,
        scales = config['heatmaps_scales'],
        average = config['profiles_scale'],
        sort = config['heatmaps_sort_options'],
        display = lambda wildcards: define_key_for_plots(wildcards, "display"),
        sample_labeller = os.path.join(REPO_FOLDER, "workflow", "scripts", "matrix_sample_labels.py"),
        heatmap_script = os.path.join(REPO_FOLDER, "workflow", "scripts", "R_heatmap.R"),
        theme = PLOT_THEME_JSON
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "plot_heatmap_{matrix_param}_{target_name}"))
    # Sized from the matrix (heatmap_memory.py); the profile sets only runtime.
    resources:
        mem_mb = lambda wildcards, input, attempt: heatmap_mem_mb(input.matrix, attempt)
    conda: CONDA_ENV_PLOTS
    shell:
        """
        {{
        printf "Plotting heatmap {params.matrix} for {params.env} {params.target_name} on {params.ref_genome}\n"
        # Labels, colours and data types, one row per matrix column in plot
        # order (plot_order), looked up by the column keys.
        printf '%s\n' "{params.display}" > "$TMPDIR/display.tsv"
        python3 "{params.sample_labeller}" {input.matrix} "$TMPDIR/display.tsv" > "$TMPDIR/columns.tsv"
        printf '%s\n' {params.theme:q} > "$TMPDIR/plot_theme.json"
        # ComplexHeatmap, a heatmap per matrix column in one row order: z
        # limits per column from computing_matrix_scales (by key), colours and
        # interpolation per data type from the theme, each image computed at
        # the size it is drawn (rows averaged down to the pixel rows), and the
        # top profiles from the curves Profile__ draws. In the all env the rows
        # sort on the non-mC columns.
        Rscript "{params.heatmap_script}" {input.matrix} "$TMPDIR/columns.tsv" "{params.matrix}" "{params.env}" \
            "{params.scales}" "{params.average}" "{params.sort}" {input.params_heatmap} \
            {output.plot} {output.sorted_regions} "$TMPDIR/plot_theme.json"
        }} 2>&1 | tee -a "{log}"
        """

rule plotting_profile_on_targetfile:
    input:
        matrix = f"{RESULTS_DIR}/combined/matrix/final_matrix_{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.gz"
    output:
        plot1 = f"{RESULTS_DIR}/combined/plots/Profile__{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.pdf",
        plot2 = f"{RESULTS_DIR}/combined/plots/Profile_pergroup__{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.pdf",
        plot3 = f"{RESULTS_DIR}/combined/plots/Profile_permark__{{matrix_param}}__{{env}}__{{analysis_name}}__{{ref_genome}}__{{target_name}}.pdf"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        target_name = lambda wildcards: wildcards.target_name,
        matrix = lambda wildcards: wildcards.matrix_param,
        env = lambda wildcards: wildcards.env,
        scales = config['heatmaps_scales'],
        average = config['profiles_scale'],
        display = lambda wildcards: define_key_for_plots(wildcards, "display"),
        sample_labeller = os.path.join(REPO_FOLDER, "workflow", "scripts", "matrix_sample_labels.py"),
        profile_script = os.path.join(REPO_FOLDER, "workflow", "scripts", "R_profile.R"),
        theme = PLOT_THEME_JSON
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "plot_profile_{matrix_param}_{target_name}"))
    conda: CONDA_ENV_PLOTS
    shell:
        """
        {{
        printf "Plotting profiles {params.matrix} for {params.env} {params.target_name} on {params.ref_genome}\n"
        # Labels and colours, one row per matrix column in plot order
        # (plot_order), looked up by the column keys (key, label, colour,
        # track, series, type).
        printf '%s\n' "{params.display}" > "$TMPDIR/display.tsv"
        python3 "{params.sample_labeller}" {input.matrix} "$TMPDIR/display.tsv" > "$TMPDIR/columns.tsv"
        printf '%s\n' {params.theme:q} > "$TMPDIR/plot_theme.json"
        # Profile__ (a panel per column, a row per mark or sample),
        # Profile_pergroup__ (a panel per region group, colour = sample and
        # dash = mark; for mC and all a panel per group x mark) and
        # Profile_permark__ (a panel per mark, dash = region group), drawn
        # from the matrix. The y-limits are computed from the curves drawn
        # (plot_scales.R). heat_mcg & co. only set heatmap colour ranges, so
        # this rule doesn't take them: changing one reruns no profile.
        Rscript "{params.profile_script}" {input.matrix} "$TMPDIR/columns.tsv" "{params.matrix}" "{params.env}" "{params.scales}" "{params.average}" {output.plot1} {output.plot2} {output.plot3} "$TMPDIR/plot_theme.json"
        }} 2>&1 | tee -a "{log}"
        """

###
# rules to plot browser shots
rule prep_chromosomes_for_browser:
    input: 
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/chrom.sizes"
    output:
        bedfile = f"{RESULTS_DIR}/combined/bedfiles/full_chromosomes__{{ref_genome}}.bed"
    params:
        chromosome_bs = config['chromosome_bs']
    log:
        temp(return_log_combined("bedfile", "{ref_genome}", "prep_chromosomes"))
    conda: CONDA_ENV
    shell:
        """
        {{
        awk -v OFS="\t" -v c={params.chromosome_bs} 'NR <= 50 {{if ($2/c > 1) b=c; else b=int($2/500); if (b < 1) b=1; print $1,"1",$2,$1,b}}' {input.chrom_sizes} > {output.bedfile}
        }} 2>&1 | tee -a "{log}" 
        """
        
rule prep_browser_on_region:
    input:
        bigwigs = lambda wildcards: define_key_for_plots(wildcards, "bigwigs"),
        target_file = lambda wildcards: define_browser_target_file(wildcards),
        chrom_sizes = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/chrom.sizes",
        gff = lambda wildcards: f"{GENOMES_DIR}/{wildcards.ref_genome}/{wildcards.ref_genome}.gff",
        all_genes = lambda wildcards: f"{RESULTS_DIR}/combined/bedfiles/{wildcards.ref_genome}__all_genes.bed",
        TE_file = lambda wildcards: get_TE_file(wildcards),
        extra_tracks = [t["file"] for t in BROWSER_EXTRA_TRACKS]
    output:
        filenames = f"{RESULTS_DIR}/combined/matrix/filenames__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        genes = f"{RESULTS_DIR}/combined/matrix/genes_in_locus__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.gff",
        tes = f"{RESULTS_DIR}/combined/matrix/tes_in_locus__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bed",
        genes_density = f"{RESULTS_DIR}/combined/matrix/genes_density__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bedGraph",
        tes_density = f"{RESULTS_DIR}/combined/matrix/tes_density__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bedGraph",
        htstart = f"{RESULTS_DIR}/combined/matrix/highlight_start__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        htwidth = f"{RESULTS_DIR}/combined/matrix/highlight_width__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        name = f"{RESULTS_DIR}/combined/matrix/name__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        extras = f"{RESULTS_DIR}/combined/matrix/extra_tracks__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        tempgenes = temp(f"{RESULTS_DIR}/combined/matrix/genes_in_locus__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt"),
        templocus = temp(f"{RESULTS_DIR}/combined/matrix/locus_{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bed"),
        temparray = temp(f"{RESULTS_DIR}/combined/matrix/array__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.npz"),
        tempvalues = temp(f"{RESULTS_DIR}/combined/matrix/values__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.tab")
    params:
        target_name = lambda wildcards: wildcards.target_name,
        # Tracks are extracted under their stable keys; labels and colours are
        # joined on at plot time by make_single_loci_browser_plot.
        sample_keys = lambda wildcards: define_key_for_plots(wildcards, "keys"),
        sample_table = lambda wildcards: define_key_for_plots(wildcards, "table"),
        trackfolder = lambda wildcards: f"{RESULTS_DIR}/combined/matrix/tracks_{wildcards.target_name}__{wildcards.regionID}__{wildcards.env}__{wildcards.analysis_name}__{wildcards.ref_genome}",
        regionID = lambda wildcards: wildcards.regionID,
        # One "label<TAB>color<TAB>path" line per extra track; labels can't
        # hold tabs, quotes or '$' (normalize_extra_tracks), so this is safe
        # to read back in a shell loop.
        extra_tracks = "\n".join(f"{t['label']}\t{t['color']}\t{t['file']}" for t in BROWSER_EXTRA_TRACKS),
        browser_scales = config['browser_scales'],
        mc_scales = config['fixed_mc_scales'],
        cg_scale = config['fixed_mcg'],
        chg_scale = config['fixed_mchg'],
        chh_scale = config['fixed_mchh']
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "prep_files_{target_name}_{regionID}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Extracting values for {params.regionID}\n"
        line_nb=$(echo "{params.regionID}" | sed 's/line//')
        # a column of the region's line (the file may be gzipped)
        field() {{
            zcat -f "{input.target_file}" | awk -F"\t" -v r="${{line_nb}}" -v f="$1" 'NR==r {{sub(/\r$/, ""); print $f}}'
        }}
        chr=$(field 1)
        start=$(field 2)
        end=$(field 3)
        printf "%s\t%s\t%s\n" "${{chr}}" "${{start}}" "${{end}}" > {output.templocus}
        region="${{chr}}:${{start}}:${{end}}"
        printf "%s\n" "$(field 4)" > {output.name}
        binsize=$(field 5)
        htstart=$(field 6)
        htwidth=$(field 7)
        if [[ ${{htstart}} != "" ]]; then
            printf "%s\n" "${{htstart}}" | awk -F"," '{{for (i=1;i<=NF;i++) print $i}}' > "{output.htstart}"
            printf "%s\n" "${{htwidth}}" | awk -F"," '{{for (i=1;i<=NF;i++) print $i}}' > "{output.htwidth}"
        else
            touch {output.htstart}
            touch {output.htwidth}
        fi
        
        ### To get genes in the region
        bedtools intersect -a {input.all_genes} -b {output.templocus} | cut -f4 > {output.tempgenes}
        if [[ "{params.target_name}" == "full_chromosomes" ]]; then
            # A whole chromosome holds thousands of genes and TEs, too many to
            # draw one by one: their number per bin is drawn instead.
            printf "Gene and TE density in bins of %s bp on whole chromosomes\n" "${{binsize}}"
            touch {output.genes}
            bedtools makewindows -b {output.templocus} -w "${{binsize}}" > "$TMPDIR/windows.bed"
            bedtools intersect -a "$TMPDIR/windows.bed" -b {input.all_genes} -c > {output.genes_density}
            if [[ -n "{input.TE_file}" && -s "{input.TE_file}" ]]; then
                bedtools intersect -a "$TMPDIR/windows.bed" -b {input.TE_file} -c > {output.tes_density}
            else
                touch {output.tes_density}
            fi
        elif [[ -s "{output.tempgenes}" ]]; then
            printf "Getting gene track\n"
            bedtools intersect -wb -a {input.gff} -b {output.templocus} | awk -F"\t" -v OFS="\t" '{{if ($7!="+" && $7!="-") $7="*"; print $1,$2,$3,$4,$5,$6,$7,$8,$9}}' > {output.genes}
        else
            printf "No genes in this region\n"
            touch {output.genes}
        fi
        if [[ "{params.target_name}" != "full_chromosomes" ]]; then
            touch {output.genes_density} {output.tes_density}
        fi
        ### TEs in the region, from the genome's TE BED file.
        if [[ -n "{input.TE_file}" && -s "{input.TE_file}" && "{params.target_name}" != "full_chromosomes" ]]; then
            printf "Getting TE track\n"
            bedtools intersect -a {input.TE_file} -b {output.templocus} | awk -F"\t" -v OFS="\t" '{{if ($6!="+" && $6!="-") $6="*"; print $0}}' > {output.tes}
        else
            printf "No TE file to be included in browser\n"
            touch {output.tes}
        fi
        
        printf "Testing if all bw have data in this region\n"
        filelist2=()
        rm -rf "{params.trackfolder}" && mkdir "{params.trackfolder}"

        ### Extra user BED tracks, clipped to the locus. Clipped, not just
        # filtered (no -u): Gviz draws the union of every track's range, so one
        # feature reaching past the locus would zoom the whole plot out. The
        # TE and gene tracks are clipped the same way.
        # zcat -f reads plain and gzipped files alike; comment, track/browser
        # and column-header lines are dropped so bedtools sees only records,
        # and only chrom/start/end/name are kept since the track is drawn as
        # plain boxes (a non-numeric score column would break the BED import).
        printf "Label\tColor\tPath\n" > {output.extras}
        n=0
        while IFS=$'\t' read -r label color src; do
            [[ -z "${{src}}" ]] && continue
            n=$(( n + 1 ))
            path="{params.trackfolder}/extra_${{n}}.bed"
            zcat -f "${{src}}" \
                | awk -F"\t" -v OFS="\t" '/^(#|track|browser)/ {{next}} $2 !~ /^[0-9]+$/ {{next}} {{print $1,$2,$3,(NF>=4 ? $4 : ".")}}' \
                | bedtools intersect -a stdin -b {output.templocus} > "${{path}}"
            printf "Extra track %s: %s features in the region\n" "${{label}}" "$(wc -l < "${{path}}")"
            printf "%s\t%s\t%s\n" "${{label}}" "${{color}}" "${{path}}" >> {output.extras}
        done <<< "{params.extra_tracks}"
        while read bw key mark
        do
            path="{params.trackfolder}/${{key}}_empty"
            bigWigToBedGraph -chrom=${{chr}} -start=${{start}} -end=${{end}} ${{bw}} "${{path}}.bg"
            if [[ -s "${{path}}.bg" ]]; then
                printf "${{key}} has data on ${{chr}}:${{start}}-${{end}}\n"
                filelist2+=("${{bw}}")
            else
                printf "${{key}} is empty on ${{chr}}:${{start}}-${{end}}\n"
                awk -v OFS="\t" -v c="${{chr}}" '$1==c {{print $1,"1",$2,"0"}}' {input.chrom_sizes} | bedtools sort -i - > "${{path}}.bg"
                bedGraphToBigWig "${{path}}.bg" {input.chrom_sizes} "${{path}}.bw"
                filelist2+=("${{path}}.bw")
            fi
            rm -f "${{path}}.bg"            
        done < {params.sample_table}
        printf "Summarize bigwigs in binsize of ${{binsize}} bp on {params.regionID}\n"
        multiBigwigSummary bins -b ${{filelist2[@]}} -l {params.sample_keys} -r ${{region}} -p {threads} -bs ${{binsize}} -out {output.temparray} --outRawCounts {output.tempvalues}

        # --outRawCounts writes one column per bigwig, in -b order, after
        # chr/start/end; -b was built from the sample table's rows in order, so
        # row n is column n+3.
        ncols=$(head -1 {output.tempvalues} | awk '{{print NF}}')
        if [[ ${{ncols}} -ne $(( ${{#filelist2[@]}} + 3 )) ]]; then
            printf "Error: {output.tempvalues} has ${{ncols}} columns for ${{#filelist2[@]}} bigwigs\n"
            exit 1
        fi
        col=3
        while read bw key mark
        do
            path="{params.trackfolder}/${{key}}"
            printf "Making bw for ${{key}}\n"
            col=$(( col + 1 ))
            # the reverse strand of a stranded track, drawn below the axis
            if [[ "${{bw}}" == *__minus.bw ]]; then
                awk -v OFS="\t" -v a=${{col}} 'NR>1 {{if ($a == "nan") b=0; else b=-$a; print $1,$2,$3,b}}' {output.tempvalues} | bedtools sort -g {input.chrom_sizes} > "${{path}}.bedGraph"
            else
                awk -v OFS="\t" -v a=${{col}} 'NR>1 {{if ($a == "nan") b=0; else b=$a; print $1,$2,$3,b}}' {output.tempvalues} | bedtools sort -g {input.chrom_sizes} > "${{path}}.bedGraph"
            fi
            bedGraphToBigWig "${{path}}.bedGraph" {input.chrom_sizes} "${{path}}.bw"
        done < {params.sample_table}
        
        # Name is the track key; make_single_loci_browser_plot joins the label
        # and colours onto it.
        printf "Name\tPath\tYmin\tYmax\n" > {output.filenames}
        while read bw key mark
        do
            path="{params.trackfolder}/${{key}}"
            if [[ {params.browser_scales} == "sample" ]]; then
                ymin=$(cat "${{path}}.bedGraph" | awk 'BEGIN {{a=9999}} {{if ($4<a) a=$4;}} END {{if (a<0) b=a*1.2; else b=a*0.8; print b}}')
                ymax=$(cat "${{path}}.bedGraph" | awk 'BEGIN {{a=-9999}} {{if ($4>a) a=$4;}} END {{if (a>0) b=a*1.2; else b=a*0.8; print b}}')
            elif [[ {params.browser_scales} == "type" ]]; then
                ymin=$(cat {params.trackfolder}/*__${{mark}}.bedGraph | awk 'BEGIN {{a=9999}} {{if ($4<a) a=$4;}} END {{if (a<0) b=a*1.2; else b=a*0.8; print b}}')
                ymax=$(cat {params.trackfolder}/*__${{mark}}.bedGraph | awk 'BEGIN {{a=-9999}} {{if ($4>a) a=$4;}} END {{if (a>0) b=a*1.2; else b=a*0.8; print b}}')
            fi
            if [[ {params.mc_scales} == "True" ]]; then
                if [[ ${{mark}} == "mCG" ]]; then
                    ymin=0
                    ymax={params.cg_scale}
                elif [[ ${{mark}} == "mCHG" ]]; then
                    ymin=0
                    ymax={params.chg_scale}
                elif [[ ${{mark}} == "mCHH" ]]; then
                    ymin=0
                    ymax={params.chh_scale}
                fi
            elif [[ ${{mark}} == "mCG" || ${{mark}} == "mCHG" || ${{mark}} == "mCHH" ]]; then
                # Autoscaled methylation keeps to 0-100 %: the 20 % margin
                # above the highest value drew axes up to 120 %. The contexts
                # by name: an IP_target may start with mC (mCherry).
                ymin=0
                ymax=$(awk -v y="${{ymax}}" 'BEGIN {{print (y > 100 ? 100 : y)}}')
            fi
            printf "${{key}}\t${{path}}.bw\t${{ymin}}\t${{ymax}}\n" >> {output.filenames}
        done < {params.sample_table}
        rm -f {params.trackfolder}/*.bedGraph
        
        }} 2>&1 | tee -a "{log}" 
        """

rule make_single_loci_browser_plot:
    input:
        filenames = f"{RESULTS_DIR}/combined/matrix/filenames__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        genes = f"{RESULTS_DIR}/combined/matrix/genes_in_locus__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.gff",
        tes = f"{RESULTS_DIR}/combined/matrix/tes_in_locus__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bed",
        genes_density = f"{RESULTS_DIR}/combined/matrix/genes_density__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bedGraph",
        tes_density = f"{RESULTS_DIR}/combined/matrix/tes_density__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.bedGraph",
        name = f"{RESULTS_DIR}/combined/matrix/name__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        htstart = f"{RESULTS_DIR}/combined/matrix/highlight_start__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        htwidth = f"{RESULTS_DIR}/combined/matrix/highlight_width__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt",
        extras = f"{RESULTS_DIR}/combined/matrix/extra_tracks__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.txt"
    output:
        browser_plot = temp(f"{RESULTS_DIR}/combined/plots/single_browser__{{target_name}}__{{regionID}}__{{env}}__{{analysis_name}}__{{ref_genome}}.pdf")
    params:
        regionID = lambda wildcards: wildcards.regionID,
        title = lambda wildcards: f"{RESULTS_DIR}/combined/plots/single_browser__{wildcards.target_name}__{wildcards.regionID}__{wildcards.env}__{wildcards.analysis_name}__{wildcards.ref_genome}.pdf",
        script = os.path.join(REPO_FOLDER,"workflow","scripts","R_browser_plot.R"),
        display = lambda wildcards: define_key_for_plots(wildcards, "browser_display"),
        # Outline and fill of the genes and TEs tracks (browser_colors).
        annotation_colours = " ".join(shlex.quote(c[f]) for c in BROWSER_ANNOTATION_COLOURS.values()
                                      for f in ("line", "fill")),
        trackfolder = lambda wildcards: f"{RESULTS_DIR}/combined/matrix/tracks_{wildcards.target_name}__{wildcards.regionID}__{wildcards.env}__{wildcards.analysis_name}__{wildcards.ref_genome}"
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "single_browser_{target_name}_{regionID}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        name=$(cat {input.name})
        # Empty highlight files and a header-only extras table mean "none";
        # the script checks, so the call is the same either way.
        printf "\nPlotting browser on {params.regionID}\n\n"
        # The extracted tracks are named by key; join on each track's label and
        # colours, in the display table's order (plot_order), which the
        # browser draws the tracks in. A track with an epicc output
        # --browser-plot-range takes it in place of the range worked out for it.
        printf '%s\n' "{params.display}" > "$TMPDIR/display.tsv"
        awk -F"\t" -v OFS="\t" 'NR==FNR {{if (FNR > 1) t[$1]=$2 OFS $3 OFS $4; next}}
            FNR==1 {{print "Name", "Path", "Backcolor", "Trackcolor", "Fillcolorplus", "Fillcolorminus", "Ymin", "Ymax"}}
            !NF {{next}}
            !($1 in t) {{print "No extracted browser track " $1 > "/dev/stderr"; exit 1}}
            {{split(t[$1], f, OFS); print $2, f[1], $3, $4, $5, $6, ($7 != "" ? $7 : f[2]), ($8 != "" ? $8 : f[3]); done[$1] = 1}}
            END {{for (k in t) if (!(k in done)) {{print "No label for browser track " k > "/dev/stderr"; bad = 1}}
                 if (bad) exit 1}}' \
            {input.filenames} "$TMPDIR/display.tsv" > "$TMPDIR/filenames.tsv"
        Rscript "{params.script}" "$TMPDIR/filenames.tsv" "{input.genes}" "{input.tes}" "${{name}}" "{params.title}" "{input.htstart}" "{input.htwidth}" "{input.extras}" {params.annotation_colours} "{input.genes_density}" "{input.tes_density}"
        rm -rf {params.trackfolder}
        }} 2>&1 | tee -a "{log}"
        """

rule merge_region_browser_plots:
    input: 
        plots = lambda wildcards: define_individual_browser_plots(wildcards)
    output:
        merged_plots = f"{RESULTS_DIR}/combined/plots/Browser_{{target_name}}__{{env}}__{{analysis_name}}__{{ref_genome}}.pdf"
    log:
        temp(return_log_combined("{analysis_name}", "{env}_{ref_genome}", "merging_browser_{target_name}"))
    conda: CONDA_ENV
    shell:
        """
        pdfunite {input.plots} {output.merged_plots}
        """

############## To plot PCA

rule summarize_tracks_pca:
    input:
        tracks = lambda wildcards: define_input_for_pca(wildcards, "tracks")
    output:
        array = f"{RESULTS_DIR}/combined/matrix/pca_matrix__{{env}}__{{analysis_name}}__{{ref_genome}}.npz"
    params:
        # Samples are named by mapped_name here and labelled by plotPCA, so a
        # label change reruns the plot only.
        sample_keys = lambda wildcards: define_input_for_pca(wildcards, "keys"),
        bs = config['pca_bs'],
        step = config['pca_step']
    log:
        temp(return_log_combined("{analysis_name}", "{ref_genome}", "summarize_tracks_pca_{env}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Summarizing bigwigs for {wildcards.analysis_name} {wildcards.ref_genome} for {wildcards.env} samples\n"
        multiBigwigSummary bins -b {input.tracks} -o {output.array} -l {params.sample_keys} -bs {params.bs} -n {params.step} -p {threads}
        }} 2>&1 | tee -a "{log}"
        """

rule plot_PCA_correlation:
    input:
        array = f"{RESULTS_DIR}/combined/matrix/pca_matrix__{{env}}__{{analysis_name}}__{{ref_genome}}.npz"
    output:
        plot = f"{RESULTS_DIR}/combined/plots/PCA__{{env}}__{{analysis_name}}__{{ref_genome}}.pdf"
    params:
        labels = lambda wildcards: define_input_for_pca(wildcards, "labels"),
        colors = lambda wildcards: define_input_for_pca(wildcards, "colors"),
        bs = config['pca_bs'],
        # Coverage spans orders of magnitude: log2 it, so a few strong peaks
        # don't make the components. mC levels (0-100 %) are used as they are.
        log2 = lambda wildcards: "" if wildcards.env in ("mCG", "mCHG", "mCHH") else "--log2"
    log:
        temp(return_log_combined("{analysis_name}", "{ref_genome}", "plot_PCA_correlation_{env}"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Plotting PCA for {wildcards.analysis_name} {wildcards.ref_genome} for {wildcards.env} samples\n"
        # deeptools 4 plots the samples by default (the old --transpose).
        # A failure fails the job: the targets ask for a PCA only with 3
        # samples or more.
        plotPCA -in {input.array} -T "PCA for {wildcards.env} in {params.bs}bp bins" -o {output.plot} --labels {params.labels:q} --colors {params.colors:q} {params.log2}
        }} 2>&1 | tee -a "{log}"
        """

###
# final rule
rule all_combined:
    input:
        stats = define_final_stats_output(),
        final = lambda wildcards: define_final_combined_output(wildcards.ref_genome)
    output:
        touch = f"{RESULTS_DIR}/combined/chkpts/combined_analysis__{{analysis_name}}__{{ref_genome}}.done"
    localrule: True
    shell:
        """
        touch {output.touch}
        """        
