"""Startup checks on the options file.

Kept separate from samplefile_validation.py, which validates sample sheets.
"""

import copy
import math
import re


# The keys whose text goes into a tool's command as it is, with all below them.
_TOOL_OPTIONS = re.compile(r"(^|_)(params|flags)(_|$)|^(map|process)_[ps]e$"
                           r"|^(param_bg|base|base_mc|middle|star_index)$")


def _walk(node, path, in_flags, problems):
    if isinstance(node, dict):
        for key, val in node.items():
            here = f"{path}.{key}" if path else str(key)
            flags = in_flags or bool(_TOOL_OPTIONS.search(str(key)))
            _walk(val, here, flags, problems)
    elif in_flags and isinstance(node, str) and ('"' in node or "'" in node):
        problems.append((path, node))


def find_quoted_params(config):
    """Locate quote characters in the free-form tool-parameter strings.

    Returns a list of (config path, offending value).

    These strings are pasted into rule bodies and expanded unquoted, so bash
    word-splits them but never strips quotes: "--keep-dup 'all'" reaches the
    tool as the literal argument 'all', which macs2 rejects. Quoting is neither
    needed nor supported, so callers should refuse it at startup rather than
    let a rule fail an hour into a run.
    """
    problems = []
    _walk(config, "", False, problems)
    return problems


def format_quoted_params_error(problems):
    """Render find_quoted_params output as an actionable error message."""
    lines = ["ERROR: quote characters in tool-parameter settings:"]
    for path, value in problems:
        stripped = value.replace('"', "").replace("'", "")
        lines.append(f"  {path}:")
        lines.append(f"      found:   {value}")
        lines.append(f"      use:     {stripped}")
    lines.append(
        "These strings are split into words but not unquoted, so the quotes "
        "would reach the tool as part of the argument."
    )
    return "\n".join(lines)


# --- unknown options ---------------------------------------------------------

ANY = "*"   # in KNOWN_OPTIONS: a key the user names (a genome, a mark)


def _keys(names):
    return dict.fromkeys(names.split())


_ABOVE_0 = {"above": 0}
_COUNT = {"whole": True, "min": 1}

# Theme keys plot_theme_overrides may replace (plot_theme.R holds the themes),
# with what each takes: a number and its bounds (as in NUMBERS), a switch, a
# text, a colour, line types (one or a list), a tuple of choices, or a map from
# data type or mark to a value.
THEME_KEYS = {
    "base_size": _ABOVE_0, "base_family": "text", "line_width": _ABOVE_0,
    "profile_type": ("lines", "fill", "se", "std"), "dash_cycle": "line types",
    "grid_minor": "switch", "panel_spacing": {"min": 0}, "strip_fill": "colour",
    "strip_face": ("plain", "bold", "italic", "bold.italic"),
    "legend_position": ("right", "bottom", "top", "left", "none"),
    "legend_key_width": _ABOVE_0, "legend_max_rows": _COUNT,
    "legend_row_height": _ABOVE_0, "legend_char_width": _ABOVE_0,
    "heatmap_colors": "map", "heatmap_missing_color": "colour",
    "heatmap_interpolation": "map", "heatmap_raster_dpi": _COUNT,
    "heatmap_profile": "switch", "profile_panels_per_row": _COUNT,
    "panel_width": _ABOVE_0, "panel_height": _ABOVE_0,
    "heatmap_column_width": _ABOVE_0, "heatmap_height": _ABOVE_0,
    "profile_strip_height": _ABOVE_0,
}
# R's line types: a name, or the lengths of dashes and gaps in hex digits.
_LINE_TYPE = re.compile(r"solid|dashed|dotted|dotdash|longdash|twodash|([1-9A-Fa-f]{2}){1,4}")
PLOT_THEMES = ("default", "presentation")

_TRIMMED = _keys("ChIP RNA mC sRNA ATAC CUT_RUN CUT_TAG RNAseq RAMPAGE WGBS WGBS_nd PBAT EMseq")
_CONTEXTS = _keys("CG CHG CHH")
_DEG = _keys("test fdr min_log2fc prior_count")
_MATRIX = _keys("base bs base_mc bs_mc before middle after")
_RNA_TRACKS = _keys("param_bg strandedness multimap")
_BISMARK = _keys("map_pe map_se process_pe process_se")

# Every option, nested as in the options file. A key mapped to None is an
# option whose value is checked where it is read; ANY stands for keys the user
# names. An option added to the pipeline goes here and in
# config/epicc-options.yaml (tests/unit/test_known_options.py).
KNOWN_OPTIONS = {
    **_keys("analysis_name repo_folder output_dir genome_dir sample_file only_genome"),
    "genomes": {ANY: _keys(
        "genus species fasta_file gff_file gtf_file te_file alt_te_file gaf_file "
        "gene_info_file structural_rna_fafile star_index genomesize ncbi_taxid "
        "jaspar_db conversion_control_chroms")},
    **_keys("full_analysis te_analysis plot_heatmaps plot_profiles GO trimmed_fastqs "
            "force_bam_realign keep_intermediates keep_trimmed_fastqs keep_final_bams "
            "keep_merged_bams keep_shifted_bams keep_cx_reports keep_dmc_intermediates "
            "keep_dmc_inputs use_node_tmpdir sample_registration uid_prefix_length "
            "hash_local_inputs sra_source"),
    "quality_threshold": _TRIMMED, "min_read_length": _TRIMMED, "trim_front": _TRIMMED,
    "adapter1": _TRIMMED, "adapter2": _TRIMMED,
    **_keys("chip_fingerprint_plots fingerprint_samples chip_aligner atac_aligner "
            "chromap_extra_flags chip_mapping_strategy atac_mapping_strategy"),
    "bt2_mapping_strategy": {ANY: _keys("map_pe map_se min_mapq")},
    "chip_tracks": _keys("binsize params"), "atac_tracks": _keys("binsize params"),
    "chip_callpeaks": _keys("params"),
    "cut_callpeaks": _keys("broad_caller narrow_caller epic2_params seacr_norm "
                           "seacr_threshold macs2_params_pe macs2_params_se"),
    "pseudorep_control": None,
    "atac_callpeaks": _keys("peaktype params"),
    "rampage_calltss": _keys("params"),
    "diffpeaks_params": _keys("chip_pe chip_se ATAC_pe ATAC_se"),
    **_keys("upset_allreps srna_upset_allreps srna_upset_require_all_reps upset_n_intersections"),
    "rna_tracks": {"RNAseq": _RNA_TRACKS, "RAMPAGE": _RNA_TRACKS},
    **_keys("rna_deduplicate methylation_contexts pca_bs pca_step"),
    "mC_mapping": dict.fromkeys(("WGBS", "WGBS_nd", "PBAT", "EMseq"), _BISMARK),
    "dmr_caller": None,
    "dmr_thresholds": {"min_diff": _CONTEXTS, "valley": _CONTEXTS, "maxseg": _CONTEXTS,
                       **_keys("sigma_n min_cytosines q_value min_size bin_size min_gap "
                               "min_reads maxdist")},
    "deg_options": _DEG, "srna_deg_options": {**_DEG, "normalization": None},
    "custom_script_dmrs": None,
    "dmc_methylation": {"alignment": _keys("preset"), "pileup": _keys("combine_mods")},
    "nextflex_v3_deduplication": None,
    "structural_rna_classes": _keys("filter keep"),
    **_keys("rfam_pin_release infernal_threshold shortstack_params shortstack_dn_mirna "
            "srna_min_size srna_max_size srna_heatmap_sizes plot_theme"),
    "plot_theme_overrides": {k: {ANY: None} if v == "map" else None
                             for k, v in THEME_KEYS.items()},
    "plot_order": _keys("group_by samples marks"),
    "plot_ranges": {k: {ANY: None} for k in ("heatmap", "profile", "browser")},
    **_keys("plot_allreps heatmaps_scales stranded_heatmaps heatmaps_sort_options profiles_scale"),
    "heatmaps": {"regions": _MATRIX, "tss": _MATRIX, "tes": _MATRIX},
    **_keys("heat_mcg heat_mchg heat_mchh motifs motifs_allreps jaspar_pin_release"),
    "motif_params": _keys("min_region_size meme_nmotifs streme_nmotifs min_width max_width"),
    **_keys("motif_target_file_label motif_target_file motif_ref_genome "
            "rnaseq_target_file_label rnaseq_target_file rnaseq_background_file "
            "srna_target_file_label srna_target_file heatmap_target_file_label "
            "heatmap_target_file heatmap_target_labels browser_target_file_label "
            "browser_target_file browser_TE_file browser_extra_tracks browser_scales"),
    "browser_colors": {ANY: _keys("line fill fill_below")},
    **_keys("chromosome_bs fixed_mc_scales fixed_mcg fixed_mchg fixed_mchh"),
}


def _is_option(path, known):
    for key in path:
        if not isinstance(known, dict) or (key not in known and ANY not in known):
            return False
        known = known[key] if key in known else known[ANY]
    return True


def unknown_options(config, known=KNOWN_OPTIONS, _path=()):
    """The keys of `config` that name no option, each as its full path
    (`genomes.ColCEN.te_fil`), in the config's order."""
    out = []
    for key, value in config.items():
        key = str(key)
        if key not in known and ANY not in known:
            name = ".".join((*_path, key))
            if "." in key and _is_option((*_path, *key.split(".")), KNOWN_OPTIONS):
                name += " (one key per line, nested, not joined by dots)"
            out.append(name)
            continue
        sub = known[key] if key in known else known[ANY]
        if isinstance(sub, dict) and isinstance(value, dict):
            out += unknown_options(value, sub, (*_path, key))
    return out


def unknown_options_error(names, where):
    """The message that stops a run. `where` says where the options were given:
    "in <options file>" or "on the command line"."""
    many = len(names) > 1
    return (f"Unknown option{'s' if many else ''} given {where}: {', '.join(names)}. "
            f"Remove {'them' if many else 'it'} and start a new run.")


# Blocks that take one value for all their keys, and those whose entries the
# user names and that are of no use without their settings.
_ONE_VALUE_BLOCKS = {("dmr_thresholds", key) for key in ("min_diff", "valley", "maxseg")}
_NAMED_BLOCKS = ("genomes", "bt2_mapping_strategy")


def bare_blocks(config, shipped, known=KNOWN_OPTIONS, _path=()):
    """The options of `config` that take `option: value` lines and have none:
    a text, a number or a list in their place, each as its full path. An empty
    one takes its shipped value (`fill_empty`), so only an entry the user named
    (a genome, a mapping strategy) and the shipped file lacks is counted."""
    out = []
    for key, value in config.items():
        sub = known.get(key, known.get(ANY))
        path = (*_path, str(key))
        if not isinstance(sub, dict) or _path == ("browser_colors",):   # or a colour, or a palette
            continue
        if isinstance(value, dict):
            out += bare_blocks(value, shipped.get(key) or {}, sub, path)
        elif value is None:
            if _path in {(block,) for block in _NAMED_BLOCKS} and not shipped.get(key):
                out.append(".".join(path))
        elif isinstance(value, list) or path not in _ONE_VALUE_BLOCKS:
            out.append(".".join(path))
    return out


def _names_not_text(config, _path=()):
    """The names before a colon that YAML reads as something else than text (a
    genome `38:`), each as its full path."""
    out = []
    for key, value in config.items():
        path = (*_path, str(key))
        if not isinstance(key, str):
            out.append(".".join(path))
        if isinstance(value, dict):
            out += _names_not_text(value, path)
    return out


def option_errors(config, where, shipped, unknown=()):
    """The messages that stop a run on the options `config` holds, one per kind
    of error: unknown options (`unknown`: others given at the same place),
    names that are not text, and blocks without their lines. `shipped` is the
    options file EPICC ships."""
    lines = []
    if names := _names_not_text(config):
        lines.append(f"Name{'s' if len(names) > 1 else ''} read as a number, a date or a yes/no {where}: "
                     f"{', '.join(names)}. Put {'them' if len(names) > 1 else 'it'} in quotes, and start a new run.")
        return lines
    if names := [*unknown, *unknown_options(config)]:
        lines.append(unknown_options_error(names, where))
    if names := bare_blocks(config, shipped):
        many = len(names) > 1
        lines.append(f"Option{'s' if many else ''} without `option: value` lines {where}: "
                     f"{', '.join(names)}. Add the lines or remove {'them' if many else 'it'}, "
                     "and start a new run.")
    return lines


def fill_empty(config, shipped):
    """Give every option left empty its shipped value, in place, as one that is
    not in the options file has: Snakemake puts the empty value over the shipped
    one. In a genome's entry an empty file or setting is one it doesn't have, as
    is "<auto>": both are taken out, so the rest of the code reads neither."""
    for key, value in shipped.items():
        if key not in config:
            continue
        if config[key] is None:
            config[key] = copy.deepcopy(value)
        elif key != "genomes" and isinstance(value, dict) and isinstance(config[key], dict):
            fill_empty(config[key], value)
    genomes = config.get("genomes")
    for genome, entry in (genomes.items() if isinstance(genomes, dict) else ()):
        if entry is None and genome in (shipped.get("genomes") or {}):
            genomes[genome] = copy.deepcopy(shipped["genomes"][genome])
        elif isinstance(entry, dict):
            genomes[genome] = {k: v for k, v in entry.items() if v not in (None, "<auto>")}


def run_options(user, shipped):
    """The options a run has: those of the user's file put over the shipped
    ones, as Snakemake does, then `fill_empty`."""
    def over(base, new):
        out = dict(base)
        for key, value in new.items():
            both = isinstance(value, dict) and isinstance(base.get(key), dict)
            out[key] = over(base[key], value) if both else value
        return out
    config = over(copy.deepcopy(shipped), user)
    fill_empty(config, shipped)
    return config


def config_entries(entries):
    """`--config` entries (key=value texts) as a mapping, each value read as
    YAML, as Snakemake reads them."""
    import yaml
    out = {}
    for entry in entries:
        key, _, value = entry.partition("=")
        try:
            out[key] = yaml.safe_load(value)
        except yaml.YAMLError:
            out[key] = value
    return out


# --- plot theme --------------------------------------------------------------

HEATMAP_INTERPOLATIONS = ("bilinear", "nearest")

# Data types the theme's per-type maps name (plot_theme.R's heatmap_colors /
# heatmap_interpolation, kept in step by a test), plus the mC contexts the
# display table uses as types. A map entry may also name a single mark.
THEME_TYPES = ("default", "ChIP", "ATAC", "RNAseq", "RAMPAGE", "sRNA", "mC",
               "mCG", "mCHG", "mCHH")


def min_mapq(config, strategy):
    """The minimum MAPQ of a mapping strategy: a whole number from 0 (no
    filter) to 255, or a ValueError naming the option."""
    value = config["bt2_mapping_strategy"][strategy].get("min_mapq")
    text = str(value).strip()
    if isinstance(value, bool) or not (text.isascii() and text.isdigit()) or int(text) > 255:
        raise ValueError(f"bt2_mapping_strategy.{strategy}.min_mapq must be a whole number "
                         f"from 0 (no MAPQ filter) to 255, not {value!r}")
    return int(text)


# Theme keys that are maps from data type (or mark) to a value.
_TYPE_MAPS = ("heatmap_colors", "heatmap_interpolation")


def _colormap_names():
    import json
    import os
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plot_colormaps.json")
    with open(path) as fh:
        return set(json.load(fh)["maps"])


def _known_colormap(name, names):
    return name in names or (name.endswith("_r") and name[:-2] in names)


def _check_type_maps(overrides):
    """Refuse a malformed heatmap_colors / heatmap_interpolation entry at
    startup rather than when the first heatmap is drawn."""
    names = None
    for key in _TYPE_MAPS:
        for entry, v in overrides.get(key, {}).items():
            at = f"plot_theme_overrides.{key}.{entry}"
            if v is None and key == "heatmap_colors":
                raise ValueError(f"{at} is empty; quote a hex colour ('#1b9e77'): unquoted, "
                                 "YAML reads # as the start of a comment")
            if key == "heatmap_interpolation":
                if v not in HEATMAP_INTERPOLATIONS:
                    raise ValueError(f"{at} must be one of {', '.join(HEATMAP_INTERPOLATIONS)}, got {v!r}")
            elif isinstance(v, str):
                names = names or _colormap_names()
                if not _known_colormap(v, names):
                    raise ValueError(
                        f"{at}: unknown colour map {v!r} (add _r to reverse one). "
                        f"Known maps: {', '.join(sorted(names))}")
            elif not (isinstance(v, list) and len(v) >= 2 and all(isinstance(c, str) for c in v)):
                raise ValueError(f"{at} must be a colour-map name or a list of at least two colours")
            elif not all(map(r_colour_hex, v)):
                wrong = next(c for c in v if not r_colour_hex(c))
                raise ValueError(f"{at}: {wrong!r} is not a hex colour (#RRGGBB) or an R colour name")
            elif not any(is_visible(c) for c in v):
                raise ValueError(f"{at}: every colour is white or nearly so, so the heatmap "
                                 "would be blank; end the list on a darker colour (white:darkgreen)")


# The lightest colour that still shows on a white page: WCAG relative
# luminance 0.75 (viridis' yellow #d8e219 is 0.69; ivory, lightyellow and
# magma's top #fcfdbf are above). The builder uses the same value.
VISIBLE_LUMINANCE = 0.75


def colour_luminance(hex_colour):
    """WCAG relative luminance of a #rrggbb or #rrggbbaa colour as drawn on a
    white page (0 black, 1 white): an alpha is blended with white first, so
    black at 6 % opacity counts as the near-white it looks like."""
    alpha = int(hex_colour[7:9], 16) / 255 if len(hex_colour) == 9 else 1.0

    def lin(v):
        v = alpha * int(v, 16) / 255 + (1 - alpha)
        return v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4
    r, g, b = (lin(hex_colour[i:i + 2]) for i in (1, 3, 5))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def is_visible(colour):
    """Whether `colour`, one R knows, shows on white (luminance at most
    VISIBLE_LUMINANCE)."""
    return colour_luminance(r_colour_hex(colour)) <= VISIBLE_LUMINANCE


def plot_theme_spec(config):
    """The plot-theme choice handed to the R plotting scripts, as JSON.

    `plot_theme` names a built-in theme of workflow/scripts/plot_theme.R and
    `plot_theme_overrides` replaces individual keys of it (THEME_KEYS); a key
    left empty is as if absent. Raises ValueError on an unknown theme or key
    and on a value of the wrong kind, so the Snakefile can refuse it at
    startup.
    """
    import json

    name = config.get("plot_theme") or "default"
    overrides = config.get("plot_theme_overrides") or {}
    if name not in PLOT_THEMES:
        raise ValueError(f"plot_theme must be one of {', '.join(PLOT_THEMES)}, got {name!r}")
    if not isinstance(overrides, dict):
        raise ValueError(
            "plot_theme_overrides must be a mapping of theme keys to values, "
            f"got {type(overrides).__name__}")
    overrides = {k: _theme_value(k, v) for k, v in overrides.items() if v is not None}
    _check_type_maps(overrides)
    return json.dumps({"theme": name, "overrides": overrides}, sort_keys=True)


def _theme_value(key, value):
    """The value of a theme key, checked. A number or a switch is read from text
    too, as `--config` hands them over."""
    at, kind = f"plot_theme_overrides.{key}", THEME_KEYS.get(key)
    if kind is None:
        raise ValueError(f"{at} is not a theme key; the keys are {', '.join(THEME_KEYS)}")
    if isinstance(kind, tuple):
        if value not in kind:
            raise ValueError(f"{at} must be one of {', '.join(kind)}, got {value!r}")
        return value
    if kind == "switch":
        return _flag({at: value}, at, None)
    if isinstance(kind, dict):
        number = _number(value, kind)
        if number is None:
            raise ValueError(f"{at} must be {_number_wanted(kind)}, got {value!r}")
        return number
    texts = value if isinstance(value, list) and value else [value]
    ok = {"text": isinstance(value, str),
          "colour": r_colour_hex(value) is not None,
          "line types": all(isinstance(v, str) and _LINE_TYPE.fullmatch(v) for v in texts),
          "map": isinstance(value, dict)}[kind]
    if not ok:
        want = {"text": "a text", "colour": "a hex colour (\"#RRGGBB\") or an R colour name",
                "line types": "a list of R line types (solid, dashed, dotted, dotdash, longdash, twodash, "
                              "or dash and gap lengths in quotes, as \"1343\")",
                "map": "a mapping of data types or marks to values"}
        raise ValueError(f"{at} must be {want[kind]}, got {value!r}")
    return value


def unmatched_theme_entries(config, marks):
    """heatmap_colors / heatmap_interpolation entries that name neither a data
    type of the theme nor one of `marks`, the marks this run plots. Such an
    entry is never looked up -- a typo, most likely -- and its columns fall
    back to their data type's entry."""
    overrides = config.get("plot_theme_overrides") or {}
    known = set(THEME_TYPES) | set(marks)
    return [f"plot_theme_overrides.{key}.{entry}"
            for key in _TYPE_MAPS
            for entry in (overrides.get(key) or {})
            if entry not in known]


# --- user-set plot ranges (epicc output --*-plot-range) ---------------------------

PLOT_RANGE_KINDS = ("heatmap", "profile", "browser")


def plot_ranges_spec(config):
    """`plot_ranges` as {kind: {key: (min, max)}} for each kind of
    PLOT_RANGE_KINDS: the axis range `epicc output --heatmap-plot-range`,
    `--profile-plot-range` or `--browser-plot-range KEY=MIN:MAX` fixes for the
    columns of a data type or mark -- a heatmap's colour scale, a profile's y
    axis (the metaplots and the profiles above a heatmap's columns), a browser
    track's y axis. A key is looked up like a heatmap_colors entry
    (`range_for`). Missing or empty: every kind {}. `epicc run` and `validate`
    refuse the key (one range per type rarely fits every target of a run);
    the Snakefile takes it from any source. Raises ValueError on a malformed
    entry."""
    out = {k: {} for k in PLOT_RANGE_KINDS}
    value = config.get("plot_ranges")
    if not value:
        return out
    if not isinstance(value, dict):
        raise ValueError(f"plot_ranges must map {', '.join(PLOT_RANGE_KINDS)} to ranges, got {value!r}")
    unknown = [k for k in value if k not in PLOT_RANGE_KINDS]
    if unknown:
        raise ValueError(f"plot_ranges: unknown kind(s) {', '.join(map(repr, unknown))}; "
                         f"choose from {', '.join(PLOT_RANGE_KINDS)}")
    for kind, ranges in value.items():
        if not ranges:
            continue
        if not isinstance(ranges, dict):
            raise ValueError(f"plot_ranges.{kind} must map a data type or mark to [min, max], "
                             f"got {ranges!r}")
        for key, rng in ranges.items():
            at = f"plot_ranges.{kind}.{key}"
            if not isinstance(key, str) or not key:
                raise ValueError(f"plot_ranges.{kind} keys must be data types or marks, got {key!r}")
            if (not isinstance(rng, (list, tuple)) or len(rng) != 2
                    or any(_number(v, {}) is None for v in rng)):
                raise ValueError(f"{at} must be [min, max], two numbers, got {rng!r}")
            lo, hi = float(rng[0]), float(rng[1])
            if not lo < hi:
                raise ValueError(f"{at}: min ({rng[0]}) must be below max ({rng[1]})")
            out[kind][key] = (lo, hi)
    return out


def unmatched_plot_ranges(ranges, marks):
    """plot_ranges entries (`ranges` from plot_ranges_spec) whose key names
    neither a data type or family range_for looks up nor one of `marks`, the
    marks this run plots: never looked up -- a typo, most likely (keys are
    case-sensitive: atac is not ATAC)."""
    known = (set(THEME_TYPES) - {"default"}) | set(marks)
    return [f"plot_ranges.{kind}.{key}"
            for kind in PLOT_RANGE_KINDS
            for key in (ranges.get(kind) or {})
            if key not in known]


def range_for(ranges, dtype, mark):
    """The range of a plotted column: its mark's entry (an IP_target, ATAC,
    RAMPAGE, sRNA_24nt, mCG), else its data type's (ChIP, RNAseq, RAMPAGE,
    sRNA, mCG), else its family's (mC for a context), as plot_theme.R looks
    up heatmap_colors. None when no entry applies."""
    if not ranges:
        return None
    for k in (mark, dtype, "mC" if str(dtype).startswith("mC") else None):
        if k and k in ranges:
            return ranges[k]
    return None


# --- browser track colours (browser_colors) -----------------------------------

# The browser's annotation tracks, which take a browser_colors entry of their
# own; every other key is a mark, as the browser names its tracks (an
# IP_target, ATAC, RNAseq, RAMPAGE, sRNA_<size>nt, mCG / mCHG / mCHH), or a
# data type, whose entry colours each of its marks without one of its own.
BROWSER_ANNOTATION_KEYS = ("genes", "TEs")
# What an entry may set: a data track's outline, its fill above the baseline
# and its fill below it (fold-change dips, a minus strand drawn negative); an
# annotation track's outline and fill.
BROWSER_TRACK_FIELDS = ("line", "fill", "fill_below")
BROWSER_ANNOTATION_FIELDS = ("line", "fill")
# Data types a browser_colors entry may name (THEME_TYPES but default and the
# mC contexts, which are marks): ChIP for every IP_target, ATAC, RNAseq,
# RAMPAGE, sRNA for every size, mC for every context.
BROWSER_DATA_TYPES = ("ChIP", "ATAC", "RNAseq", "RAMPAGE", "sRNA", "mC")

_R_COLOURS = None


def _r_colours():
    """{name: hex} of R's colours() (r_colors.json, dev/gen_r_colors.py)."""
    global _R_COLOURS
    if _R_COLOURS is None:
        import json
        import os
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "r_colors.json")
        with open(path) as fh:
            _R_COLOURS = json.load(fh)["colors"]
    return _R_COLOURS


def r_colour_hex(value):
    """A colour as R reads it, in lowercase hex (#rrggbb, or #rrggbbaa with an
    alpha): #RGB, #RGBA, #RRGGBB, #RRGGBBAA (a short form's digits doubled, as
    R reads them), an R colour name (case and spaces ignored, as R does: "Dark
    Green" is darkgreen) or transparent. None when R would not know it."""
    if not isinstance(value, str):
        return None
    s = value.strip()
    if s.startswith("#"):
        h = s[1:]
        if len(h) in (3, 4, 6, 8) and all(c in "0123456789abcdefABCDEF" for c in h):
            if len(h) < 6:
                h = "".join(c * 2 for c in h)
            return "#" + h.lower()
        return None
    name = s.replace(" ", "").lower()
    if name == "transparent":
        return "#ffffff00"
    return _r_colours().get(name)


def browser_colors_spec(config):
    """`browser_colors` as {key: {field: hex}}: the colours of the browser's
    data tracks, per mark (an IP_target, ATAC, RNAseq, RAMPAGE, sRNA_<size>nt,
    mCG / mCHG / mCHH) or per data type (BROWSER_DATA_TYPES; each of its marks
    without an entry of its own, `browser_entry`), and of the `genes` and
    `TEs` annotation tracks.

    An entry is one colour or a mapping of fields to colours. One colour is a
    data track's line, its fills derived from it as from the default palette
    (plot_colours.track_colours), and an annotation track's fill. A mapping
    sets any of `line`, `fill`, `fill_below` (data tracks) or `line`, `fill`
    (annotation tracks); a field it leaves out keeps its default, the fills
    derived from the line. Colours are resolved to hex here, so a bad one
    stops the run at startup rather than when the first browser is drawn.
    An entry whose track would not show on white (a line too light,
    `is_visible`, and no fill that shows) is refused. `default` names the
    palette the marks without an entry take in turn (`_browser_palette`;
    spec["default"] is then a list of hex). Missing, null or {}: {}. Raises
    ValueError."""
    value = config.get("browser_colors")
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise ValueError("browser_colors must map marks, data types, genes or TEs to colours, "
                         f"got {value!r}")
    out = {}
    for key, entry in value.items():
        if not isinstance(key, str) or not key:
            raise ValueError(f"browser_colors keys must be marks, data types, genes or TEs, got {key!r}")
        at = f"browser_colors.{key}"
        if key == "default":
            out[key] = _browser_palette(at, entry)
            continue
        if entry is None:
            raise ValueError(f"{at} is empty; quote a hex colour ('#1b9e77'): unquoted, "
                             "YAML reads # as the start of a comment")
        annotation = key in BROWSER_ANNOTATION_KEYS
        fields = BROWSER_ANNOTATION_FIELDS if annotation else BROWSER_TRACK_FIELDS
        if isinstance(entry, str):
            entry = {"fill" if annotation else "line": entry}
        elif not isinstance(entry, dict) or not entry:
            raise ValueError(f"{at} must be a colour or a mapping of {', '.join(fields)} "
                             f"to colours, got {entry!r}")
        unknown = [f for f in entry if f not in fields]
        if unknown:
            raise ValueError(f"{at}: unknown field(s) {', '.join(map(repr, unknown))}; "
                             f"{'an annotation track' if annotation else 'a data track'} "
                             f"takes {', '.join(fields)}")
        resolved = {}
        for field, colour in entry.items():
            if colour is None:
                raise ValueError(f"{at}.{field} is empty; quote a hex colour ('#1b9e77'): "
                                 "unquoted, YAML reads # as the start of a comment")
            h = r_colour_hex(colour)
            if h is None:
                raise ValueError(f"{at}.{field}: {colour!r} is no colour R knows: give "
                                 "#RRGGBB, #RRGGBBAA, #RGB or an R colour name "
                                 "(darkgreen, grey60)")
            resolved[field] = h
        hidden = lambda f: f in resolved and not is_visible(resolved[f])
        if annotation:
            invisible = hidden("line") and hidden("fill")
        else:
            # A line too light to see needs a fill that shows (fills derived
            # from a white line are white).
            invisible = hidden("line") and not any(
                f in resolved and is_visible(resolved[f]) for f in ("fill", "fill_below"))
        if invisible:
            raise ValueError(f"{at}: the track's colours are white or nearly so, so it would "
                             "not show; give it a darker line or a fill")
        out[key] = resolved
    return out


def _browser_palettes():
    try:   # as the Snakefile imports it, or with workflow/scripts on the path
        from scripts.plot_colours import BROWSER_PALETTES
    except ImportError:
        from plot_colours import BROWSER_PALETTES
    return BROWSER_PALETTES


def _browser_palette(at, entry):
    """A browser_colors `default` entry as a list of hex: a palette name
    (plot_colours.BROWSER_PALETTES: Set2_Dark2, the default, tab10, Set1, ...),
    its colours too light to see on white skipped (`palette_skipped`), or a
    list of colours, each of which must show on white; given to the marks in
    the browsers' order."""
    palettes = _browser_palettes()
    if isinstance(entry, str):
        if entry in palettes:
            return [c for c in palettes[entry] if is_visible(c)]
        if r_colour_hex(entry) is not None:
            raise ValueError(f"{at}: {entry!r} is a colour, not a palette: name a palette "
                             f"({', '.join(palettes)}) or give a list of colours "
                             f"([{entry}] colours every mark alike)")
        raise ValueError(f"{at}: unknown palette {entry!r}; choose from "
                         f"{', '.join(palettes)}, or give a list of colours")
    if not isinstance(entry, list) or not entry:
        raise ValueError(f"{at} must be a palette name ({', '.join(palettes)}) "
                         f"or a list of colours, got {entry!r}")
    out = []
    for colour in entry:
        h = r_colour_hex(colour) if isinstance(colour, str) else None
        if h is None:
            raise ValueError(f"{at}: {colour!r} is no colour R knows")
        if not is_visible(h):
            raise ValueError(f"{at}: {colour!r} is white or nearly so, so its marks would "
                             "not show; give darker colours")
        out.append(h)
    return out


def palette_skipped(config):
    """The colours of the named palette browser_colors `default` picks that
    are too light to see on white, which the marks skip ([] for a list of
    colours, no default or a palette without any)."""
    name = (config.get("browser_colors") or {}).get("default") \
        if isinstance(config.get("browser_colors"), dict) else None
    if not isinstance(name, str):
        return []
    return [c for c in _browser_palettes().get(name, []) if not is_visible(c)]


def browser_entry(spec, dtype, mark):
    """The browser_colors entry of a plotted column, {field: hex}: its mark's
    own (an IP_target, ATAC, RNAseq, RAMPAGE, sRNA_24nt, mCG), else its data
    type's (ChIP, ATAC, RNAseq, RAMPAGE, sRNA, mC for a context), whole: a
    mark's entry replaces its type's rather than merging with it. {} when neither."""
    if mark in spec:
        return spec[mark]
    return spec.get("mC" if str(dtype).startswith("mC") else dtype, {})


def unmatched_browser_colors(spec, marks, types):
    """browser_colors keys that name no annotation track and none of `marks`
    or `types`, the marks this run plots and their data types: never looked
    up -- a typo, most likely (keys are case-sensitive), a mark of another
    sample sheet, or a data type the run has no sample of."""
    known = set(BROWSER_ANNOTATION_KEYS) | {"default"} | set(marks) | set(types)
    return [f"browser_colors.{key}" for key in spec if key not in known]


# --- which heatmaps and profiles a full run draws -----------------------------

MATRIX_KINDS = ("regions", "tss", "tes")


def plot_matrix_kinds(config, key):
    """The matrix kinds (regions, tss, tes) whose `key` plots a full run draws.

    `plot_heatmaps` / `plot_profiles` list them; [] draws none, and a missing
    or null key draws all three.
    The matrices behind a plot are built only when a plot asks for them, so a
    kind no heatmap or profile names costs no computeMatrix run either.
    Returned in MATRIX_KINDS order. Raises ValueError on anything else.
    """
    value = config.get(key)
    if value is None:
        return list(MATRIX_KINDS)
    if isinstance(value, str) or not isinstance(value, (list, tuple)):
        raise ValueError(
            f"{key} must be a list of matrix kinds ({', '.join(MATRIX_KINDS)}), or [] for none; "
            f"got {value!r}")
    unknown = [v for v in value if v not in MATRIX_KINDS]
    if unknown:
        raise ValueError(
            f"{key}: unknown matrix kind(s) {', '.join(map(repr, unknown))}; "
            f"choose from {', '.join(MATRIX_KINDS)}")
    return [k for k in MATRIX_KINDS if k in value]


MOTIF_DEFAULTS = {"min_region_size": 8, "meme_nmotifs": 3, "streme_nmotifs": None,
                  "min_width": 6, "max_width": 20}


def motif_settings(config):
    """motif_params with defaults filled in, and the startup warnings.

    meme_nmotifs is meme-chip's -meme-nmotifs (default 3, MEME-ChIP's own).
    streme_nmotifs is -streme-nmotifs: null (default) leaves STREME uncapped,
    so it reports motifs until its hold-out p-value passes 0.05, as meme-chip
    does without the option. 0 skips that finder in either case. A missing or
    null motif_params gives the defaults. Raises ValueError on a malformed
    value.
    """
    given = config.get("motif_params") or {}
    if not isinstance(given, dict):
        raise ValueError(f"motif_params must be a mapping; got {given!r}")
    settings = {**MOTIF_DEFAULTS,
                **{k: v for k, v in given.items() if k in MOTIF_DEFAULTS}}
    for key in MOTIF_DEFAULTS:
        value = settings[key]
        # snakemake --config hands nested values over as strings
        if isinstance(value, str):
            text = value.strip()
            if key == "streme_nmotifs" and text.lower() in ("null", "none", "~", ""):
                value = None
            elif text.isdigit():
                value = int(text)
        settings[key] = value
        if key == "streme_nmotifs" and value is None:
            continue
        if not isinstance(value, int) or isinstance(value, bool) or value < 0:
            raise ValueError(
                f"motif_params.{key} must be a whole number of 0 or more"
                + (", or null for no cap" if key == "streme_nmotifs" else "")
                + f"; got {value!r}")
    for key in ("min_width", "max_width"):
        if not 3 <= settings[key] <= 30:
            raise ValueError(f"motif_params.{key} must be from 3 to 30, as meme-chip takes; got {settings[key]!r}")
    if settings["min_region_size"] < settings["min_width"]:
        raise ValueError("motif_params.min_region_size is below min_width "
                         f"({settings['min_region_size']} < {settings['min_width']}), and MEME fails on "
                         "regions shorter than that")
    if settings["min_width"] > settings["max_width"]:
        raise ValueError("motif_params.min_width is larger than max_width "
                         f"({settings['min_width']} > {settings['max_width']})")
    unknown = sorted(set(given) - set(MOTIF_DEFAULTS))
    if unknown:
        raise ValueError("motif_params: unknown key(s) " + ", ".join(unknown)
                         + "; known: " + ", ".join(MOTIF_DEFAULTS))
    return settings


RNA_DEDUP_MODES = ("none", "pe", "all")


def rna_dedup_mode(config):
    """rna_deduplicate as none / pe / all.

    none marks no mRNA-seq duplicates, pe marks them in paired-end samples
    only, all in single-end samples too; absent or null is none. Raises
    ValueError on anything else.
    """
    value = config.get("rna_deduplicate")
    if value is None:
        return "none"
    text = str(value).strip().lower()
    if text in RNA_DEDUP_MODES:
        return text
    raise ValueError(f"rna_deduplicate must be one of {', '.join(RNA_DEDUP_MODES)}; "
                     f"got {value!r}")


PSEUDOREP_CONTROL_MODES = ("matched", "halves", "full")


def pseudorep_control_mode(config):
    """pseudorep_control: the control of a ChIP/CUT&x pseudo-replicate call.

    matched (default): a random sample of the parent call's control with as
    many reads as the IP pseudo-replicate (all of it when it has fewer);
    halves: the control's pseudo-replicate, split as the IP is; full: the
    whole control (the ENCODE pipeline). Missing or null is matched. Raises
    ValueError on anything else.
    """
    value = config.get("pseudorep_control")
    if value is None:
        return "matched"
    text = str(value).strip().lower()
    if text in PSEUDOREP_CONTROL_MODES:
        return text
    raise ValueError(f"pseudorep_control must be one of "
                     f"{', '.join(PSEUDOREP_CONTROL_MODES)}; got {value!r}")


# ShortStack's own defaults for the Dicer size range (ShortStack 4).
SHORTSTACK_DICER_DEFAULTS = (21, 24)


# The shortest prefix argparse (allow_abbrev, ShortStack's default) takes for
# --dicermin or --dicermax: anything shorter matches both.
_DICER_STEM = "--dicerm"


def _names_flag(name, flag):
    """Whether an option name (before any `=`) is `flag` as argparse reads
    it: in full, or an unambiguous prefix (`--dicermi` for --dicermin)."""
    return name == flag or (len(name) > len(_DICER_STEM) and flag.startswith(name))


def _flag_value(tokens, flag):
    """The value of `flag` in a ShortStack argument list, as `--flag V` or
    `--flag=V`, the name in full or abbreviated as argparse allows; the last
    occurrence wins, as with argparse. None if absent."""
    value = None
    for i, tok in enumerate(tokens):
        name, eq, rest = tok.partition("=")
        if not name.startswith(_DICER_STEM) or not _names_flag(name, flag):
            continue
        if eq:
            value = rest
        else:
            if i + 1 >= len(tokens):
                raise ValueError(f"shortstack_params: {flag} has no value")
            value = tokens[i + 1]
    return value


def shortstack_settings(config):
    """shortstack_params and the Dicer size range it sets, (params, (min, max)).

    shortstack_params is passed whole to the per-sample ShortStack run
    (map_srna). Its --dicermin/--dicermax, or ShortStack's 21/24 when it
    names neither, are also the joint ShortStack run's and the size classes
    of the sRNA clusters (clusters.bed, the UpSet plots), so the two runs
    always share one Dicer range. srna_min_size/srna_max_size are separate:
    they pick the read sizes of the tracks and the size-stats zoom.

    Raises ValueError on a Dicer bound that is not a positive integer or a
    min above the max.
    """
    params = config.get("shortstack_params")
    params = "" if params is None else str(params)
    tokens = params.split()
    bounds = []
    for flag, default in zip(("--dicermin", "--dicermax"), SHORTSTACK_DICER_DEFAULTS):
        value = _flag_value(tokens, flag)
        if value is None:
            bounds.append(default)
            continue
        try:
            n = int(value)
        except ValueError:
            n = 0
        if n < 1:
            raise ValueError(f"shortstack_params: {flag} must be a positive integer, "
                             f"got {value!r}")
        bounds.append(n)
    if bounds[0] > bounds[1]:
        raise ValueError(f"shortstack_params: --dicermin ({bounds[0]}) is above "
                         f"--dicermax ({bounds[1]})")
    return params, tuple(bounds)


# Options of bamCompare that bamCoverage doesn't have.
_BAMCOMPARE_ONLY = {"--scaleFactorsMethod", "--scaleFactors", "--operation", "--pseudocount",
                    "--skipZeroOverZero", "--sampleLength", "-l", "--numberOfSamples", "-n"}


def coverage_options(params):
    """The bamCoverage options of a ChIP replicate's own track, out of
    `chip_tracks.params`, which are bamCompare's (IP over control): those only
    bamCompare has are left out. When bamCompare brings IP and control to one
    depth itself (--scaleFactorsMethod readCount, its default, or SES), a track
    alone is normalised by CPM. So the tracks of libraries of different depths
    can be compared, as the PCA does."""
    options = []   # [option, its values...]
    for token in str(params).split():
        if token.startswith("-") and not re.fullmatch(r"-[\d.]+", token):
            name, equal, value = token.partition("=")
            options.append([name, value] if equal else [name])
        elif options:
            options[-1].append(token)
    given = {o[0]: o[1:] for o in options}
    kept = [o for o in options if o[0] not in _BAMCOMPARE_ONLY]
    if given.get("--scaleFactorsMethod") != ["None"]:
        kept = [o for o in kept if o[0] != "--normalizeUsing"] + [["--normalizeUsing", "CPM"]]
    return " ".join(" ".join(o) for o in kept)


def _flag(config, key, default):
    value = config.get(key, default)
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ("true", "yes", "on", "1"):
        return True
    if text in ("false", "no", "off", "0"):
        return False
    raise ValueError(f"{key} must be true or false; got {value!r}")


# --- names that end up in file names -------------------------------------------

# Names take letters, digits, '.', '-' and '_': file names, shell commands and
# lists such as `label=type:label=type` are made from them.
UNSAFE_NAME_CHARS = r"[^A-Za-z0-9._-]"

# What the commands can't take in the path of a folder: %, : and , have a
# meaning in printf formats, `id:file` lists and lists of read files.
_UNSAFE_PATH_CHARS = r'[\\\s\'\";&|<>$`!{}()\[\]?*~#%:,]'

# A relative path the tools take for an option (-results/a.bg) or awk for a
# variable to set (results_q=0.05/a.bg).
_OPTION_LIKE_PATH = re.compile(r"-|[^/]*=")

# What the pipeline calls its own gene lists and region sets, in the place of
# a target file's label.
_OWN_TARGETS = re.compile(r"all_genes|protein_coding_genes|unique_DEGs|new_clusters|full_chromosomes"
                          r"|all_TEs(_.*)?|combined_(peaks|clusters|TSS)")

# The gene lists of a GO analysis of the unique DEGs (R_GO_analysis.R).
_OWN_GENE_LISTS = re.compile(r"(UP|DOWN)_in_")


def name_problem(name):
    """Why `name` can't be a field of the output file names, which '__'
    separates (Heatmap__{matrix}__{env}__{analysis_name}__...), or None."""
    bad = sorted(set(re.findall(UNSAFE_NAME_CHARS, name)))
    if bad:
        return (f"contains unsafe characters ({', '.join(map(repr, bad))}); it becomes part of "
                "file names, so use letters, digits, '.', '-' and '_'")
    if "__" in name or name.startswith("_") or name.endswith("_"):
        return ("must not contain '__' or start/end with '_' ('__' separates the fields of "
                "output file names)")
    return "must not start with '-'" if name.startswith("-") else None


def go_name_problem(name):
    """Why `name` can't be the genus or species of a GO analysis, or None: they
    make the name of the GO database's R package, org.<G><species>.eg.db."""
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9.]*", name):
        return None
    return ("must be letters, digits and '.' only, starting with a letter: it is part of the "
            "name of the GO database, an R package")


def label_problem(label, gene_list=False):
    """name_problem for a target file's label, which can't be the name of one
    of the pipeline's own targets either: its files would be taken instead.
    Nor can a gene list's (rnaseq_target_file_label) start as the names of the
    GO files of each sample's unique DEGs do."""
    if _OWN_TARGETS.fullmatch(label):
        return "is the name of one of EPICC's own targets; choose another"
    if gene_list and _OWN_GENE_LISTS.match(label):
        return "starts with UP_in_ or DOWN_in_, as EPICC names the GO files of its own DEGs; choose another"
    return name_problem(label)


def label_from(name):
    """`name` with whatever a label can't hold turned into '_'."""
    return re.sub(f"({UNSAFE_NAME_CHARS}|_)+", "_", name).lstrip("_-").rstrip("_") or "target"


# --- values checked at the start ---------------------------------------------
# Dotted paths, `*` standing for any key. The options that are not here have a
# reader of their own, which checks them.

# On or off. (The others: motif_switches, upset_settings, node_tmpdir,
# force_bam_realign_switch, the release pins, sample_registry.hash_setting.)
SWITCHES = tuple(
    "full_analysis te_analysis GO trimmed_fastqs keep_trimmed_fastqs keep_final_bams "
    "keep_merged_bams keep_shifted_bams keep_cx_reports keep_dmc_intermediates "
    "keep_dmc_inputs chip_fingerprint_plots custom_script_dmrs dmc_methylation.pileup.combine_mods "
    "nextflex_v3_deduplication shortstack_dn_mirna plot_allreps stranded_heatmaps "
    "browser_TE_file fixed_mc_scales".split())

# Names, and folders, that end up in file names, and the genomes to pick.
LABELS = tuple(f"{kind}_target_file_label" for kind in ("rnaseq", "motif", "srna", "heatmap", "browser"))
GENOME_NAMES = ("only_genome", "motif_ref_genome")
FOLDERS = ("output_dir", "genome_dir")

# One of a few words, or one of the names under another option.
CHOICES = {
    "sra_source": ("auto", "ena", "sra"),
    "keep_intermediates": ("none", "standard", "custom", "all"),
    "chip_aligner": ("bowtie2", "chromap"), "atac_aligner": ("bowtie2", "chromap"),
    "chip_mapping_strategy": "bt2_mapping_strategy", "atac_mapping_strategy": "bt2_mapping_strategy",
    "cut_callpeaks.broad_caller": ("epic2", "seacr", "macs2"),
    "cut_callpeaks.narrow_caller": ("seacr", "macs2"),
    "cut_callpeaks.seacr_norm": ("norm", "non"),
    "cut_callpeaks.seacr_threshold": ("stringent", "relaxed"),
    "atac_callpeaks.peaktype": ("narrow", "broad"),
    "dmr_caller": ("metilene", "dmrcaller"),
    "rna_tracks.*.strandedness": ("reverse", "forward", "unstranded"),
    "rna_tracks.*.multimap": ("multiple", "unique"),
    "heatmaps_scales": ("type", "sample", "default", "shared"),
    "heatmaps_sort_options": ("mean", "median", "no"),
    "profiles_scale": ("mean", "median"),
    "browser_scales": ("sample", "type"),
}

# A number: whether it is a whole one, its bounds (min and max belong to the
# range, above and below don't), and a word taken in its place.
_FROM_0, _FROM_1 = {"whole": True, "min": 0}, {"whole": True, "min": 1}
_SHARE, _PERCENT = {"min": 0, "max": 1}, {"above": 0, "max": 100}
NUMBERS = {
    "genomes.*.genomesize": _FROM_1,
    "quality_threshold.*": _FROM_0, "min_read_length.*": _FROM_0, "trim_front.*": _FROM_0,
    "fingerprint_samples": {**_FROM_1, "word": "auto"},
    "chip_tracks.binsize": {**_FROM_1, "max": 1000000},
    "atac_tracks.binsize": {**_FROM_1, "max": 1000000},
    "pca_bs": _FROM_1, "pca_step": _FROM_0,
    "dmr_thresholds.min_diff": {**_SHARE, "word": "auto"}, "dmr_thresholds.min_diff.*": _SHARE,
    "dmr_thresholds.sigma_n": {"above": 0},
    "dmr_thresholds.min_cytosines": _FROM_1,
    "dmr_thresholds.q_value": {"above": 0, "below": 1},
    "dmr_thresholds.min_size": _FROM_0,
    "dmr_thresholds.bin_size": _FROM_1,
    "dmr_thresholds.min_gap": _FROM_0,
    "dmr_thresholds.min_reads": _FROM_0,
    "dmr_thresholds.maxdist": _FROM_1,
    "dmr_thresholds.valley": _SHARE, "dmr_thresholds.valley.*": _SHARE,
    "dmr_thresholds.maxseg": {"whole": True, "min": -1},
    "dmr_thresholds.maxseg.*": {"whole": True, "min": -1},
    "infernal_threshold": {"above": 0, "word": "ga"},
    "heatmaps.*.bs": _FROM_1, "heatmaps.*.bs_mc": _FROM_1,
    "heatmaps.*.before": _FROM_0, "heatmaps.*.after": _FROM_0,
    "heat_mcg": _PERCENT, "heat_mchg": _PERCENT, "heat_mchh": _PERCENT,
    "chromosome_bs": _FROM_1,
    "fixed_mcg": _PERCENT, "fixed_mchg": _PERCENT, "fixed_mchh": _PERCENT,
}

# The options of one shipped value that also take a list, or lines under them.
_ALSO_LISTS = ("heatmap_target_file", "plot_order.samples", "plot_order.marks")


def _places(node, path, _at=()):
    """(block, key, full path) of every value `node` has at a dotted path."""
    key, _, below = path.partition(".")
    for k in list(node) if key == ANY else [key] if key in node else []:
        at = (*_at, str(k))
        if not below:
            yield node, k, ".".join(at)
        elif isinstance(node[k], dict):
            yield from _places(node[k], below, at)


def _number(value, spec):
    """`value` as a number that `spec` allows, its word, or None. Text is read
    too: `--config` hands numbers over as text, and YAML reads 1e-5 as one."""
    text = str(value).strip()
    if text.lower() == spec.get("word"):
        return text.lower()
    try:
        number = float(text)
    except ValueError:
        return None
    whole = number.is_integer()
    if (isinstance(value, bool) or not math.isfinite(number) or (spec.get("whole") and not whole)
            or number < spec.get("min", number) or number > spec.get("max", number)
            or number <= spec.get("above", -math.inf) or number >= spec.get("below", math.inf)):
        return None
    if isinstance(value, float) and not spec.get("whole"):
        return value
    return int(number) if whole else number


def _number_wanted(spec):
    """What `spec` allows, in words."""
    text = "a whole number" if spec.get("whole") else "a number"
    if "above" in spec:
        text += f" above {spec['above']}"
        text += f", up to {spec['max']}" if "max" in spec else f" and below {spec['below']}" if "below" in spec else ""
    elif "max" in spec:
        text += f" from {spec['min']} to {spec['max']}"
    else:
        text += f" of {spec['min']} or more"
    return text + (f", or {spec['word']}" if "word" in spec else "")


def _single_values(shipped, _at=()):
    """The full paths of the shipped options that hold one value."""
    for key, value in shipped.items():
        if isinstance(value, dict):
            if key != "genomes":
                yield from _single_values(value, (*_at, key))
        elif value is not None and not isinstance(value, list):
            yield ".".join((*_at, key))


def value_errors(config, shipped):
    """What is wrong with the names and folders that end up in file names, with
    the values of SWITCHES, CHOICES and NUMBERS, and with a list where an option
    takes one value: one message per option, [] when all is well. Puts each
    value back in `config` as the workflow reads it: `--config GO=false` reaches
    it as the text "false", which Python takes as true."""
    errors, listed = [], set()
    others = [f"genomes.{ANY}.{k}" for k in KNOWN_OPTIONS["genomes"][ANY] if k != "conversion_control_chroms"]
    others += [f"{k}.{ANY}" for k in KNOWN_OPTIONS if KNOWN_OPTIONS[k] is _TRIMMED]
    others += ["sample_file", "repo_folder", "only_genome"]
    for path in dict.fromkeys((*_single_values(shipped), *others)):
        for block, key, at in _places(config, path):
            if isinstance(block[key], (list, dict)) and at not in _ALSO_LISTS and at not in listed:
                listed.add(at)
                errors.append(f"{at} must be one value, got {block[key]!r}")

    regions = config.get("heatmap_target_file")
    if isinstance(regions, dict) or (isinstance(regions, list)
                                     and not (regions and all(isinstance(f, str) for f in regions))):
        errors.append(f"heatmap_target_file must be a BED file or a list of BED files, got {regions!r}")

    def given(path):
        return [(block, key, at) for block, key, at in _places(config, path)
                if block[key] is not None and at not in listed]

    for path in ("analysis_name", *LABELS, *GENOME_NAMES):
        for block, key, at in given(path):
            if not isinstance(block[key], str):
                errors.append(f"{at} is a name, but {block[key]!r} was read from it: YAML takes some names as "
                              "numbers or dates; put it in quotes in the options file")
                continue
            if path in GENOME_NAMES:
                continue
            problem = (label_problem(block[key], path == "rnaseq_target_file_label") if path in LABELS
                       else name_problem(block[key]))
            if problem:
                errors.append(f"{at} {block[key]!r} {problem}")
    for path in FOLDERS:
        for block, key, at in given(path):
            block[key] = str(block[key])
            bad = sorted(set(re.findall(_UNSAFE_PATH_CHARS, block[key])))
            if bad:
                errors.append(f"{at} {block[key]!r} contains {', '.join(map(repr, bad))}, which EPICC's "
                              "commands can't take; choose a folder without")
            elif _OPTION_LIKE_PATH.match(block[key]):
                errors.append(f"{at} {block[key]!r} starts with '-' or holds '=' before its first '/', which "
                              "EPICC's commands take for an option or a setting; give the folder's full path, "
                              "or choose another name")
    for path in SWITCHES:
        for block, key, at in given(path):
            try:
                block[key] = _flag({at: block[key]}, at, False)
            except ValueError as e:
                errors.append(str(e))
    for path, allowed in CHOICES.items():
        if isinstance(allowed, str):
            allowed = tuple(config.get(allowed) or ())
        for block, key, at in given(path):
            # an unquoted no is a boolean in YAML
            value = "no" if block[key] is False and "no" in allowed else block[key]
            if value in allowed:
                block[key] = value
            else:
                errors.append(f"{at} must be one of {', '.join(map(str, allowed))}, got {value!r}")
    for path, spec in NUMBERS.items():
        for block, key, at in given(path):
            if isinstance(block[key], dict) and f"{path}.*" in NUMBERS:   # one value per context, below
                continue
            number = _number(block[key], spec)
            if number is None:
                errors.append(f"{at} must be {_number_wanted(spec)}, got {block[key]!r}")
            else:
                block[key] = number
    for path in (f"adapter1.{ANY}", f"adapter2.{ANY}"):
        for block, key, at in given(path):
            if not str(block[key]).strip():
                errors.append(f"{at} is empty, which would leave the adapters in the reads; give the adapter's "
                              "sequence or \"auto\", or delete the line for EPICC's default")
    contexts = config.get("methylation_contexts")
    if contexts is not None and (not isinstance(contexts, list) or not contexts
                                 or any(c not in ("CG", "CHG", "CHH") for c in contexts)):
        errors.append(f"methylation_contexts must be a list of CG, CHG and CHH, or of some of them, got {contexts!r}")
    return errors or _window_errors(config)


def _window_errors(config):
    """computeMatrix takes windows that hold a whole number of bins, a body
    for scaled regions only, and a window on one side at least of a TSS or
    TES."""
    errors = []
    for kind, matrix in (config.get("heatmaps") or {}).items():
        middle = str("" if matrix.get("middle") is None else matrix["middle"]).strip()
        body = re.fullmatch(r"(?:-m|--regionBodyLength)[\s=]+([1-9]\d*)(?:\s+--unscaled[35]prime[\s=]+\d+)*", middle)
        if middle and (kind != "regions" or not body):
            errors.append(f"heatmaps.{kind}.middle must be "
                          + ('"-m <bp>", the length the regions are scaled to' if kind == "regions" else "empty")
                          + f", got {middle!r}")
        windows = {"before": matrix.get("before"), "middle": int(body.group(1)) if body else None,
                   "after": matrix.get("after")}
        for name, length in windows.items():
            for size in ("bs", "bs_mc"):
                if length is not None and matrix.get(size) and length % matrix[size]:
                    errors.append(f"heatmaps.{kind}.{name} must be a multiple of heatmaps.{kind}.{size} "
                                  f"({matrix[size]}), got {length}")
        if kind != "regions" and windows["before"] == windows["after"] == 0:
            errors.append(f"heatmaps.{kind}.before and heatmaps.{kind}.after can't both be 0")
    return errors


def force_bam_realign_switch(config):
    """force_bam_realign as a boolean (a quoted "false" from --config is off).
    Raises ValueError on a value that is no switch."""
    return _flag(config, "force_bam_realign", False)


UPSET_MAX_INTERSECTIONS = 500


def upset_settings(config):
    """upset_allreps (peaks, TSS), srna_upset_allreps, srna_upset_require_all_reps
    and upset_n_intersections, checked.
    Raises ValueError on a bad value.
    """
    n = config.get("upset_n_intersections", 30)
    if n is None:
        n = 30
    if (isinstance(n, bool) or not str(n).strip().isdigit()
            or not 1 <= int(n) <= UPSET_MAX_INTERSECTIONS):
        raise ValueError(f"upset_n_intersections must be an integer from 1 to "
                         f"{UPSET_MAX_INTERSECTIONS}; got {n!r}")
    return {
        "allreps": _flag(config, "upset_allreps", False),
        "srna_allreps": _flag(config, "srna_upset_allreps", True),
        "srna_require_all_reps": _flag(config, "srna_upset_require_all_reps", False),
        "n_intersections": int(n),
    }


def motif_switches(config):
    """(motifs, motifs_allreps) as booleans, read as the UpSet switches are
    (_flag: 'false', 'no', 'off', '0' are false), and the startup warnings.

    motifs_allreps adds per-replicate motifs to motifs, so with motifs off it
    is ignored, with a warning. Raises ValueError on a value that is no switch.
    """
    motifs = _flag(config, "motifs", True)
    allreps = _flag(config, "motifs_allreps", False)
    warnings = []
    if allreps and not motifs:
        warnings.append("motifs_allreps is ignored: it adds per-replicate motifs to "
                        "motifs, which is off.")
    return motifs, motifs and allreps, warnings


def node_tmpdir(config):
    """use_node_tmpdir as a boolean, read as the other switches are (_flag:
    'false', 'no', 'off', '0' are false, so a quoted "false" does not turn it
    on). Raises ValueError on a value that is no switch."""
    return _flag(config, "use_node_tmpdir", False)


def nextflex_dedup(config):
    """Whether NEXTflex deduplication runs, and a warning when it is set but
    skipped: (on, warnings).

    It runs on reads EPICC trimmed itself. With trimmed_fastqs the reads go
    straight to structural-RNA depletion and ShortStack, as given: their
    random ends may already be cut, and no length filter is applied to them.
    """
    asked = bool(config.get("nextflex_v3_deduplication"))
    if asked and config.get("trimmed_fastqs"):
        return False, ["nextflex_v3_deduplication is ignored with trimmed_fastqs: "
                       "trimmed reads go straight to mapping, as given."]
    return asked, []


def _whole(value, name, smallest=1):
    """A whole number from the options file: an integer, or its digits as a
    string (quoted in the YAML, or from --config); never a boolean or a
    float. At least `smallest`."""
    text = str(value).strip()
    if isinstance(value, bool) or not (text.isascii() and text.isdigit()) or int(text) < smallest:
        kind = "positive" if smallest == 1 else "non-negative"
        raise ValueError(f"{name} must be a {kind} whole number, got {value!r}")
    return int(text)


def _sizes_text(sizes):
    return ", ".join(map(str, sizes)) + (" nt is" if len(sizes) == 1 else " nt are")


def srna_size_settings(config, min_read_length):
    """The sRNA track sizes and the heatmap sizes among them, checked:
    (tracks, heatmaps), lists of ints.

    One bigwig track is made per read size from srna_min_size to
    srna_max_size (also the size-stats zoom), and srna_heatmap_sizes picks
    which of them the heatmaps and browsers draw. A heatmap column is drawn
    from its size's track, so each heatmap size lies within that range, and
    is listed once (each is one column). No read is shorter than the sRNA
    min_read_length (fastp, and the NEXTflex deduplication on the insert), so
    srna_min_size is at least that; with trimmed_fastqs no length filter runs
    and any size from 1 is allowed, as with a min read length of 0 (fastp's
    filter off). min_read_length is the sRNA samples' setting, as
    trimming_setting resolves it (sample_sheet.py).

    Sizes may be quoted ("21") and srna_heatmap_sizes a single size (22); the
    Snakefile writes the returned ints back into the config, which the rules
    read. Raises ValueError, naming the settings to change.
    """
    lo = _whole(config.get("srna_min_size"), "srna_min_size")
    hi = _whole(config.get("srna_max_size"), "srna_max_size")
    if hi < lo:
        raise ValueError(f"srna_max_size ({hi}) is below srna_min_size ({lo})")
    if not config.get("trimmed_fastqs"):
        floor = max(1, _whole(min_read_length, "min_read_length.sRNA", smallest=0))
        if lo < floor:
            raise ValueError(
                f"srna_min_size ({lo}) is below the sRNA min_read_length ({floor}): no "
                f"read is shorter, so its tracks would be empty. Set srna_min_size to "
                f"{floor} or more.")
    heatmaps = config.get("srna_heatmap_sizes")
    if heatmaps is None:
        heatmaps = []
    elif not isinstance(heatmaps, (list, tuple)):
        heatmaps = [heatmaps]
    heatmaps = [_whole(n, "srna_heatmap_sizes") for n in heatmaps]
    twice = sorted({n for n in heatmaps if heatmaps.count(n) > 1})
    if twice:
        raise ValueError(
            f"srna_heatmap_sizes: {_sizes_text(twice)} listed twice; each size is one "
            "heatmap column, so list it once.")
    outside = sorted({n for n in heatmaps if not lo <= n <= hi})
    if outside:
        raise ValueError(
            f"srna_heatmap_sizes: {_sizes_text(outside)} outside the track sizes "
            f"srna_min_size..srna_max_size ({lo}..{hi}): a heatmap size needs its "
            "bigwig track. Widen srna_min_size/srna_max_size, or drop the size from "
            "srna_heatmap_sizes.")
    return list(range(lo, hi + 1)), heatmaps


# Conversion-control chromosomes of a genome without the key: the plastid
# names plant references use. A genome that has none of them gets NA.
CONVERSION_CONTROL_DEFAULT = ("Pt", "ChrC", "chrC")

# How the mC stats files name their False_positive_rate, by Assay: bisulfite
# leaves an unmethylated C unconverted, EM-seq's enzymes leave it undeaminated,
# and a direct call (dmC) reads it as methylated.
FALSE_POSITIVE_METHODS = {
    "WGBS": "bisulfite non-conversion rate from",
    "WGBS_nd": "bisulfite non-conversion rate from",
    "PBAT": "bisulfite non-conversion rate from",
    "EMseq": "enzymatic non-conversion rate from",
}
FALSE_POSITIVE_DIRECT = "estimated from"


def false_positive_method(assay):
    """The words before the chromosome names in the False_positive_source
    column of an mC stats file, for an Assay."""
    return FALSE_POSITIVE_METHODS.get(assay, FALSE_POSITIVE_DIRECT)


def conversion_controls(config, genomes=None):
    """genomes.<G>.conversion_control_chroms, checked: {genome: (names, set)},
    names a tuple of strings in the given order and set whether the genome's
    entry gives the key. Only the genomes in `genomes` (the genomes of the
    sheet's mC rows) are checked and returned, every configured one when it
    is None: an entry for a genome no mC sample uses, such as one left in the
    shipped options file, never stops a run.

    The chromosomes whose cytosines are taken as unmethylated (a plastid, a
    lambda or pUC spike-in): their methylated calls are the mC stats files'
    False_positive_rate. Absent or null: CONVERSION_CONTROL_DEFAULT. A
    single name may be given as a string; [] means none. Names are matched
    exactly against the CX report's first column, so each must be a
    non-empty chromosome name without whitespace (a FASTA name ends at the
    first space) or quote (the names go into the combined mC table, which R
    reads with read.delim). An unquoted number (1) is read as its digits.
    Raises ValueError naming the genome.
    """
    out = {}
    for genome, gcfg in (config.get("genomes") or {}).items():
        if genomes is not None and genome not in genomes:
            continue
        gcfg = gcfg if isinstance(gcfg, dict) else {}
        value = gcfg.get("conversion_control_chroms")
        if value is None:
            out[genome] = (CONVERSION_CONTROL_DEFAULT, False)
            continue
        key = f"genomes.{genome}.conversion_control_chroms"
        items = list(value) if isinstance(value, (list, tuple)) else [value]
        names = []
        for item in items:
            if isinstance(item, bool) or not isinstance(item, (str, int)):
                raise ValueError(f"{key}: {item!r} is not a chromosome name; give a list "
                                 f"of names, such as [ChrC, Lambda], or [] for none")
            name = str(item)
            if not name.strip() or any(c.isspace() for c in name):
                raise ValueError(f"{key}: {name!r} is not a chromosome name (empty or "
                                 f"holding whitespace; a FASTA name ends at the first space). "
                                 f"Give a list of names, such as [ChrC, Lambda], or [] for none")
            if '"' in name or "'" in name:
                # The names reach the combined mC table (False_positive_source),
                # which R reads with read.delim, whose quote characters they are.
                raise ValueError(f"{key}: {name!r} holds a quote, which the mapping-stats "
                                 f"tables cannot carry; rename that sequence in the FASTA")
            if name not in names:
                names.append(name)
        out[genome] = (tuple(names), True)
    return out
