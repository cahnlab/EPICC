"""Unknown options, sample-sheet columns and profile rules stop the run.

KNOWN_OPTIONS (config_validation.py) lists every option. Checked here: it is
in step with the options file, with what the code reads, with the flags of
epicc and with plot_theme.R; the test options files hold no unknown key; and
each message names every unknown name and where it was given.
"""

import copy
import importlib.util
import os
import re
import subprocess
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from config_validation import (  # noqa: E402
    ANY,
    CHOICES,
    KNOWN_OPTIONS,
    NUMBERS,
    PLOT_THEMES,
    SWITCHES,
    THEME_KEYS,
    bare_blocks,
    config_entries,
    fill_empty,
    run_options,
    option_errors,
    plot_theme_spec,
    unknown_options,
    unknown_options_error,
    value_errors,
)
from sample_sheet import SHEET_COLNAMES, read_sample_sheet  # noqa: E402

OPTIONS = REPO / "config" / "epicc-options.yaml"
WORKFLOW = [REPO / "workflow" / "Snakefile", *sorted((REPO / "workflow" / "rules").glob("*.smk")),
            *sorted((REPO / "workflow" / "scripts").glob("*.py"))]


def _load_epicc():
    loader = SourceFileLoader("epicc_known_options", str(REPO / "epicc"))
    mod = importlib.util.module_from_spec(importlib.util.spec_from_loader(loader.name, loader))
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def names(node):
    """Every key of KNOWN_OPTIONS, at any depth."""
    for key, below in node.items():
        yield key
        if isinstance(below, dict):
            yield from names(below)


def nested(path, value=1):
    """{"a": {"b": value}} for ("a", "b")."""
    for key in reversed(path):
        value = {key: value}
    return value


@pytest.fixture(scope="module")
def shipped():
    return yaml.safe_load(OPTIONS.read_text())


# --- KNOWN_OPTIONS is in step -------------------------------------------------

def test_the_options_file_holds_no_unknown_option(shipped):
    assert unknown_options(shipped) == []


def test_the_options_shown_commented_out_are_known():
    """`#output_dir: "results"`, `    #te_file: ...`: a key right after the #.
    A line with nothing after the colon opens an example genome."""
    shown = set(re.findall(r"^\s*#(\w+): +[^#\s]", OPTIONS.read_text(), re.M))
    assert {"output_dir", "genome_dir", "chromap_extra_flags"} <= shown
    assert not shown - set(names(KNOWN_OPTIONS))


def test_every_known_option_is_in_the_options_file_or_documented_elsewhere(shipped):
    """An option nobody can find is as good as none."""
    text = OPTIONS.read_text()
    unseen = {k for k in names(KNOWN_OPTIONS) if k != ANY and not re.search(rf"\b{k}\b", text)}
    # the theme's keys are listed in plot_theme.R; epicc's flags write the others
    # (--te-file, --*-plot-range)
    assert unseen - set(THEME_KEYS) <= {"alt_te_file", "plot_ranges", "heatmap", "profile", "browser"}


READ = re.compile(r"""\bconfig((?:\[[^\[\]]+\]|\.get\([^(),]+(?=[,)])\)?)+)""")


def options_read(text):
    """The paths of the options a file reads: config["a"]["b"], .get("a"),
    {config[a][b]}. A key held in a variable stands for any name."""
    for m in READ.finditer(text):
        in_shell = text[m.start() - 1] == "{"
        path = []
        for part in re.findall(r"\[([^\[\]]+)\]|\.get\(([^(),]+)", m.group(1)):
            key = (part[0] or part[1]).strip()
            literal = re.fullmatch(r"""(['"])(.*)\1""", key)
            path.append(literal.group(2) if literal else key if in_shell else None)
        if path[0] is not None and re.fullmatch(r"\w+", path[0]):
            yield path


def is_known(path):
    node = KNOWN_OPTIONS
    for key in path:
        if not isinstance(node, dict):
            return True   # below an option: a list's or a string's own business
        if key is None:
            return True
        if key not in node and ANY not in node:
            return False
        node = node[key] if key in node else node[ANY]
    return True


def test_the_code_reads_only_known_options():
    read, unknown = set(), []
    for f in WORKFLOW:
        for path in options_read(f.read_text()):
            read.add(path[0])
            if not is_known(path):
                unknown.append((f.name, path))
    assert len(read) > 60, "the pattern finds the reads"
    assert not unknown


def test_every_known_option_is_read_by_the_code():
    """An option nothing reads would be taken in silence."""
    code = "\n".join(f.read_text() for f in WORKFLOW)
    start = code.index("KNOWN_OPTIONS = {")
    code = code[:start] + code[code.index("\n}\n", start):]
    code += (REPO / "epicc").read_text()
    code += "\n".join(f.read_text() for f in (REPO / "workflow" / "scripts").glob("*.R"))
    unread = [k for k in names(KNOWN_OPTIONS) if k != ANY and not re.search(rf"\b{re.escape(k)}\b", code)]
    assert not unread


def test_the_flags_of_epicc_set_known_options():
    """Each option a flag writes, through --config or the merged options file."""
    source = (REPO / "epicc").read_text()
    top = source[source.index("def _collect_config_overrides("):source.index("def _collect_nested_overrides(")]
    flags = set(re.findall(r"""ov\.append\(f?["'](\w+)=""", top))
    assert {"output_dir", "GO", "sample_registration"} <= flags
    assert not flags - set(KNOWN_OPTIONS)
    argv = ["output", "--plot-type", "heatmap", "--input-file", "a.bed", "--ref-genome", "G",
            "--dmr-min-diff", "CG=0.4", "--dmr-min-cytosines", "5", "--dmr-q-value", "0.01",
            "--deg-test", "treat", "--deg-fdr", "0.05", "--deg-min-log2fc", "1", "--srna-deg-test", "exact",
            "--srna-deg-fdr", "0.05", "--srna-deg-min-log2fc", "1", "--srna-deg-normalization", "mapped_reads",
            "--chip-callpeaks-params", "x",
            "--cut-broad-caller", "seacr", "--cut-narrow-caller", "macs2", "--heatmap-colors", "H3K9me2=Reds",
            "--browser-colors", "H3K9me2=red", "--browser-colors", "genes=red:blue", "--no-heatmap-profile",
            "--no-jaspar-pin-release", "--no-rfam-pin-release", "--force-bam-realign",
            "--plot-group-by", "sample", "--sample-order", "sheet", "--mark-order", "sheet",
            "--heatmap-plot-range", "mCG=0:80", "--profile-plot-range", "mCG=0:80"]
    args = epicc.build_parser().parse_args(argv)
    paths = [p.split(".") if isinstance(p, str) else p for p, _ in epicc._collect_nested_overrides(args)]
    assert len(paths) > 20
    for path in paths:
        assert unknown_options(nested(path)) == [], path


def test_theme_keys_are_those_of_the_r_themes():
    text = (REPO / "workflow" / "scripts" / "plot_theme.R").read_text()
    default = text[text.index(".epicc_default_theme <-"):text.index("EPICC_THEMES <-")]
    assert set(re.findall(r"^  (\w+) = ", default, re.M)) == set(THEME_KEYS)
    themes = text[text.index("EPICC_THEMES <-"):text.index(".EPICC_OPEN_MAPS")]
    assert set(re.findall(r"^  (\w+) = (?:\.epicc_default_theme|modifyList)", themes, re.M)) == set(PLOT_THEMES)


@pytest.mark.parametrize("path", sorted((REPO / "tests" / "integration" / "data").glob("*.yaml")),
                         ids=lambda p: p.name)
def test_the_test_options_hold_no_unknown_option(path):
    assert unknown_options(yaml.safe_load(path.read_text())) == []


# --- what is named, and how ---------------------------------------------------

def test_names_are_full_paths_in_the_file_s_order():
    assert unknown_options({
        "motif": True, "analysis_name": "x",
        "genomes": {"ColCEN": {"te_fil": "a.bed", "gff_file": "a.gff"}},
        "bt2_mapping_strategy": {"mine": {"map_pe": "x", "filter": "-q 10"}},
        "dmr_thresholds": {"min_diff": {"CG": 0.4, "CAG": 0.2}},
        "resources": {"rule_a": {"threads": 1}},
    }) == ["motif", "genomes.ColCEN.te_fil", "bt2_mapping_strategy.mine.filter",
           "dmr_thresholds.min_diff.CAG", "resources"]


def test_names_the_user_chooses_are_free():
    assert unknown_options({
        "genomes": {"my.genome": {"fasta_file": "a.fa"}}, "bt2_mapping_strategy": {"mine": {"min_mapq": 0}},
        "browser_colors": {"H3.3": "red", "default": "tab10", "H3K9me2": {"line": "red"}},
        "plot_theme_overrides": {"heatmap_colors": {"H3K9me2": "Reds"}},
        "plot_order": {"samples": {"tissue": ["leaf", "root"]}},
    }) == []


def test_an_option_joined_by_dots_says_so():
    hint = " (one key per line, nested, not joined by dots)"
    assert unknown_options({"heatmaps.tss.before": 3000, "a.b": 1, "mC_mapping": {"WGBS.map_pe": "x"}}) == [
        "heatmaps.tss.before" + hint, "a.b", "mC_mapping.WGBS.map_pe" + hint]


def test_messages():
    assert unknown_options_error(["a"], "in /x/o.yaml") == (
        "Unknown option given in /x/o.yaml: a. Remove it and start a new run.")
    assert unknown_options_error(["a", "b.c"], "on the command line") == (
        "Unknown options given on the command line: a, b.c. Remove them and start a new run.")


def test_config_entries_are_read_as_yaml():
    assert config_entries(["a=1", "b={c: x}", "d=k=v", "e=[1", "f="]) == {
        "a": 1, "b": {"c": "x"}, "d": "k=v", "e": "[1", "f": None}


# --- blocks without their lines, options left empty ---------------------------

def test_a_block_without_its_lines_is_named(shipped):
    config = {
        "dmr_thresholds": [1], "adapter1": "AGAT", "rna_tracks": {"RNAseq": "forward"}, "heatmaps": 3,
        "genomes": {"mine": None, "text": "a.fa", "ColCEN": None}, "bt2_mapping_strategy": {"own": None},
        "analysis_name": "x",
    }
    assert bare_blocks(config, shipped) == [
        "dmr_thresholds", "adapter1", "rna_tracks.RNAseq", "heatmaps", "genomes.mine", "genomes.text",
        "bt2_mapping_strategy.own"]


def test_what_may_stand_in_place_of_a_block(shipped):
    """One value for the three contexts, a colour or a palette for a browser
    key, and nothing, which is the shipped value."""
    assert bare_blocks({
        "dmr_thresholds": {"min_diff": "auto", "valley": 0.5, "maxseg": None},
        "browser_colors": {"H3K9me2": "red", "default": ["red", "blue"]},
        "deg_options": None, "genomes": None}, shipped) == []
    assert bare_blocks(shipped, shipped) == []


def test_messages_name_each_kind_of_error(shipped):
    assert option_errors({"motif": 1, "heatmaps": 3}, "in o.yaml", shipped) == [
        "Unknown option given in o.yaml: motif. Remove it and start a new run.",
        "Option without `option: value` lines in o.yaml: heatmaps. Add the lines or remove it, "
        "and start a new run."]
    assert option_errors({"heatmaps": 3, "adapter1": 2}, "in o.yaml", shipped, unknown=["--x"]) == [
        "Unknown option given in o.yaml: --x. Remove it and start a new run.",
        "Options without `option: value` lines in o.yaml: heatmaps, adapter1. Add the lines or remove them, "
        "and start a new run."]
    assert option_errors({"GO": True}, "in o.yaml", shipped) == []


def test_an_empty_option_takes_its_shipped_value(shipped):
    every = {key: None for key in shipped}
    fill_empty(every, shipped)
    assert every == shipped
    config = {"dmr_thresholds": {"min_diff": {"CG": None, "CHG": 0.4}, "q_value": None}, "GO": True,
              "genomes": {"ColCEN": {"gaf_file": None, "te_file": "a.bed"}, "mine": {"te_file": None}}}
    fill_empty(config, shipped)
    assert config == {
        "dmr_thresholds": {"min_diff": {"CG": shipped["dmr_thresholds"]["min_diff"]["CG"], "CHG": 0.4},
                           "q_value": shipped["dmr_thresholds"]["q_value"]},
        "GO": True,
        # a genome's empty file is one it doesn't have
        "genomes": {"ColCEN": {"te_file": "a.bed"}, "mine": {}}}
    # a copy: a later change of one doesn't reach the other
    every["dmr_thresholds"]["q_value"] = 1
    assert shipped["dmr_thresholds"]["q_value"] != 1


def test_a_genome_setting_left_empty_or_auto_is_not_given(shipped):
    """Neither reaches the rules, which would put it in a command."""
    settings = ("gtf_file", "genomesize", "star_index", "structural_rna_fafile", "ncbi_taxid", "te_file",
                "jaspar_db", "conversion_control_chroms")
    config = {"genomes": {"a": dict.fromkeys(settings), "b": dict.fromkeys(settings, "<auto>"), "ColCEN": None,
                          "c": {"conversion_control_chroms": [], "genomesize": 0, "fasta_file": "c.fa"}}}
    fill_empty(config, shipped)
    assert config["genomes"] == {
        "a": {}, "b": {}, "ColCEN": shipped["genomes"]["ColCEN"],
        "c": {"conversion_control_chroms": [], "genomesize": 0, "fasta_file": "c.fa"}}
    for given in ({"genomes": None}, {}):
        fill_empty(given, shipped)
        assert given.get("genomes", shipped["genomes"]) == shipped["genomes"]


def test_the_options_of_a_run(shipped):
    """The user's file over the shipped one, block by block."""
    before = copy.deepcopy(shipped)
    config = run_options({"analysis_name": "mine", "dmr_thresholds": {"q_value": 0.05, "min_size": None},
                          "plot_heatmaps": [], "genomes": {"G": {"fasta_file": "g.fa"}, "ColCEN": {"te_file": None}}},
                         shipped)
    assert config["analysis_name"] == "mine" and config["plot_heatmaps"] == []
    assert config["dmr_thresholds"] == {**shipped["dmr_thresholds"], "q_value": 0.05}
    assert config["genomes"]["G"] == {"fasta_file": "g.fa"}
    assert config["genomes"]["ColCEN"] == {k: v for k, v in shipped["genomes"]["ColCEN"].items() if k != "te_file"}
    assert set(config) == set(shipped) and shipped == before
    assert run_options({}, shipped) == shipped


# --- epicc --------------------------------------------------------------------

def run_epicc(*argv, cwd=None):
    return subprocess.run([sys.executable, str(REPO / "epicc"), *argv], capture_output=True, text=True,
                          cwd=cwd or REPO, timeout=120)


BASES = {
    "run": ["run", "--samples", "s.tsv", "--cores", "1"],
    "validate": ["validate", "--samples", "s.tsv"],
    "output": ["output", "--plot-type", "heatmap", "--input-file", "a.bed", "--ref-genome", "G"],
    "register": ["register", "--samples", "s.tsv"],
}


@pytest.mark.parametrize("command", BASES)
def test_every_unknown_option_is_named_with_its_place(tmp_path, command):
    """All of them in one go, the options file by the path the user gave."""
    options = tmp_path / "my-options.yaml"
    options.write_text("analysis_name: x\nmotif: true\ngenomes:\n  G:\n    te_fil: a.bed\n")
    extra = [] if command == "register" else ["--", "--config", "plot_scales=type", "analysis_name=y"]
    proc = run_epicc(*BASES[command], "--options", "my-options.yaml", "--samplez", "x", "--fast", *extra,
                     cwd=tmp_path)
    assert proc.returncode == 1
    typed = "--samplez, --fast" + (", plot_scales" if extra else "")
    assert proc.stderr.splitlines() == [
        f"Unknown options given in {options}: motif, genomes.G.te_fil. Remove them and start a new run.",
        f"Unknown options given on the command line: {typed}. Remove them and start a new run."]


def test_a_flag_with_its_value_is_named_without_it():
    proc = run_epicc("run", "--samplez=x.tsv")
    assert proc.stderr == "Unknown option given on the command line: --samplez. Remove it and start a new run.\n"


def test_the_short_form_of_config_is_read(tmp_path):
    """`-C`, snakemake's short form of --config, after `--`."""
    for typed in (["-C", "motif=1"], ["-Cmotif=1"]):
        proc = run_epicc("run", "--samples", "s.tsv", "--", *typed)
        assert proc.returncode == 1
        assert proc.stderr == "Unknown option given on the command line: motif. Remove it and start a new run.\n"


@pytest.mark.parametrize("argv", [
    ["init-profile", "slurm", "mysite"], ["clean", "--tmp", "--output-dir", "out"], ["perf", "out"]])
def test_commands_that_need_no_environment_run_without_pyyaml(tmp_path, argv):
    """init-profile, clean and perf are used on machines that lack the epicc
    environment, where only python itself is sure to be there."""
    (tmp_path / "out").mkdir()
    (tmp_path / "yaml.py").write_text("raise ImportError('no yaml here')\n")
    env = {**os.environ, "PYTHONPATH": str(tmp_path), "XDG_CONFIG_HOME": str(tmp_path / "xdg")}
    proc = subprocess.run([sys.executable, str(REPO / "epicc"), *argv], capture_output=True, text=True,
                          cwd=tmp_path, env=env, timeout=120)
    assert "Traceback" not in proc.stderr and "no yaml here" not in proc.stderr, proc.stderr
    if argv[0] == "init-profile":
        assert proc.returncode == 0 and (tmp_path / "xdg" / "snakemake" / "mysite" / "config.yaml").is_file()


def test_commands_that_read_the_options_file_ask_for_the_environment(tmp_path):
    """clean and cache status look for the output directory in it."""
    (tmp_path / "yaml.py").write_text("raise ImportError('no yaml here')\n")
    env = {**os.environ, "PYTHONPATH": str(tmp_path)}
    for argv in (["clean", "--tmp"], ["cache", "status"]):
        proc = subprocess.run([sys.executable, str(REPO / "epicc"), *argv], capture_output=True, text=True,
                              cwd=tmp_path, env=env, timeout=120)
        assert proc.returncode == 1
        assert proc.stderr == ("Error: PyYAML not available. Activate the epicc conda environment, or give the "
                               "output directory with --output-dir.\n")


def test_a_block_without_its_lines_stops_every_command(tmp_path):
    options = tmp_path / "o.yaml"
    options.write_text("adapter1: AGAT\ngenomes:\n  G:\n")
    for command in BASES:
        proc = run_epicc(*BASES[command], "--options", str(options))
        assert proc.returncode == 1
        assert proc.stderr == (f"Options without `option: value` lines in {options}: adapter1, genomes.G. "
                               "Add the lines or remove them, and start a new run.\n")


def test_shortened_flags_are_accepted():
    args, unknown = epicc.build_parser().parse_known_args(["run", "--analysis-n", "leaf"])
    assert args.analysis_name == "leaf" and unknown == []


def test_known_config_entries_pass():
    args = epicc.build_parser().parse_args(["run", "--samples", "s.tsv"])
    epicc._refuse_unknown_options(args, [], ["--config", "browser_scales=type", "sample_file=x", "--keep-going"])


@pytest.mark.parametrize("text, message", [
    ("a: [1\n", "is not valid YAML"), ("- a\n- b\n", "must hold `option: value` lines")])
def test_a_file_that_holds_no_options(tmp_path, text, message):
    options = tmp_path / "o.yaml"
    options.write_text(text)
    proc = run_epicc("validate", "--options", str(options))
    assert proc.returncode == 1 and message in proc.stderr and str(options) in proc.stderr


def test_files_not_in_utf8_are_named(tmp_path):
    options, site = tmp_path / "o.yaml", tmp_path / "site"
    site.mkdir()
    for f in (options, site / "config.yaml"):
        f.write_bytes("jobs: 1   # donn\xe9es\n".encode("latin-1"))
    proc = run_epicc("validate", "--options", str(options))
    assert (proc.returncode, proc.stderr) == (1, f"Error: {options} is not UTF-8 text. Save it in UTF-8.\n")
    with pytest.raises(SystemExit, match=r"site/config\.yaml is not UTF-8 text"):
        epicc._workflow_profile_with_user_rules(str(REPO / "profiles" / "default"), str(site))
    with pytest.raises(SystemExit, match=r"site/config\.yaml is not UTF-8 text"):
        epicc.check_profile_placeholders(str(site))


@pytest.mark.parametrize("text", ["", "# analysis_name: x\n", "# caf\xe9\n---\n"])
def test_a_file_that_sets_no_option_gives_the_shipped_values(tmp_path, monkeypatch, text):
    """Snakemake refuses a configfile without keys, so it is given an empty mapping."""
    monkeypatch.chdir(tmp_path)
    options = tmp_path / "o.yaml"
    options.write_text(text, encoding="utf-8")
    args = epicc.build_parser().parse_args(["run", "--options", str(options), "--samples", "s.tsv"])
    given = Path(epicc._prepare_options_file(args))
    assert given != options and yaml.safe_load(given.read_text()) == {}
    options.write_text("analysis_name: x\n")
    assert epicc._prepare_options_file(args) == str(options)


def test_an_installed_copy_takes_the_options_file_it_comes_with(tmp_path, monkeypatch):
    """Without --options, from a folder without a config/epicc-options.yaml."""
    monkeypatch.chdir(tmp_path)

    def options(*argv, installed=True):
        monkeypatch.setattr(epicc, "_is_installed_mode", lambda: installed)
        args = epicc.build_parser().parse_args([*argv, "--samples", "s.tsv"])
        epicc._find_default_options(args)
        return args.options
    for command in ("run", "validate", "register"):
        assert options(command) == str(OPTIONS)
    assert options("run", "--options", "mine.yaml") == str(tmp_path / "mine.yaml")
    assert options("run", installed=False) == epicc.DEFAULT_OPTIONS
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "epicc-options.yaml").write_text("analysis_name: here\n")
    assert options("run") == epicc.DEFAULT_OPTIONS


# --- rules of a profile -------------------------------------------------------

def test_unknown_rules_of_a_profile_stop_the_run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    profile = tmp_path / "site"
    profile.mkdir()
    base = str(REPO / "profiles" / "default")
    (profile / "config.yaml").write_text(
        "set-resources:\n  align_chip:\n    runtime: 10\n  align_chipp:\n    runtime: 10\nset-threads:\n  nope: 4\n")
    with pytest.raises(SystemExit) as stop:
        epicc._workflow_profile_with_user_rules(base, str(profile))
    assert str(stop.value) == (f"Unknown rules align_chipp, nope in {profile / 'config.yaml'}. "
                               "Check the profile for a typo, or remove them.")
    (profile / "config.yaml").write_text("set-threads:\n  nope: 4\n")
    with pytest.raises(SystemExit, match="Unknown rule nope in .*typo, or remove it"):
        epicc._workflow_profile_with_user_rules(base, str(profile))
    (profile / "config.yaml").write_text("set-threads:\n  align_chip: 4\n")
    assert epicc._workflow_profile_with_user_rules(base, str(profile)) != base


# --- columns of the sample sheet ----------------------------------------------

def sheet(tmp_path, header, *rows):
    f = tmp_path / "s.tsv"
    f.write_text("\n".join("\t".join(r) for r in (header, *rows)) + "\n")
    return f


ROW = ["RNAseq", "G", "genotype:WT", "rep1", "SRR1", "SE", "", "", "", ""]


def test_unknown_columns_stop_the_run(tmp_path):
    f = sheet(tmp_path, [*SHEET_COLNAMES, "Batch", "Sample_ID"], [*ROW, "b1", "x"])
    with pytest.raises(ValueError) as stop:
        read_sample_sheet(f)
    assert str(stop.value) == (f"Unknown columns Batch, Sample_ID in {f}. "
                               "Remove them or correct their names.")


def test_a_misspelt_required_column_is_named_first(tmp_path):
    header = ["Levles" if c == "Levels" else c for c in SHEET_COLNAMES]
    with pytest.raises(ValueError, match=r"^Unknown column Levles in .*Remove it or correct its name\.$"):
        read_sample_sheet(sheet(tmp_path, header, ROW))


def test_nameless_empty_columns_are_ignored(tmp_path):
    """A trailing tab, as a spreadsheet leaves it."""
    df = read_sample_sheet(sheet(tmp_path, [*SHEET_COLNAMES, "", " "], [*ROW, "", ""]))
    assert list(df["Sample_ID"]) == ["WT_RNA_rep1"]
    assert not [c for c in df.columns if c.startswith("Unnamed") or not c.strip()]


def test_a_nameless_column_with_data_is_named_by_its_place(tmp_path):
    f = sheet(tmp_path, [*SHEET_COLNAMES, "", "Batch", " "], [*ROW, "", "b1", "note"])
    with pytest.raises(ValueError, match=r"^Unknown columns Batch, no\. 13 \(without a name\) in "):
        read_sample_sheet(f)


def test_rows_longer_than_the_header(tmp_path):
    """A tab at the end of every row, or of one, is an empty nameless column;
    a note there is one with data."""
    for rows in ([[*ROW, ""], [*ROW[:3], "rep2", *ROW[4:], ""]], [[*ROW, "", " "], [*ROW[:3], "rep2", *ROW[4:]]]):
        df = read_sample_sheet(sheet(tmp_path, SHEET_COLNAMES, *rows))
        assert list(df["Sample_ID"]) == ["WT_RNA_rep1", "WT_RNA_rep2"]
        assert list(df["Genome"]) == ["G", "G"]
    with pytest.raises(ValueError, match=r"^Unknown column no\. 11 \(without a name\) in "):
        read_sample_sheet(sheet(tmp_path, SHEET_COLNAMES, [*ROW, "a note"]))


def test_a_sheet_saved_by_a_spreadsheet_program(tmp_path):
    """Quotes around cells and comments that hold a comma, a quote or a line
    break, and lines of tabs under the table."""
    f = tmp_path / "s.tsv"
    line = "RNAseq\tG\t\"genotype:WT,tissue:leaf\"\t{}\tSRR1\tSE\t\t\t\t{}"
    f.write_bytes("\r\n".join([
        '"# my samples, all of them"' + "\t" * 9, "\t".join(SHEET_COLNAMES),
        line.format("rep1", '"5"" primer, old"'), line.format("rep2", '"two\nlines"'),
        '"#RNAseq"\tG', "\t" * 9, ""]).encode("utf-8-sig"))
    df = read_sample_sheet(f)
    assert list(df["Sample_ID"]) == ["WT_leaf_RNA_rep1", "WT_leaf_RNA_rep2"]
    assert list(df["Comments"]) == ['5" primer, old', "two lines"]


def test_a_lone_quote_is_text(tmp_path):
    """It doesn't open a cell that ends at the next quote, rows below."""
    comments = ['"odd', "", '"x', '5"', '"']
    df = read_sample_sheet(sheet(tmp_path, SHEET_COLNAMES, *[
        [*ROW[:3], f"rep{i}", *ROW[4:9], c] for i, c in enumerate(comments, 1)]))
    assert list(df["Sample_ID"]) == [f"WT_RNA_rep{i}" for i in range(1, 6)]
    assert list(df["Comments"]) == comments


@pytest.mark.parametrize("text, message", [
    (b"", "No header line in {}: every line is blank or starts with '#'."),
    (b"# only\n\n# comments\n", "No header line in {}: every line is blank or starts with '#'."),
    ("\t".join(SHEET_COLNAMES).encode() + b"\n#x\n\t\t\n",
     "No sample in {}: every line under its header is blank or starts with '#'."),
    ("\t".join(SHEET_COLNAMES).encode("utf-16"),
     "{} is not UTF-8 text. Save it as tab-delimited text in UTF-8."),
])
def test_a_sheet_without_samples(tmp_path, text, message):
    f = tmp_path / "s.tsv"
    f.write_bytes(text)
    with pytest.raises(ValueError) as stop:
        read_sample_sheet(f)
    assert str(stop.value) == message.format(f)


def test_epicc_reads_the_sheet_as_the_workflow_does(tmp_path):
    row = ["ChIP", '"G,H"', "genotype:WT", "rep1", "SRR1", "SE", "TF", "c", "narrow", '"odd']
    f = sheet(tmp_path, SHEET_COLNAMES, row, [row[0], "K", *row[2:9], '"x', ""])
    assert epicc._sheet_genomes(f) == ["G", "H", "K"]
    assert epicc._motif_genomes(f, False) == {"G", "H", "K"}
    f.write_text("")
    with pytest.raises(SystemExit, match="^Error: No header line in "):
        epicc._sheet_genomes(f)


def test_a_column_given_twice_stops_the_run(tmp_path):
    f = sheet(tmp_path, [*SHEET_COLNAMES, "Levels", "Control "], [*ROW, "genotype:mut", ""])
    with pytest.raises(ValueError) as stop:
        read_sample_sheet(f)
    assert str(stop.value) == f"Columns Levels, Control given more than once in {f}. Keep one of each name."


# --- values checked at the start ----------------------------------------------

def checked(options, shipped):
    """The options of a run with these in its file, and what is said of them."""
    config = run_options(options, shipped)
    return config, value_errors(config, shipped)


def test_the_shipped_values_pass_as_they_are(shipped):
    config, errors = checked({}, shipped)
    assert errors == [] and config == shipped


@pytest.mark.parametrize("path", sorted((REPO / "tests" / "integration" / "data").glob("*.yaml")),
                         ids=lambda p: p.name)
def test_the_test_options_hold_values_epicc_takes(path, shipped):
    assert checked(yaml.safe_load(path.read_text()), shipped)[1] == []


def test_every_switch_and_number_is_checked(shipped):
    """In SWITCHES or NUMBERS, or by a reader of its own."""
    def leaves(node, at=()):
        for key, value in node.items():
            here = (*at, key)
            yield from leaves(value, here) if isinstance(value, dict) else [(here, value)]

    def listed(path, names):
        return any(len(path) == len(n.split(".")) and all(b in (a, ANY) for a, b in zip(path, n.split(".")))
                   for n in names)
    own_switches = ("force_bam_realign use_node_tmpdir hash_local_inputs upset_allreps srna_upset_allreps "
                    "srna_upset_require_all_reps rfam_pin_release motifs motifs_allreps jaspar_pin_release").split()
    own_numbers = ("uid_prefix_length bt2_mapping_strategy.*.min_mapq upset_n_intersections deg_options.* "
                   "srna_min_size srna_max_size motif_params.*").split()
    found = list(leaves(shipped))
    assert not [p for p, v in found if isinstance(v, bool) and not listed(p, (*SWITCHES, *own_switches))]
    assert not [p for p, v in found if isinstance(v, (int, float)) and not isinstance(v, bool)
                and not listed(p, (*NUMBERS, *own_numbers))]
    for path in (*SWITCHES, *CHOICES, *NUMBERS):
        assert unknown_options(nested(path.replace(ANY, "ChIP" if "." in path and path.split(".")[0] in (
            "quality_threshold", "min_read_length", "trim_front") else "CG" if "dmr" in path else
            "tss" if "heatmaps" in path else "RNAseq").split("."))) == [], path


def test_switches_are_read_as_true_or_false(shipped):
    """`--config GO=false` reaches the workflow as the text "false", and so does
    a value under another option."""
    for text, value in (("false", False), ("no", False), ("0", False), ("true", True), ("Yes", True), (True, True)):
        config, errors = checked({"GO": text, "analysis_name": "false",
                                  "dmc_methylation": {"pileup": {"combine_mods": text}}}, shipped)
        assert errors == [] and config["analysis_name"] == "false"
        assert config["GO"] is value and config["dmc_methylation"]["pileup"]["combine_mods"] is value
    assert checked({"GO": "maybe", "dmc_methylation": {"pileup": {"combine_mods": "5mC"}}}, shipped)[1] == [
        "GO must be true or false; got 'maybe'",
        "dmc_methylation.pileup.combine_mods must be true or false; got '5mC'"]


def test_words_are_checked(shipped):
    """Each option that takes one of a few words refuses another, and names
    those it takes."""
    for path in CHOICES:
        path = path.replace(ANY, "RAMPAGE")
        config, (error,) = checked(nested(path.split("."), "Typo"), shipped)
        assert re.fullmatch(rf"{re.escape(path)} must be one of \w+(, \w+)+, got 'Typo'", error)
    config, errors = checked({"chip_aligner": "Chromap", "chip_mapping_strategy": "Repeat",
                              "atac_mapping_strategy": "mine",
                              "bt2_mapping_strategy": {"mine": {"map_pe": "", "map_se": "", "min_mapq": 0}}}, shipped)
    assert errors == [
        "chip_aligner must be one of bowtie2, chromap, got 'Chromap'",
        "chip_mapping_strategy must be one of default, repeat, repeatall, all, custom, mine, got 'Repeat'"]
    # an unquoted no is a boolean in YAML
    config, errors = checked({"heatmaps_sort_options": False}, shipped)
    assert errors == [] and config["heatmaps_sort_options"] == "no"


def test_numbers_are_checked(shipped):
    config, errors = checked({
        "dmr_thresholds": {"q_value": "0,01", "min_cytosines": "five", "min_diff": {"CG": "auto", "CHH": 2},
                           "maxseg": -2},
        "quality_threshold": {"CUT_RUN": "ten"}, "chip_tracks": {"binsize": 2.5}, "infernal_threshold": "strict",
        "heat_mcg": True, "fixed_mcg": 0, "pca_bs": float("inf")}, shipped)
    assert errors == [
        "quality_threshold.CUT_RUN must be a whole number of 0 or more, got 'ten'",
        "chip_tracks.binsize must be a whole number from 1 to 1000000, got 2.5",
        "pca_bs must be a whole number of 1 or more, got inf",
        "dmr_thresholds.min_diff.CG must be a number from 0 to 1, got 'auto'",
        "dmr_thresholds.min_diff.CHH must be a number from 0 to 1, got 2",
        "dmr_thresholds.min_cytosines must be a whole number of 1 or more, got 'five'",
        "dmr_thresholds.q_value must be a number above 0 and below 1, got '0,01'",
        "dmr_thresholds.maxseg must be a whole number of -1 or more, got -2",
        "infernal_threshold must be a number above 0, or ga, got 'strict'",
        "heat_mcg must be a number above 0, up to 100, got True",
        "fixed_mcg must be a number above 0, up to 100, got 0"]


def test_numbers_are_read_however_they_are_written(shipped):
    """As text from --config or in quotes; YAML reads 1e-5 as text too."""
    config, errors = checked({
        "dmr_thresholds": {"q_value": "1e-5", "min_size": "50", "min_diff": "Auto", "valley": "0.5"},
        "pca_bs": 1000.0, "infernal_threshold": "GA", "fingerprint_samples": "100000",
        "trim_front": {"PBAT": None}}, shipped)
    assert errors == []
    dmr = config["dmr_thresholds"]
    assert [dmr[k] for k in ("q_value", "min_size", "min_diff", "valley")] == [1e-05, 50, "auto", 0.5]
    assert repr(config["pca_bs"]) == "1000" and config["fingerprint_samples"] == 100000
    assert config["infernal_threshold"] == "ga" and config["trim_front"]["PBAT"] is None


def test_a_list_where_one_value_goes(shipped):
    config, errors = checked({
        "keep_intermediates": ["none"], "chip_aligner": ["bowtie2"], "motif_ref_genome": {"ColCEN": 1},
        "mC_mapping": {"WGBS": {"process_pe": ["--ignore", 2]}}, "heatmap_target_file": ["a.bed", "b.bed"],
        "plot_order": {"samples": {"tissue": ["leaf"]}, "marks": ["H3"]}}, shipped)
    assert errors == [
        "keep_intermediates must be one value, got ['none']",
        "chip_aligner must be one value, got ['bowtie2']",
        "mC_mapping.WGBS.process_pe must be one value, got ['--ignore', 2]",
        "motif_ref_genome must be one value, got {'ColCEN': 1}"]


@pytest.mark.parametrize("value", [7, "CG", [], ["CG", "CAG"], ["cg"]])
def test_methylation_contexts(shipped, value):
    assert checked({"methylation_contexts": value}, shipped)[1] == [
        f"methylation_contexts must be a list of CG, CHG and CHH, or of some of them, got {value!r}"]
    assert checked({"methylation_contexts": ["CHH", "CG"]}, shipped)[1] == []


def test_windows_hold_whole_bins(shipped):
    """computeMatrix refuses any other."""
    config, errors = checked({"heatmaps": {"regions": {"before": 2050, "middle": "-m 5010"},
                                           "tss": {"before": 0, "after": 0}, "tes": {"after": 0}}}, shipped)
    assert errors == [
        "heatmaps.regions.before must be a multiple of heatmaps.regions.bs_mc (100), got 2050",
        "heatmaps.regions.middle must be a multiple of heatmaps.regions.bs (50), got 5010",
        "heatmaps.regions.middle must be a multiple of heatmaps.regions.bs_mc (100), got 5010",
        "heatmaps.tss.before and heatmaps.tss.after can't both be 0"]


@pytest.mark.parametrize("kind,middle,ok", [
    ("regions", "-m 3000", True), ("regions", "--regionBodyLength=3000 --unscaled5prime 100", True),
    ("regions", "", True), ("regions", "foo", False), ("regions", 5000, False), ("regions", "5000", False),
    ("regions", 0, False), ("regions", "-m 0", False),
    ("tss", "", True), ("tss", "-m 5000", False)])
def test_the_length_of_scaled_regions(shipped, kind, middle, ok):
    errors = checked({"heatmaps": {kind: {"middle": middle}}}, shipped)[1]
    assert errors == [] if ok else len(errors) == 1 and errors[0].startswith(f"heatmaps.{kind}.middle must be ")


@pytest.mark.parametrize("text,named", [
    ("genomes: {38: {fasta_file: a.fa}}", "genomes.38"), ("bt2_mapping_strategy: {2: {min_mapq: 3}}", "bt2_mapping_strategy.2"),
    ("plot_order: {samples: {2024-10-01: [WT]}}", "plot_order.samples.2024-10-01"),
    ("genomes: {'38': {fasta_file: a.fa}}", None)])
def test_names_before_a_colon_are_text(shipped, text, named):
    errors = option_errors(yaml.safe_load(text), "in o.yaml", shipped)
    assert errors == ([f"Name read as a number, a date or a yes/no in o.yaml: {named}. Put it in quotes, "
                       "and start a new run."] if named else [])


@pytest.mark.parametrize("value,ok", [
    ("a.bed", True), (["a.bed", "b.bed"], True), ([], False), (["a.bed", 5], False), ({"a": "a.bed"}, False)])
def test_the_regions_of_a_heatmap(shipped, value, ok):
    errors = checked({"heatmap_target_file": value}, shipped)[1]
    assert errors == ([] if ok else [f"heatmap_target_file must be a BED file or a list of BED files, got {value!r}"])


@pytest.mark.parametrize("option", ["quality_threshold", "min_read_length", "trim_front", "adapter1", "adapter2"])
@pytest.mark.parametrize("assay", ["ChIP", "PBAT"])
@pytest.mark.parametrize("value", [{"a": 1}, [20]])
def test_a_trimming_setting_of_an_assay_is_one_value(shipped, option, assay, value):
    assert checked({option: {assay: value}}, shipped)[1] == [
        f"{option}.{assay} must be one value, got {value!r}"]


@pytest.mark.parametrize("option", ["adapter1", "adapter2"])
def test_an_empty_adapter_is_refused(shipped, option):
    """fastp would run without it, and the reads keep their adapters."""
    errors = checked({option: {"RNA": "", "PBAT": " "}}, shipped)[1]
    assert [e.split(" is empty, which would leave the adapters")[0] for e in errors] == [
        f"{option}.RNA", f"{option}.PBAT"]
    assert checked({option: {"RNA": None, "PBAT": "auto"}}, shipped)[1] == []


@pytest.mark.parametrize("option", [
    "analysis_name", "only_genome", "motif_ref_genome", "heatmap_target_file_label"])
@pytest.mark.parametrize("value", ["2024.10", "2024_10", "yes", "2024-10-01"])
def test_names_that_yaml_reads_as_something_else(shipped, option, value):
    """Named, since the text of the options file is lost: 2024.10 is 2024.1."""
    errors = checked(yaml.safe_load(f"{option}: {value}"), shipped)[1]
    assert len(errors) == 1 and errors[0].startswith(f"{option} is a name") and "put it in quotes" in errors[0]
    assert checked(yaml.safe_load(f"{option}: '{value}'"), shipped)[1] == []


@pytest.mark.parametrize("config", [
    {"plot_theme": "dark"}, {"plot_theme_overrides": {"base_size": "large"}},
    {"plot_theme_overrides": {"grid_minor": "maybe"}}, {"plot_theme_overrides": {"no_such_key": 1}},
    {"plot_theme_overrides": {"panel_width": -1}}, {"plot_theme_overrides": {"heatmap_raster_dpi": 0}},
    {"plot_theme_overrides": {"legend_max_rows": 2.5}}, {"plot_theme_overrides": {"strip_face": "foo"}},
    {"plot_theme_overrides": {"strip_fill": "blu"}}, {"plot_theme_overrides": {"dash_cycle": ["solid", "dash"]}},
    {"plot_theme_overrides": {"dash_cycle": ["444"]}},
    {"plot_theme_overrides": {"heatmap_colors": {"mC": ["white", "blu"]}}}])
def test_theme_values_are_checked_at_the_start(config):
    with pytest.raises(ValueError, match="plot_theme"):
        plot_theme_spec(config)


def test_theme_values_as_r_takes_them():
    plot_theme_spec({"plot_theme_overrides": {
        "panel_spacing": 0, "strip_face": "bold.italic", "strip_fill": "#c00", "heatmap_missing_color": "Light Grey",
        "dash_cycle": ["solid", "F282", "44"], "heatmap_raster_dpi": "300", "heatmap_colors": {"mC": ["white", "dark green"]}}})
