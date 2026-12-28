"""Names that end up in file names, and the files and rows of a sample sheet:
what stops a run at its start, in the pipeline and in the builder alike.

A genome, the analysis name and the labels of the target files become fields of
the output file names and words of shell commands (config_validation.name_problem,
label_problem); a results or genome folder is a word of them too. dmC starts
from a modBAM or a bedMethyl, every other assay from reads or a BAM."""

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow"))

from scripts.config_validation import (  # noqa: E402
    FOLDERS, LABELS, go_name_problem, label_from, label_problem, name_problem, plot_theme_spec, value_errors,
)
from scripts.sample_sheet import (  # noqa: E402
    get_analysis_samples, get_seq_id_and_path, read_sample_sheet, restrict_to_genome, sheet_cells,
)
from scripts.samplefile_validation import check_genome_config, check_table  # noqa: E402

BUILDER = REPO / "tools" / "epicc-builder.html"
HEADER = "Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\tPeak_type\n"

GOOD_NAMES = ["epicc", "Run-2", "a_b", "v1.2", "GRCh38.p14", "WT_vs_mut", "2024"]
BAD_NAMES = ["my run", "a/b", "a\\b", "my__run", "_lead", "trail_", "x;y", "x$y", "x*y", "x#y",
             "a(b)", "tab\there", "'q'", "-x", "~x", "a|b", "50%", "a:b", "a,b", "a=b", "a+b", "é", "x\U0001f33f"]
GO_NAMES = {"thaliana": True, "Zea": True, "sp.1": True, "x-ananassa": False, "var_x": False, "sativa Japonica": False,
            "1a": False, "é": False}
FOLDER_PATHS = ["results", "/data/run_1.0", "/data/my run", "a%b", "q=0.05/r", "-r", "runs/q=0.05", "../-r"]
OWN = ["all_genes", "protein_coding_genes", "unique_DEGs", "new_clusters", "full_chromosomes",
       "all_TEs", "all_TEs_mine", "combined_peaks", "combined_TSS"]
GENE_LISTS = ["UP_in_WT", "DOWN_in_WT", "UP_in", "up_in_WT", "my_UP_in_WT", "unique_DEGs", "a b"]


# --- names -------------------------------------------------------------------

@pytest.mark.parametrize("name", GOOD_NAMES)
def test_good_names(name):
    assert name_problem(name) is None and label_problem(name) is None


@pytest.mark.parametrize("name", BAD_NAMES)
def test_bad_names(name):
    assert name_problem(name) and label_problem(name)


@pytest.mark.parametrize("name", OWN)
def test_a_label_is_none_of_the_pipelines_own_targets(name):
    assert name_problem(name) is None
    assert "own targets" in label_problem(name)


@pytest.mark.parametrize("name", ["UP_in_WT", "DOWN_in_WT_root"])
def test_a_gene_list_has_no_name_of_the_go_files_of_the_degs(name):
    """topGO__..__UP_in_WT__BP_GOs.txt is the GO of WT's unique DEGs. Regions
    may be called so: they make no such file."""
    assert "UP_in_ or DOWN_in_" in label_problem(name, gene_list=True)
    assert label_problem(name) is None and label_problem(f"my_{name}", gene_list=True) is None
    assert [e for label in LABELS for e in value_errors({label: name}, {})] == [
        f"rnaseq_target_file_label {name!r} {label_problem(name, gene_list=True)}"]


@pytest.mark.parametrize("name,label", [
    ("my regions", "my_regions"), ("a__b", "a_b"), ("_x (2)", "x_2"), ("plain", "plain"),
    ("- -", "target"), ("up & down", "up_down")])
def test_label_from_a_file_name(name, label):
    assert label_from(name) == label
    assert label_problem(label) is None


@pytest.mark.parametrize("key", ["analysis_name", *LABELS])
def test_name_options_are_checked(key):
    config = {key: "my run"}
    assert re.search(f"^{key} 'my run' contains unsafe characters", value_errors(config, {})[0])
    # 2024.10, 01 and yes are not read as written: a name must be text
    for value in (2024.1, 1, True):
        assert re.search(f"^{key} is a name, but {value!r} was read .* put it in quotes", value_errors({key: value}, {})[0])
    assert value_errors({key: "2024.10"}, {}) == []


@pytest.mark.parametrize("key", FOLDERS)
@pytest.mark.parametrize("folder,ok", [
    ("results", True), ("/data/my-run_1.0/results", True), ("../out", True),
    ("/data/my run", False), ("a(b)", False), ("~/results", False), ("/data/50%", False), ("a:b", False),
    # awk takes q=0.05/a.bg for a variable to set, and a tool -r/a.bg for an option
    ("q=0.05", False), ("q=0.05/results", False), ("-r", False), ("runs/q=0.05", True), ("/data/q=0.05", True),
    ("../-r", True)])
def test_folders_are_checked(key, folder, ok):
    errors = value_errors({key: folder}, {})
    assert (errors == []) == ok, errors


# --- sample sheet --------------------------------------------------------------

def sheet(tmp_path, *rows, comment=""):
    path = tmp_path / "samples.tsv"
    path.write_text(comment + HEADER + "".join(r + "\n" for r in rows))
    return path


def sheet_errors_of_files(tmp_path, assay, files):
    """The reasons check_table gives for Read_files, the row's name taken off."""
    try:
        check_table(read_sample_sheet(sheet(tmp_path, f"{assay}\tG\tgenotype:WT\trep1\t{files}\tSE\t\t\t")), check_paths=False)
    except ValueError as e:
        return "; ".join(line.split("': ", 1)[1] for line in str(e).splitlines()[1:])
    return ""


def errors_of(path):
    with pytest.raises(ValueError) as e:
        check_table(read_sample_sheet(path), check_paths=False)
    return str(e.value).splitlines()[1:]


RNA = "RNAseq\t{g}\tgenotype:{l}\trep1\t{f}\t{p}\t\t\t"


@pytest.mark.parametrize("second,found", [
    ("genotype:WT,tissue:a_b", True), ("genotype:WT_a,tissue:c", False), ("genotype:WT_a,tissue:b", False)])
def test_two_samples_of_one_name(tmp_path, second, found):
    """WT_a + b and WT + a_b both give WT_a_b: the two would be merged."""
    rows = [f"RNAseq\tA\t{levels}\t{rep}\tSRR{i}\tSE\t\t\t"
            for i, (levels, rep) in enumerate([("genotype:WT_a,tissue:b", "rep1"), (second, "rep2")])]
    path = sheet(tmp_path, *rows)
    if not found:
        check_table(read_sample_sheet(str(path)))
        return
    errors = errors_of(path)
    assert len(errors) == 1 and "give one name, 'WT_a_b'" in errors[0] and "row #1" in errors[0]


@pytest.mark.parametrize("genome", ["Col CEN", "Col(CEN)", "Col__CEN", "_CEN", "-CEN"])
def test_genome_names_are_checked(tmp_path, genome):
    found = errors_of(sheet(tmp_path, RNA.format(g=genome, l="WT", f="SRR1", p="SE")))
    assert len(found) == 1 and f"Genome '{genome}'" in found[0]


def test_rows_are_numbered_as_in_the_sheet(tmp_path):
    """read_sample_sheet sorts the rows, and repeats one with two genomes: its
    error is given once."""
    path = sheet(tmp_path, "\tG\tgenotype:WT\trep1\tSRR1\tSE\t\t\t",
                 RNA.format(g="G2,G1", l="b", f="SRR2", p="pe"), RNA.format(g="G", l="a", f="SRR3", p="SE"),
                 RNA.format(g="G", l="c", f="SRR4", p=""), comment="# a comment\n\n")
    found = errors_of(path)
    assert [re.search(r"Row #(\d)", line).group(1) for line in found] == ["1", "1", "2", "4"]
    assert "Read_layout must be one of SE, PE, got 'pe'" in found[2]
    assert "Read_layout is empty; it must be one of SE, PE" in found[3]
    assert "Assay is empty" in found[1]
    assert not any("nan" in line for line in found)


def test_spaces_around_cells_are_dropped(tmp_path):
    plain = sheet(tmp_path, RNA.format(g="G", l="WT", f="SRR1", p="PE"))
    want = read_sample_sheet(plain)
    text = plain.read_text().splitlines()
    padded = tmp_path / "padded.tsv"
    padded.write_text("\n".join("\t".join(f" {c}  " for c in line.split("\t")) for line in text) + "\n")
    got = read_sample_sheet(padded)
    assert got.equals(want)
    assert sheet_cells(padded) == sheet_cells(plain)


ALL_FILES = {
    "SRR1": ("sra", True, False), "a.fastq.gz": ("fastq", True, False), "a.FQ": ("fastq", True, False),
    "https://x.org/a.fq.gz?b=1": ("fastq", True, False), "a.fastq.gz.1": ("fastq", True, False),
    "a.bam": ("bam", True, True), "https://x.org/a.BAM.1": ("bam", True, True),
    "a.bed.gz": ("bedmethyl", False, True), "s3://b/a.bedmethyl.gz": ("bedmethyl", False, True),
    "a.sam": ("sam", False, False), "a.bed": ("other", False, False), "a.txt": ("other", False, False),
    "SRR1,SRR2": ("sra", False, False), "a.fq.gz,b.fq.gz": ("fastq", False, False), "a.bam,b.bam": ("bam", False, False),
    "a.fq.gz,b.bam": ("fastq", False, False), "s3://b": ("other", False, False), "s3://b/": ("other", False, False),
}


@pytest.mark.parametrize("files", ALL_FILES)
@pytest.mark.parametrize("assay", ["RNAseq", "dmC"])
def test_what_an_assay_starts_from(tmp_path, files, assay):
    ok = ALL_FILES[files][2 if assay == "dmC" else 1]
    path = sheet(tmp_path, f"{assay}\tG\tgenotype:WT\trep1\t{files}\tSE\t\t\t")
    if not ok:
        assert len(errors_of(path)) == 1
        return
    check_table(read_sample_sheet(path), check_paths=False)
    get_seq_id_and_path(files, "SE")     # and the download step knows it


@pytest.mark.parametrize("files,ok", [
    ("a.fq.gz,b.fq.gz", True), ("a.fq.gz, b.fq.gz", True), ("SRR1", True), ("a.bam", True),
    ("a.fq.gz", False), ("a.fq.gz,b.fq.gz,c.fq.gz", False), ("SRR1,SRR2", False), ("a.fq.gz,SRR1", False)])
def test_paired_files(tmp_path, files, ok):
    path = sheet(tmp_path, RNA.format(g="G", l="WT", f=files, p="PE"))
    if ok:
        check_table(read_sample_sheet(path), check_paths=False)
        assert " " not in get_seq_id_and_path(files, "PE")[1]
    else:
        assert len(errors_of(path)) == 1


@pytest.mark.parametrize("assay,ip,control,warned", [
    ("RNAseq", "", "", False), ("WGBS", "", "", False), ("ATAC", "", "", True)])
def test_mixed_layout_warning_is_for_peak_calls(tmp_path, capsys, assay, ip, control, warned):
    rows = [f"{assay}\tG\tgenotype:WT\trep{i}\tSRR{i}\t{p}\t\t\t" for i, p in ((1, "SE"), (2, "PE"))]
    found = get_analysis_samples(read_sample_sheet(sheet(tmp_path, *rows)))
    assert list(found["Read_layout"]) == ["SE"]
    assert ("mixed PE/SE" in capsys.readouterr().err) == warned


# --- theme values from --config, which hands them over as text -------------------

def test_theme_numbers_and_switches_are_read_from_text():
    given = {"plot_theme_overrides": {"base_size": "14", "grid_minor": "false", "line_width": "0.5"}}
    assert json.loads(plot_theme_spec(given))["overrides"] == {"base_size": 14, "grid_minor": False, "line_width": 0.5}


@pytest.mark.parametrize("key,value", [("base_size", "big"), ("grid_minor", "maybe"), ("base_size", True)])
def test_wrong_theme_values_are_still_refused(key, value):
    with pytest.raises(ValueError, match=f"plot_theme_overrides.{key} must be"):
        plot_theme_spec({"plot_theme_overrides": {key: value}})


# --- the builder says the same ---------------------------------------------------

@pytest.mark.skipif(shutil.which("node") is None, reason="node not on PATH")
def test_the_builder_agrees(tmp_path):
    text = BUILDER.read_text()
    code = "\n".join(re.search(rf"^const {c} = .*;$", text, re.M).group(0)
                     for c in ("UNSAFE_CHARS_RE", "UNSAFE_PATH_RE", "DOUBLE_UNDERSCORE_RE", "SRA_REGEX"))
    for name in ("nameProblem", "goNameProblem", "labelProblem", "folderProblem", "nameErrors", "readFileName",
                 "readFileKind", "readFilesProblem"):
        code += "\n" + re.search(rf"^function {name}\([\s\S]*?^}}", text, re.M).group(0)
    names = [n for n in GOOD_NAMES + BAD_NAMES + OWN if "\t" not in n and "'" not in n and "\\" not in n]
    script = tmp_path / "run.js"
    script.write_text(code + f"""
const names = {json.dumps(names)}, files = {json.dumps(list(ALL_FILES))};
console.log(JSON.stringify({{
  name: names.map(nameProblem), go: {json.dumps(list(GO_NAMES))}.map(goNameProblem), label: names.map(n => labelProblem(n)),
  list: {json.dumps(GENE_LISTS)}.map(n => labelProblem(n, true)),
  lists: nameErrors({{rnaseq_target_file_label: "UP_in_WT", heatmap_target_file_label: "UP_in_WT"}}),
  kind: files.map(f => readFileKind(f.split(",")[0])),
  rna: files.map(f => readFilesProblem(f, "RNAseq", "SE")), dmc: files.map(f => readFilesProblem(f, "dmC", "SE")),
  form: nameErrors({{analysis_name: "my run", srna_target_file_label: "all_genes", output_dir: "/a b/c", genome_dir: "/ab/c%",
                    GO: true, genomes: {{A: {{genus: "Fragaria", species: "x-ananassa"}}, B: {{}}}}}}),
  folder: {json.dumps(FOLDER_PATHS)}.map(folderProblem),
  blank: nameErrors({{analysis_name: "", output_dir: "", heatmap_target_file_label: "ok"}})}}));""")
    proc = subprocess.run(["node", str(script)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    got = json.loads(proc.stdout)
    assert got["name"] == [name_problem(n) or "" for n in names]
    assert got["go"] == [go_name_problem(n) or "" for n in GO_NAMES]
    assert got["label"] == [label_problem(n) or "" for n in names]
    assert got["list"] == [label_problem(n, gene_list=True) or "" for n in GENE_LISTS]
    assert [line.split(" ")[0] for line in got["lists"]] == ["rnaseq_target_file_label"]
    assert got["kind"] == [v[0] for v in ALL_FILES.values()]
    assert got["rna"] == [sheet_errors_of_files(tmp_path, "RNAseq", f) for f in ALL_FILES]
    assert got["dmc"] == [sheet_errors_of_files(tmp_path, "dmC", f) for f in ALL_FILES]
    assert [line.split(" ")[0] for line in got["form"]] == [
        "analysis_name", "srna_target_file_label", "output_dir", "genome_dir", "genomes.A.species"]
    assert got["blank"] == []
    assert [f"output_dir {path!r} {why}" for path, why in zip(FOLDER_PATHS, got["folder"]) if why] == [
        e for path in FOLDER_PATHS for e in value_errors({"output_dir": path}, {})]


def _both_say(tmp_path, capsys, rows):
    """What the builder and the pipeline say of the same rows (dicts of the
    sheet's columns): the errors, and the samples whose replicates mix
    layouts."""
    columns = HEADER.rstrip("\n").split("\t")
    path = sheet(tmp_path, *("\t".join(r.get(c, "") for c in columns) for r in rows))
    df = read_sample_sheet(str(path))
    try:
        check_table(df, check_paths=False)
        errors = []
    except ValueError as e:
        errors = str(e).splitlines()[1:]
    capsys.readouterr()
    get_analysis_samples(df)
    mixed = {frozenset(m.split(", ")) for m in re.findall(r"replicates \(([^)]*)\)", capsys.readouterr().err)}
    given = []
    for r in rows:   # as the builder holds them: the ID derived, a column per factor
        one = read_sample_sheet(str(sheet(tmp_path, "\t".join(r.get(c, "") for c in columns))))
        factors = {"_factor_" + f: v for f, v in (p.split(":") for p in r["Levels"].split(","))}
        given.append({**r, **factors, "Levels": "", "Sample_ID": one["Sample_ID"].iloc[0]})
    proc = subprocess.run(["node", str(REPO / "tests" / "unit" / "js" / "all_options_run.js")], text=True, check=True,
                          input=json.dumps({"builder": str(BUILDER), "cases": [{"sheet": given, "factors": ["genotype"]}]}),
                          capture_output=True)
    said = json.loads(proc.stdout)["results"][0]
    found = {frozenset(m.split(", ")) for w in said["warnings"] for m in re.findall(r"group \(([^)]*)\)", w)}
    return (said["errors"], found), (errors, mixed)


def _row(assay, levels, rep, reads, layout="SE", genome="A", **more):
    return dict(Assay=assay, Genome=genome, Levels=levels, Replicate_ID=rep, Read_files=reads, Read_layout=layout, **more)


INPUT = _row("ChIP", "genotype:WT", "rep1", "SRR1", genome="A,B", IP_target="Input")
K9 = dict(IP_target="H3K9me2", Control="WT_ChIP_Input_rep1", Peak_type="broad")
SHEETS = {
    "one library, a row per genome": ([_row("RNAseq", "genotype:WT", "rep1", "SRR1", genome=g) for g in "AB"], False, 0),
    "a genome given twice for one library": (
        [_row("RNAseq", "genotype:WT", "rep1", "SRR1", genome=g) for g in ("A", "A,B")], True, 0),
    "reads of another sample": ([_row("RNAseq", "genotype:WT", r, "SRR1") for r in ("rep1", "rep2")], True, 0),
    "two genotypes, two layouts": (
        [_row("ATAC", "genotype:WT", "rep1", "SRR1"), _row("ATAC", "genotype:m", "rep1", "SRR2", "PE")], False, 0),
    "two layouts, no peaks": (
        [_row("RNAseq", "genotype:WT", "rep1", "SRR1"), _row("RNAseq", "genotype:WT", "rep2", "SRR2", "PE")], False, 0),
    "two layouts of an ATAC sample": (
        [_row("ATAC", "genotype:WT", "rep1", "SRR1"), _row("ATAC", "genotype:WT", "rep2", "SRR2", "PE")], False, 1),
    "two layouts on one of two genomes": (
        [INPUT, _row("ChIP", "genotype:WT", "rep1", "SRR2", genome="A,B", **K9),
         _row("ChIP", "genotype:WT", "rep2", "SRR3", "PE", **K9)], False, 1),
    "two layouts of a control": (
        [_row("ChIP", "genotype:WT", "rep1", "SRR1", IP_target="Input"),
         _row("ChIP", "genotype:WT", "rep2", "SRR2", "PE", IP_target="Input")], False, 0),
}


@pytest.mark.skipif(shutil.which("node") is None, reason="node not on PATH")
@pytest.mark.parametrize("name", SHEETS)
def test_the_builder_reads_a_sheet_as_the_pipeline(tmp_path, capsys, name):
    rows, errors, mixed = SHEETS[name]
    builder, pipeline = _both_say(tmp_path, capsys, rows)
    assert (bool(builder[0]), builder[1]) == (bool(pipeline[0]), pipeline[1])
    assert (bool(pipeline[0]), len(pipeline[1])) == (errors, mixed)


WGBS_PAIR = "https://e.org/R1.fq.gz,https://e.org/R2.fq.gz"
RAMPAGE = dict(Control="WT_RNA_rep1")
# rows -> the errors, a part of each
WRONG_SHEETS = {
    "other reads on another genome": (
        [_row("RNAseq", "genotype:WT", "rep1", r, genome=g) for g, r in (("A", "SRR1"), ("B", "SRR2"))],
        ["Row #2 'WT_RNA_rep1': Read_files 'SRR2' is not that of row #1, the same sample on another genome"]),
    "another layout on another genome": (
        [_row("RNAseq", "genotype:WT", "rep1", "SRR1", layout, g) for g, layout in (("A", "SE"), ("B,C", "PE"))],
        ["Row #2 'WT_RNA_rep1': Read_layout 'PE' is not that of row #1"]),
    "the same runs in another order": (
        [_row("RNAseq", "genotype:WT", "rep1", r, genome=g) for g, r in (("A", "SRR1+SRR2"), ("B", "SRR2 + SRR1"))], []),
    "one run twice": ([_row("RNAseq", "genotype:WT", "rep1", "SRR1+SRR2+SRR1", genome="A,B")],
                      ["Row #1 'WT_RNA_rep1': Read_files names 'SRR1' more than once"]),
    "one file for both mates": (
        [_row("WGBS", "genotype:WT", "rep1", "https://e.org/R1.fq.gz,https://e.org/R1.fq.gz", "PE")],
        ["Read_files names 'https://e.org/R1.fq.gz' more than once"]),
    "two mates": ([_row("WGBS", "genotype:WT", "rep1", WGBS_PAIR, "PE")], []),
    "a control on one of two genomes": (
        [_row("ChIP", "genotype:WT", "rep1", "SRR1", IP_target="Input"),
         _row("ChIP", "genotype:WT", "rep1", "SRR2", genome="A,B", **K9)],
        ["Row #2 'WT_ChIP_H3K9me2_rep1': Control 'WT_ChIP_Input_rep1' (row #1) is not mapped to genome 'B'; "
         "add 'B' to its Genome, or choose another Control"]),
    "a control with a row per genome": (
        [_row("ChIP", "genotype:WT", "rep1", "SRR1", genome=g, IP_target="Input") for g in "AB"]
        + [_row("ChIP", "genotype:WT", "rep1", "SRR2", genome="A,B", **K9)], []),
    "a RAMPAGE control on another genome": (
        [_row("RAMPAGE", "genotype:WT", "rep1", "SRR2", "PE", "B", **RAMPAGE),
         _row("RNAseq", "genotype:WT", "rep1", "SRR1")],
        ["Control 'WT_RNA_rep1' (row #2) is not mapped to genome 'B'"]),
    "paired-end small RNA": ([_row("sRNA", "genotype:WT", "rep1", "SRR1", "PE")],
                             ["Row #1 'WT_sRNA_rep1': Small RNA libraries are single-end by nature"]),
}


@pytest.mark.skipif(shutil.which("node") is None, reason="node not on PATH")
@pytest.mark.parametrize("name", WRONG_SHEETS)
def test_the_builder_says_what_the_pipeline_says(tmp_path, capsys, name):
    rows, errors = WRONG_SHEETS[name]
    builder, pipeline = _both_say(tmp_path, capsys, rows)
    assert len(pipeline[0]) == len(errors) and all(e in said for e, said in zip(errors, pipeline[0])), pipeline[0]
    assert builder[0] == pipeline[0]


@pytest.mark.parametrize("genomes,only,errors", [
    # row #2 names a control of genome A
    (("A", "A,B"), "B", ["Control 'WT_ChIP_Input_rep1' (row #1) is not mapped to genome 'B'; add 'B' to its Genome"]),
    (("A,B", "A,B"), "B", []), (("A", "A,B"), "A", [])])
def test_a_control_left_out_by_the_genome_of_the_run(tmp_path, genomes, only, errors):
    """With --ref-genome a control on other genomes is said to be so, as
    without it, and not to be missing from the sheet."""
    path = sheet(tmp_path, *("\t".join(row.get(c, "") for c in HEADER.rstrip().split("\t")) for row in (
        _row("ChIP", "genotype:WT", "rep1", "SRR1", genome=genomes[0], IP_target="Input"),
        _row("ChIP", "genotype:WT", "rep1", "SRR2", genome=genomes[1], **K9))))
    whole = read_sample_sheet(path)
    kept = restrict_to_genome(whole, only)
    if not errors:
        check_table(kept, check_paths=False, sheet=whole)
        return
    with pytest.raises(ValueError) as said:
        check_table(kept, check_paths=False, sheet=whole)
    assert all(e in str(said.value) for e in errors) and "does not match" not in str(said.value)


@pytest.mark.skipif(shutil.which("node") is None, reason="node not on PATH")
@pytest.mark.parametrize("text", ["NA", "None", "null"])
def test_na_is_a_text_not_an_empty_cell(tmp_path, capsys, text):
    # a name like any other
    named = [_row("RNAseq", f"genotype:{text}", text, "SRR1"),
             _row("ChIP", f"genotype:{text}", "rep1", "SRR2", IP_target=text)]
    assert _both_say(tmp_path, capsys, named) == (([], set()), ([], set()))
    # and wrong where the cell must be empty
    row = _row("ATAC", "genotype:WT", "rep1", "SRR1", IP_target=text, Control=text, Peak_type=text)
    builder, pipeline = _both_say(tmp_path, capsys, [row])
    for errors in (builder[0], pipeline[0]):
        assert all(any(c in e for e in errors) for c in ("IP_target", "Control", "Peak_type")), errors


# --- genome entries ---------------------------------------------------------------

@pytest.mark.parametrize("key,value,why", [
    ("fasta_file", ["a.fa", "b.fa"], "must be one value"), ("genus", {"a": 1}, "must be one value"),
    ("genomesize", "120 Mb", "must be a whole number of 1 or more"), ("genomesize", 0, "must be a whole number")])
def test_wrong_genome_settings(key, value, why):
    errors = value_errors({"genomes": {"G": {key: value}}}, {})
    assert len(errors) == 1 and errors[0].startswith(f"genomes.G.{key} {why}"), errors


def test_genome_settings_are_read_from_text():
    entry = {"genomesize": "1.3e8", "conversion_control_chroms": ["Pt"], "ncbi_taxid": "3702"}
    config = {"genomes": {"G": entry}}
    assert value_errors(config, {}) == []
    assert entry == {"genomesize": 130000000, "conversion_control_chroms": ["Pt"], "ncbi_taxid": "3702"}


@pytest.mark.parametrize("species,ok", GO_NAMES.items())
def test_the_names_of_a_go_database(tmp_path, species, ok):
    df = read_sample_sheet(sheet(tmp_path, RNA.format(g="G", l="WT", f="SRR1", p="SE")))
    config = {"GO": True, "genomes": {"G": {"fasta_file": "f", "gff_file": "g", "genus": "Oryza", "species": species,
                                            "gaf_file": "a", "gene_info_file": "i"}}}
    if ok:
        return check_genome_config(df, config, check_paths=False)
    with pytest.raises(ValueError, match=f"species '{species}' must be letters, digits and '.' only"):
        check_genome_config(df, config, check_paths=False)
