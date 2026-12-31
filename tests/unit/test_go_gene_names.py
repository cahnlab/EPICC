"""R_GO_analysis.R: the gene names it reads. Those of the genome keep their whole
name, as the GO database has them (a name may end in `_1`), and a gene list has
its IDs in the first column, with a header line or without."""

import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "scripts" / "R_GO_analysis.R"
RSCRIPT = shutil.which("Rscript")


def run_r(tmp_path, code):
    script = tmp_path / "names.R"
    script.write_text(code)
    proc = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.split()


def _has_packages():
    return RSCRIPT and subprocess.run(
        [RSCRIPT, "-e", "stopifnot(requireNamespace('dplyr'), requireNamespace('stringr'))"],
        capture_output=True).returncode == 0


@pytest.mark.skipif(not _has_packages(), reason="no Rscript with dplyr and stringr")
def test_background_names_are_whole(tmp_path):
    names = ["AT5G66750", "SPAC1002.03c", "Zm00001eb000010", "scaffold_1_7", "geneA_1", "geneA_2"]
    bed = tmp_path / "all_genes.bed"
    # ID anywhere among the attributes, others ending in ID, Ensembl's gene: prefix
    forms = ["ID={};Note=x;sequence_ID=1.0;copy_num_ID={}_0", "ID=gene:{};Name=x", "Name=x;ID={}"]
    bed.write_text("".join(f"Chr1\t{i}\t{i + 5}\t{forms[i % 3].format(n, n)}\t.\t+\n"
                           for i, n in enumerate(names)))
    text = SCRIPT.read_text()
    reads = re.search(r"\tref_genes<-read\.delim\(backgroundfile.*?allGenes<-[^\n]*\n", text, re.S).group(0)
    code = (f'suppressMessages({{library(dplyr); library(stringr)}}); backgroundfile<-"{bed}"\n{reads}\n'
            'cat(allGenes, sep = "\\n")')
    assert run_r(tmp_path, code) == names


@pytest.mark.skipif(not _has_packages(), reason="no Rscript with dplyr and stringr")
def test_every_term_of_a_gene_counts(tmp_path):
    """topGO looks a gene up by its name: one entry a gene, with all its terms."""
    text = SCRIPT.read_text()
    line = re.search(r"^gene2GO<-.*$", text, re.M).group(0)
    code = ('geneid2GO<-data.frame(GID=c("g1","g2","g1"), GO=c("GO:1","GO:2","GO:3"))\n'
            f'{line}\ncat(gene2GO[["g1"]], length(gene2GO))')
    assert run_r(tmp_path, code) == ["GO:1", "GO:3", "2"]
    assert "gene2GO = gene2GO" in text


GENE_LIST = REPO / "workflow" / "scripts" / "gene_list.R"


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript")
@pytest.mark.parametrize("text", [
    "AT5G66750\nAT3G03300\n", "AT5G66750\tDDM1\nAT3G03300\tDCL2\n",
    '"GID"\t"x"\n"1"\t"AT5G66750"\t"a"\n"2"\t"AT3G03300"\t"b"\n',
    '"GID"\n"AT5G66750"\n"AT3G03300"\n', "\nGID\nAT5G66750\nAT3G03300\n", "\nAT5G66750\n\nAT3G03300\n",
    "GID\nAT5G66750\nAT3G03300\n", "GID\tSample\tDEG\nAT5G66750\tWT\tUP\nAT3G03300\tmut\tDOWN\n",
    "# my genes\nAT5G66750\r\nAT3G03300\r\n", "GID\nAT5G66750\tDDM1\nAT3G03300\tDCL2\n",
    'AT5G66750\t3-prime "x\nAT3G03300\ty\n', "AT5G66750\t\nAT3G03300\t\n"])
def test_gene_lists_with_and_without_a_header(tmp_path, text):
    """Quoted or not (write.table quotes, and numbers the rows), empty lines or
    none, comments, labels with a lone quote or empty."""
    genes = tmp_path / "genes.txt"
    genes.write_text(text)
    assert run_r(tmp_path, f'source("{GENE_LIST}"); cat(read_gene_list("{genes}")$GID)') == ["AT5G66750", "AT3G03300"]


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript")
def test_a_label_far_down_is_no_gene(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("".join(f"g{i}\n" for i in range(9)) + 'g9\tthe "last" one\n')
    out = run_r(tmp_path, f'source("{GENE_LIST}"); g<-read_gene_list("{genes}"); '
                          'cat(g$GID, nrow(g), gsub(" ", "_", g[10,2]), sum(g[,2] == ""))')
    assert out == [f"g{i}" for i in range(10)] + ["10", 'the_"last"_one', "9"]


# The parts of topGO that getGO calls, on made-up p-values: like the real one,
# GenTable gives a row even when it is asked for none.
TOPGO = """
suppressMessages({library(dplyr); library(purrr); library(stringr)})
setClass("res", representation(score = "numeric"))
new <- function(...) NULL
annFUN.gene2GO <- gene2GO <- NULL
runTest <- function(...) methods::new("res", score = pvalues)
GenTable <- function(..., topNodes) {
    p <- sort(pvalues)[seq_len(max(1, topNodes))]
    data.frame(GO.ID = names(p), Term = "a term", classicFisher = as.character(p))
}
genesInTerm <- function(data, terms) setNames(lapply(terms, function(x) c("g1", "g2")), terms)
calculateSimMatrix <- function(...) NULL
analysisname <- "A"; refgenome <- "G"; dbname <- "db"
geneid2GO <- data.frame(GID = c("g1", "g1", "g2"), GO = c("GO:1", "GO:2", "GO:1"))
"""


@pytest.mark.skipif(not _has_packages(), reason="no Rscript with dplyr and stringr")
@pytest.mark.parametrize("pvalues,terms", [("0.2, 1", []), ("0.001, 1", ["GO:1"]), ("0.001, 0.002", ["GO:1", "GO:2"])])
def test_tables_of_none_one_or_two_terms(tmp_path, pvalues, terms):
    text = SCRIPT.read_text()
    functions = "".join(re.search(rf"^{name}<-function.*?^}}\n", text, re.S | re.M).group(0)
                        for name in ("go_prefix", "getGO"))
    folder = tmp_path / "RNA" / "GO"
    folder.mkdir(parents=True)
    out = run_r(tmp_path, f'{TOPGO}\npvalues <- setNames(c({pvalues}), c("GO:1", "GO:2"))\noutput_dir <- "{tmp_path}"\n'
                          f'{functions}\ngetGO(factor(c(g1 = 1, g2 = 0)), data.frame(GID = "g1"), "BP", "UP_in_WT")')
    tables = {p.name.rsplit("_", 1)[1]: [line.split("\t") for line in p.read_text().splitlines()]
              for p in folder.iterdir()}
    if not terms:
        assert not tables and "enriched" in out
        return
    assert [row[0] for row in tables["GOs.txt"][1:]] == terms
    assert sorted(row[1] for row in tables["GIDs.txt"][1:]) == terms
    # the genes of the term that are in the list (g1), not all of the term's
    assert "g1" in tables["GOs.txt"][1] and not any("g2" in cell for row in tables["GOs.txt"][1:] for cell in row)


@pytest.mark.skipif(not _has_packages(), reason="no Rscript with dplyr and stringr")
@pytest.mark.parametrize("background,cleared", [
    ("RNA/DEG/counts__A__G.txt", ["UP_in_WT", "DOWN_in_WT", "UP_in_m-1", "DOWN_in_m-1"]),
    ("combined/bedfiles/G__all_genes.bed", ["mine"]), ("genes.txt", ["mine"])])
def test_no_file_of_an_earlier_run_is_left(tmp_path, background, cleared):
    """A run that finds no term writes nothing: what an earlier one of the same
    analysis found would read as its result. The files of other analyses,
    genomes and gene lists stay. A user's empty list then stops the job."""
    def files(name, prefix="A__G"):
        stem = f"topGO__{prefix}__{name}__"
        return [f"RNA/GO/{stem}{ont}_{kind}.txt" for ont in ("BP", "MF") for kind in ("GOs", "GIDs")] \
            + [f"RNA/plots/{stem}{ont}_treemap.pdf" for ont in ("BP", "MF")]
    names = ["UP_in_WT", "DOWN_in_WT", "UP_in_m-1", "DOWN_in_m-1", "mine", "mine2"]
    kept = files("UP_in_WT", "A2__G") + files("mine", "A__G2") + [f for n in names if n not in cleared for f in files(n)]
    for path in [*(f for n in cleared for f in files(n)), *kept, background]:
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).write_text("")
    if background.endswith(".bed"):
        (tmp_path / background).write_text("Chr1\t1\t5\tID=g1\t.\t+\nChr1\t7\t9\tID=g2\t.\t+\n")
    else:   # counts of two samples, or a list of genes
        (tmp_path / background).write_text("GID\tWT__rep1\tWT__rep2\tm-1__rep1\ng1\t5\t5\t5\ng2\t5\t5\t5\n")
    target = tmp_path / "target.txt"
    target.write_text("GID\tSample\tDEG\n")
    text = SCRIPT.read_text()
    functions = "".join(re.search(rf"^{name}<-function.*?^}}\n", text, re.S | re.M).group(0)
                        for name in ("go_prefix", "clearGO", "go_on_target_list"))
    branches = text[text.index("if (startsWith(backgroundfile"):]
    script = tmp_path / "branches.R"
    script.write_text(f'''suppressMessages({{library(dplyr); library(stringr)}}); source("{GENE_LIST}")
analysisname <- "A"; refgenome <- "G"; targetname <- "mine"; output_dir <- "{tmp_path}"
targetfile <- "{target}"; backgroundfile <- "{tmp_path / background}"
cpm <- function(x) x
getGO <- function(...) stop("no gene to look at")
{functions}{branches}''')
    proc = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    if "counts__" in background:
        assert proc.returncode == 0, proc.stderr
    else:
        assert proc.returncode != 0 and "has no gene" in proc.stderr
    left = {str(p.relative_to(tmp_path)) for d in ("GO", "plots") for p in (tmp_path / "RNA" / d).iterdir()}
    assert left == set(kept)


def _problem(tmp_path, target, background):
    code = (f'source("{GENE_LIST}"); p<-target_list_problem(c({", ".join(repr(g) for g in target)}), '
            f'c({", ".join(repr(g) for g in background)}), "mine.txt", "all_genes.bed"); '
            'cat(if (is.null(p)) "OK" else p)')
    script = tmp_path / "problem.R"
    script.write_text(code)
    proc = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript")
@pytest.mark.parametrize("target, background, words", [
    ([], ["g1", "g2"], ["mine.txt", "has no gene"]),
    (["g1"], [], ["The background all_genes.bed has no gene"]),
    (["AT1", "AT2", "AT3"], ["g1", "g2", "g3"],
     ["No gene of mine.txt", "AT1, AT2, ...", "all_genes.bed", "g1, g2, ...", "annotation"]),
    (["g1", "g2", "x"], ["g1", "g2"], ["Every gene of the background", "--background"]),
])
def test_a_list_that_cannot_be_tested_is_named(tmp_path, target, background, words):
    """A list topGO can't test (no gene of the background, or every one) is one
    line naming both files; before, the job ended with no result and no error."""
    out = _problem(tmp_path, target, background)
    for word in words:
        assert word in out


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript")
def test_a_list_with_some_unknown_genes_is_tested(tmp_path):
    assert _problem(tmp_path, ["g1", "unknown"], ["g1", "g2", "g3"]) == "OK"


def test_user_lists_stop_on_a_problem():
    """Both branches of a user's list go through go_on_target_list, which stops
    the job; only the per-sample DEG lists of a full run may be empty."""
    text = SCRIPT.read_text()
    user = text[text.index('} else if (startsWith(backgroundfile, paste0(output_dir,"/combined/bedfiles/"))) {'):]
    assert user.count("go_on_target_list(allGenes)") == 2
    assert "Target genes empty" not in user
    fn = re.search(r"go_on_target_list<-function.*?\n}\n", text, re.S).group(0)
    assert "stop(problem, call. = FALSE)" in fn
