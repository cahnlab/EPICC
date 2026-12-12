"""R_gene_expression_rpkm.R (rule gather_gene_expression_rpkm) and
R_call_DEGs.R / R_call_srna_DEGs.R's counts-column selection, on tiny
synthetic tables shaped as prep_files_for_DEGs writes them (deg_inputs.py).

The scripts need R with the RNA env's packages; each test skips, naming what
is missing."""

import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
RULES = REPO / "workflow" / "rules"
RPKM_SCRIPT = SCRIPTS / "R_gene_expression_rpkm.R"
DEG_SCRIPT = SCRIPTS / "R_call_DEGs.R"
SRNA_DEG_SCRIPT = SCRIPTS / "R_call_srna_DEGs.R"

RSCRIPT = shutil.which("Rscript")
RPKM_PACKAGES = ["edgeR", "ggplot2"]  # deg_common.R
DEG_PACKAGES = ["limma", "edgeR", "dplyr", "tidyr", "stringr", "gplots",
                "RColorBrewer", "ggplot2"]


def _need(packages):
    if RSCRIPT is None:
        pytest.skip("needs Rscript")
    code = ("for (p in commandArgs(TRUE)) "
            "if (!requireNamespace(p, quietly = TRUE)) cat(p, '\\n')")
    missing = subprocess.run([RSCRIPT, "-e", code, *packages],
                             capture_output=True, text=True).stdout.split()
    if missing:
        pytest.skip("needs R packages: " + ", ".join(missing))


def _rule(path, name):
    return path.read_text().split(f"rule {name}:")[1].split("\nrule ")[0]


# --- rules -------------------------------------------------------------------

def test_rpkm_rule_reads_the_genes_table():
    rule = _rule(RULES / "RNAseq.smk", "gather_gene_expression_rpkm")
    assert 'genes = f"{RESULTS_DIR}/RNA/DEG/genes__{{analysis_name}}__{{ref_genome}}.txt"' in rule
    assert '"{input.counts}" "{input.samples}" "{input.genes}" "{output.rpkm}"' in rule
    assert "all_genes.bed" not in rule and ".gtf" not in rule


def test_deg_rule_reads_the_genes_table():
    rule = _rule(RULES / "RNAseq.smk", "call_all_DEGs")
    assert '"{params.ref_genome}" "{input.genes}" "{config[output_dir]}"' in rule
    assert "all_genes.bed" not in rule


# --- RPKM --------------------------------------------------------------------

GENE_LEN = {"g1": 200, "g2": 1000, "NA": 500}  # NA: an ID, not a missing value

# Sample WT's name is part of WT_leaf's: the columns must be matched exactly.
# The file's column order differs from the samples table's.
COUNTS = {
    "WT_leaf__rep1": {"g1": 10, "g2": 10, "NA": 980},
    "WT__rep2": {"g1": 300, "g2": 1000, "NA": 700},
    "WT__rep1": {"g1": 100, "g2": 500, "NA": 400},
}
SUMMARY_ROWS = {"N_noFeature": 5000, "N_multimapping": 7000, "N_ambiguous": 30}
TARGETS = [("WT__rep1", "WT"), ("WT__rep2", "WT"), ("WT_leaf__rep1", "WT_leaf")]


def _write_inputs(tmp_path, counts=COUNTS, targets=TARGETS, lengths=GENE_LEN):
    reps = list(counts)
    genes = list(next(iter(counts.values())))
    lines = ["\t".join(["GID", *reps])]
    lines += ["\t".join([k, *[str(v)] * len(reps)]) for k, v in SUMMARY_ROWS.items()]
    lines += ["\t".join([g, *[str(counts[r][g]) for r in reps]]) for g in genes]
    (tmp_path / "counts.txt").write_text("\n".join(lines) + "\n")
    (tmp_path / "samples.txt").write_text(
        "Replicate\tSample\tColor\n" + "".join(f"{r}\t{s}\t1\n" for r, s in targets))
    (tmp_path / "genes.txt").write_text(
        "GID\tChr\tStart\tStop\tStrand\tLength\n"
        + "".join(f"{g}\tchr1\t{i * 10000}\t{i * 10000 + 5000}\t+\t{n}\n"
                  for i, (g, n) in enumerate(lengths.items())))
    return [str(tmp_path / f) for f in ("counts.txt", "samples.txt", "genes.txt")]


def _run_rpkm(tmp_path, **kw):
    _need(RPKM_PACKAGES)
    out = tmp_path / "genes_rpkm.txt"
    res = subprocess.run([RSCRIPT, str(RPKM_SCRIPT), *_write_inputs(tmp_path, **kw), str(out)],
                         capture_output=True, text=True)
    return res, out


def _expected_rpkm():
    rpkm = {}
    for rep, c in COUNTS.items():
        lib = sum(c.values())
        rpkm[rep] = {g: n / (GENE_LEN[g] / 1e3) / (lib / 1e6) for g, n in c.items()}
    exp = {}
    for sample in dict.fromkeys(s for _, s in TARGETS):
        reps = [r for r, s in TARGETS if s == sample]
        for g in GENE_LEN:
            exp[(g, sample)] = sum(rpkm[r][g] for r in reps) / len(reps)
    return exp


def test_rpkm_values(tmp_path):
    res, out = _run_rpkm(tmp_path)
    assert res.returncode == 0, res.stderr
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == ["GID", "Sample", "RPKM"]
    got = {}
    for line in lines[1:]:
        gid, sample, value = line.split("\t")
        got[(gid, sample)] = float(value)
    exp = _expected_rpkm()
    assert set(got) == set(exp)  # no N_ rows, both samples, every gene
    for k, v in exp.items():
        assert got[k] == pytest.approx(v, rel=1e-6), k
    # Per-replicate RPKM, then the mean: WT g1 is (500000 + 750000) / 2, where
    # mean-then-divide on the mean library size would give 666667.
    assert got[("g1", "WT")] == pytest.approx(625000)


def test_rpkm_missing_replicate_column(tmp_path):
    res, out = _run_rpkm(tmp_path, targets=TARGETS + [("WT__rep3", "WT")])
    assert res.returncode != 0
    assert "no counts column for replicate(s): WT__rep3" in res.stderr
    assert not out.exists()


def test_rpkm_gene_missing_from_genes_table(tmp_path):
    res, _ = _run_rpkm(tmp_path, lengths={"g1": 200, "NA": 500})
    assert res.returncode != 0
    assert "1 counted gene(s) missing from the genes table, e.g. g2" in res.stderr


def test_rpkm_empty_library(tmp_path):
    counts = dict(COUNTS)
    counts["WT__rep2"] = {g: 0 for g in GENE_LEN}
    res, _ = _run_rpkm(tmp_path, counts=counts)
    assert res.returncode != 0
    assert "no reads assigned to any gene in: WT__rep2" in res.stderr


# --- DEG scripts: counts columns by replicate name ---------------------------

def _deg_counts(n_genes, id_prefix):
    """mut's libraries first in the file, the samples table lists WT's first.
    Groups taken by position would call the first 20 features up in WT."""
    reps = ["mut__rep1", "mut__rep2", "mut__rep3", "WT__rep1", "WT__rep2", "WT__rep3"]
    rows = []
    for i in range(1, n_genes + 1):
        base = 200 + (i * 37) % 400
        row = []
        for k, rep in enumerate(reps):
            wobble = 1 + 0.08 * ((i + 3 * k) % 5 - 2)
            fold = 10 if (rep.startswith("mut") and i <= 20) else 1
            row.append(str(round(base * wobble * fold)))
        rows.append("\t".join([f"{id_prefix}{i}", *row]))
    return reps, rows


SAMPLES = ("Replicate\tSample\tColor\n"
           + "".join(f"WT__rep{k}\tWT\t1\n" for k in (1, 2, 3))
           + "".join(f"mut__rep{k}\tmut\t2\n" for k in (1, 2, 3)))


def _logfc(path, id_col):
    rows = path.read_text().splitlines()
    head = rows[0].split("\t")
    return {r.split("\t")[head.index(id_col)]: float(r.split("\t")[head.index("logFC")])
            for r in rows[1:]}


def test_deg_columns_by_replicate_name(tmp_path):
    _need(DEG_PACKAGES)
    reps, rows = _deg_counts(200, "g")
    (tmp_path / "counts.txt").write_text(
        "\n".join(["\t".join(["GID", *reps]), "\t".join(["N_noFeature", *["9"] * 6]), *rows]) + "\n")
    (tmp_path / "samples.txt").write_text(SAMPLES)
    (tmp_path / "genes.txt").write_text(
        "GID\tChr\tStart\tStop\tStrand\tLength\n"
        + "".join(f"g{i}\tchr1\t{i * 1000}\t{i * 1000 + 500}\t+\t500\n" for i in range(1, 201)))
    out = tmp_path / "out"
    for d in ("RNA/DEG", "RNA/plots", "combined/plots"):
        (out / d).mkdir(parents=True)
    res = subprocess.run(
        [RSCRIPT, str(DEG_SCRIPT), str(tmp_path / "counts.txt"), str(tmp_path / "samples.txt"),
         "test", "G", str(tmp_path / "genes.txt"), str(out), "qlf", "0.05", "1", "2"],
        capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-3000:]
    fc_file = out / "RNA/DEG/FC_test__G__WT_vs_mut.txt"
    logfc = _logfc(fc_file, "GID")
    assert len(logfc) == 200  # every tested gene has its coordinates
    assert all(logfc[f"g{i}"] < -2 for i in range(1, 21))
    assert all(abs(logfc[g]) < 1 for g in logfc if int(g[1:]) > 20)
    head = fc_file.read_text().splitlines()[0].split("\t")
    assert head[:6] == ["Chr", "Start", "Stop", "GID", "logFC", "Strand"]


def test_srna_deg_columns_by_replicate_name(tmp_path):
    _need(DEG_PACKAGES)
    reps, rows = _deg_counts(200, "Cl_")
    (tmp_path / "counts.txt").write_text("\n".join(["\t".join(["Name", *reps]), *rows]) + "\n")
    (tmp_path / "samples.txt").write_text(SAMPLES)
    (tmp_path / "Results.txt").write_text(
        "Locus\tName\n" + "".join(f"chr1:{i}-{i + 50}\tCl_{i}\n" for i in range(1, 201)))
    out = tmp_path / "out"
    cluster_dir = out / "sRNA/clusters/test__G__on_t"
    for d in (cluster_dir, out / "sRNA/plots", out / "sRNA/reports", out / "combined/plots"):
        d.mkdir(parents=True)
    res = subprocess.run(
        [RSCRIPT, str(SRNA_DEG_SCRIPT), str(tmp_path / "counts.txt"), str(tmp_path / "samples.txt"),
         "test", "G", "t", str(tmp_path / "Results.txt"), str(out), str(tmp_path / "genomes"),
         "qlf", "0.05", "1", "2"],
        capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-3000:]
    logfc = _logfc(cluster_dir / "FC_WT_vs_mut.txt", "Name")
    assert all(logfc[f"Cl_{i}"] < -2 for i in range(1, 21))


@pytest.mark.parametrize("script", [DEG_SCRIPT, SRNA_DEG_SCRIPT], ids=["RNA", "sRNA"])
def test_deg_missing_replicate_column(tmp_path, script):
    _need(DEG_PACKAGES)
    idcol = "GID" if script == DEG_SCRIPT else "Name"
    (tmp_path / "counts.txt").write_text(f"{idcol}\tWT__rep1\nf1\t5\n")
    (tmp_path / "samples.txt").write_text("Replicate\tSample\tColor\nWT__rep1\tWT\t1\nWT__rep2\tWT\t1\n")
    extra = ["t", str(tmp_path / "x"), str(tmp_path), str(tmp_path)] if script == SRNA_DEG_SCRIPT \
        else [str(tmp_path / "x"), str(tmp_path)]
    res = subprocess.run(
        [RSCRIPT, str(script), str(tmp_path / "counts.txt"), str(tmp_path / "samples.txt"),
         "test", "G", *extra, "qlf", "0.05", "1", "2"],
        capture_output=True, text=True)
    assert res.returncode != 0
    assert "no counts column for replicate(s): WT__rep2" in res.stderr
