"""Sheets, region files and genome entries as people write them: planned right,
or stopped at the start with a message of its own, no code lines around it."""

import gzip
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None,
                                reason="snakemake not on PATH")

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "tests" / "integration" / "data"
HEADER = "Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\tPeak_type\n"
ROWS = ("RNAseq\tToy\tgenotype:WT\trep1\tSRR1\tSE\t\t\t\n", "RNAseq\tToy\tgenotype:WT\trep2\tSRR2\tSE\t\t\t\n",
        "RNAseq\tToy\tgenotype:mut\trep1\tSRR3\tSE\t\t\t\n", "RNAseq\tToy\tgenotype:mut\trep2\tSRR4\tSE\t\t\t\n")


def epicc(tmp_path, command, *args, sheet=HEADER + "".join(ROWS), genome=""):
    samples, options = tmp_path / "s.tsv", tmp_path / "o.yaml"
    samples.write_text(sheet)
    options.write_text(f"genomes:\n  Toy:\n    fasta_file: {DATA}/mock_inputs/structural_rnas.fa\n"
                       f"    gff_file: {DATA}/mock_inputs/test_genome.gff3\n{genome}")
    proc = subprocess.run(
        ["./epicc", command, "--samples", str(samples), "--options", str(options),
         "--output-dir", str(tmp_path / "results"), "--genome-dir", str(tmp_path / "genomes"),
         "--registration", "off", *args, "--", "--nolock"],
        cwd=REPO, capture_output=True, text=True, timeout=180)
    return proc.returncode, proc.stdout + proc.stderr


def output(tmp_path, kind, target, *args, **kwargs):
    return epicc(tmp_path, "output", "--plot-type", kind, "--input-file", str(target), "--ref-genome", "Toy",
                 "--dry-run", *args, **kwargs)


def test_spaces_around_the_cells(tmp_path):
    padded = "".join("\t".join(f" {cell} " for cell in line.split("\t")) + "\n"
                     for line in (HEADER + "".join(ROWS)).splitlines())
    code, said = epicc(tmp_path, "validate", sheet=padded)
    assert code == 0, said


def test_errors_of_the_sheet_come_alone(tmp_path):
    """Every one, by the row's place in the sheet, without code around them."""
    code, said = epicc(tmp_path, "validate", sheet=HEADER + ROWS[2].replace("\tSE\t", "\tpe\t") + ROWS[0]
                       + "dmC\tToy\tgenotype:WT\trep1\tSRR9\tSE\t\t\t\n")
    assert code != 0
    assert "[X] Row #1 'mut_RNA_rep1': Read_layout must be one of SE, PE, got 'pe'" in said
    assert "[X] Row #3 'WT_dmC_rep1': Read_files 'SRR9' must be a BAM with modified bases" in said
    assert "ValueError" not in said and "Traceback" not in said and 'File "' not in said


@pytest.mark.parametrize("name,text,lines", [
    ("loci.bed", "# mine\n\nchr1\t1\t900\tmy gene\t10\nchr1\t100\t500\tB\t10\n", [3, 4]),
    ("loci.bed.gz", "chr1\t1\t900\tA\t10\n", [1])])
def test_browser_regions(tmp_path, name, text, lines):
    target = tmp_path / name
    with (gzip.open if name.endswith(".gz") else open)(target, "wt") as fh:
        fh.write(text)
    code, said = output(tmp_path, "browser", target, "--env", "all", "--plot-label", "mine")
    assert code == 0, said
    assert sorted({int(n) for n in re.findall(r"single_browser__mine__line(\d+)__", said)}) == lines


def test_go_on_a_genome_without_its_settings(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("g1\n")
    code, said = output(tmp_path, "go", genes)
    assert code != 0
    assert ("a GO analysis on Toy needs genus, species, gaf_file, gene_info_file: add them under genomes: Toy: "
            "in the options file.") in said
    assert "KeyError" not in said
    code, said = output(tmp_path, "go", genes, genome="    genus: Toyus\n    species: minimus\n"
                        f"    gaf_file: {genes}\n    gene_info_file: {genes}\n")
    assert code == 0, said
