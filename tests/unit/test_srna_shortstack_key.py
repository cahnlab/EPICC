"""ShortStack over every sRNA library of a genome is keyed on the genome, the
target and the set of libraries, not on the analysis name: a new analysis
name over the same libraries (epicc output trying other DEG settings) reuses
the run, and a different set of libraries never overwrites another's."""

import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflow" / "rules" / "smallRNA.smk"
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from sample_sheet import sample_set_digest  # noqa: E402


def _rule(name):
    text = SMK.read_text()
    block = text[text.index(f"rule {name}:"):]
    return block[:block.index("\nrule ", 1)]


class TestDigest:
    def test_order_and_duplicates_do_not_matter(self):
        a = sample_set_digest(["WT_sRNA_rep1__G", "dcr1_sRNA_rep1__G", "WT_sRNA_rep1__G"])
        assert a == sample_set_digest(["dcr1_sRNA_rep1__G", "WT_sRNA_rep1__G"])
        assert re.fullmatch(r"[0-9a-f]{10}", a)

    def test_a_different_set_gets_a_different_key(self):
        base = ["WT_sRNA_rep1__G", "dcr1_sRNA_rep1__G"]
        assert sample_set_digest(base) != sample_set_digest(base + ["WT_sRNA_rep2__G"])
        assert sample_set_digest(base) != sample_set_digest(["WT_sRNA_rep1__H", "dcr1_sRNA_rep1__H"])

    def test_stable(self):
        # A changed digest would rerun every ShortStack target run.
        assert sample_set_digest(["a", "b"]) == "fcd127ffa1"


class TestRules:
    def test_shortstack_run_has_no_analysis_name(self):
        block = _rule("analyze_all_srna_samples_on_target_file")
        assert "analysis_name" not in block
        assert ('sRNA/shortstack/{{ref_genome}}__on_{{target_name}}__{{sample_set}}/Counts.txt'
                in block)
        assert 'sample_set = r"[0-9a-f]{10}"' in block

    def test_analysis_folder_is_a_copy(self):
        block = _rule("collect_srna_target_results")
        assert "shortstack_dir(wildcards.ref_genome, wildcards.target_name)" in block
        assert "sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/Counts.txt" in block
        assert "sRNA/clusters/{{analysis_name}}__{{ref_genome}}__on_{{target_name}}/Results.txt" in block

    def test_key_is_the_library_set(self):
        text = SMK.read_text()
        fn = text[text.index("def shortstack_dir("):]
        fn = fn[:fn.index("\ndef ", 1)]
        assert "sample_set_digest(srna_libraries(ref_genome))" in fn
        assert "analysis_name" not in fn.split('"""')[2]  # code, not docstring
