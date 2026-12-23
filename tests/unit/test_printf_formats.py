"""No shell of a rule puts text a user gives in the format of printf: a `%` in
it (`My%20TEs.bed`) is a wrong format, on which printf returns 1 and the job
stops. printf "...%s\\n" "$text" is the way.

Names are fine: they hold letters, digits, '.', '-' and '_' only."""

import re
from pathlib import Path

RULES = Path(__file__).resolve().parents[2] / "workflow" / "rules"

# What a format may hold: names, words of a menu, numbers, coordinates and
# files of the results or genome folder, whose paths take no %.
ALLOWED = set("""aligner analysis_name binsize c caller chr context contexts differ end env extra_header
    file_type filelist2 genome gff idr inputname ipname key layout matrix merged min_region_size n_ref
    ncbi_taxid ncols paired1 paired2 path peak_file peakfiles peaktype pseudos ref_genome regionID regions
    rep1_sid rep2_sid rfam_release sample1 sample2 sample_name scales selected shared size sname star_idx
    start strand target_name tempvalues ymax ymin""".split())


def formats():
    for smk in sorted(RULES.glob("*.smk")):
        text = smk.read_text()
        for m in re.finditer(r'printf "((?:[^"\\]|\\.)*)"', text):
            yield f"{smk.name}:{text.count(chr(10), 0, m.start()) + 1}", m.group(1)


def test_formats_hold_no_text_of_the_user():
    seen, wrong = 0, []
    for where, fmt in formats():
        seen += 1
        used = re.findall(r"\$\{\{#?(\w+)|\$(\w+)|(?<!\{)\{(\w+(?:\.\w+)?)", fmt)
        for word in (next(filter(None, u)) for u in used):
            if word.split(".")[-1] not in ALLOWED:
                wrong.append(f"{where}: {word} in {fmt[:80]!r}")
    assert seen > 100
    assert not wrong, "\n".join(wrong)
