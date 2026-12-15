# Mapping and coverage summary of one mC sample, from its CX report on stdin:
# a header line and one row, the per-sample file prepping_mapping_stats
# gathers (columns 1-9 for every env, 14-15 too for mC). The header is the
# same for every sample, so the rows can be gathered under it.
#
# Variables (awk -v):
#   mode     bisulfite or dmc
#   l t s r g  group, levels, sample type (Assay), replicate, genome
#   x y z u  reads: total, passing filtering, all mapped, uniquely mapped
#            (dmc: y is unused, every read passes; x empty when the sample
#            came as a bedMethyl, which holds no read counts; bisulfite: x
#            and y empty for a BAM imported under aligned_bams, which holds
#            mapped reads only)
#   gs       dmc only: genome size, the denominator of its coverage columns
#   name     the sample, for the warning
#   method   the words before the control names in False_positive_source
#            ("bisulfite non-conversion rate from", ...)
# Environment:
#   MC_CONTROLS  the conversion-control chromosomes (genomes.<G>.
#            conversion_control_chroms), separated by spaces. Read from the
#            environment because awk -v would process backslash escapes.
#            Matched exactly against column 1: an array lookup, no regex.
#
# False_positive_rate (column 14): methylated calls over all calls on the
# control chromosomes, in percent. False_positive_source (column 15) says how
# it was measured and on which of them: "<method> <names with calls>".
# With no call on any of them it is NA and the source "not applicable"; a
# warning goes to stderr only when chromosomes were listed (none of them in
# the reference, or none covered), the default list included, so a genome
# without a plastid warns until its entry says []. None listed, as for dmC
# without the key or a genome set to [], is a choice and stays quiet.
#
# Bisulfite coverage columns are over every cytosine of the report (Bismark
# lists all of them, covered or not); dmc ones over CG calls and the genome
# size, as a dmC report holds covered positions only.
#
# A ratio whose denominator is 0 (no read, no covered cytosine, an empty
# report, an empty genome size) is written as 0, never divided: gawk stops on
# a division by zero and mawk writes inf or nan.

function ratio(num, den) { return den > 0 ? num / den : 0 }

BEGIN {
    OFS = "\t"
    nctrl = split(ENVIRON["MC_CONTROLS"], ctrl_list, " ")
    for (k = 1; k <= nctrl; k++) ctrl[ctrl_list[k]] = 1
}

{
    cov = $4 + $5
    if ($1 in ctrl) { meth += $4; calls += cov; if (cov > 0) seen[$1] = 1 }
    if (mode == "dmc") {
        if ($6 == "CG") { sites += 1; total += cov; if (cov >= 3) sites3 += 1 }
    } else {
        a += 1; i += cov
        if (cov > 0) { c += 1; d += cov }
        if (cov > 2) e += 1
    }
}

END {
    found = ""
    for (k = 1; k <= nctrl; k++)
        if (ctrl_list[k] in seen) found = found (found == "" ? "" : ",") ctrl_list[k]
    if (calls > 0) {
        rate = meth / calls * 100
        desc = method " " found
    } else {
        rate = "NA"
        desc = "not applicable"
        if (nctrl > 0) {
            listed = ""
            for (k = 1; k <= nctrl; k++) listed = listed (k > 1 ? ", " : "") ctrl_list[k]
            print "WARNING: no conversion control found for " name ": none of the " \
                  "conversion-control chromosomes of genomes." g ".conversion_control_chroms (" \
                  listed ") has a call in the CX report. False_positive_rate is NA. For a " \
                  "genome with no conversion control, set it to [] to silence this." > "/dev/stderr"
        }
    }

    print "Group", "Levels", "Sample", "Rep", "Reference_genome", "Total_reads", \
          "Passing_filtering", "All_mapped_reads", "Uniquely_mapped_reads", \
          "Percentage_covered", "Percentage_covered_min3reads", "Average_coverage_all", \
          "Average_coverage_covered", "False_positive_rate", "False_positive_source"

    if (mode == "dmc") {
        cols = sprintf("%.4f\t%.4f\t%.4f\t%.4f", ratio(sites, gs) * 100,
                       ratio(sites3, gs) * 100, ratio(total, gs), ratio(total, sites))
        if (x == "") {
            reads = "NA\tNA\tNA\tNA"
        } else {
            reads = sprintf("%s\t%s (100.00%%)\t%s (%.2f%%)\t%s (%.2f%%)", x, x,
                            z, ratio(z, x) * 100, u, ratio(u, x) * 100)
        }
        print l, t, s, r, g, reads, cols, rate, desc
    } else {
        if (x == "") {
            reads = "NA\tNA\t" z "\t" u
        } else {
            reads = x "\t" y " (" ratio(y, x) * 100 "%)\t" z " (" ratio(z, x) * 100 "%)\t" \
                    u " (" ratio(u, x) * 100 "%)"
        }
        print l, t, s, r, g, reads, ratio(c, a) * 100, ratio(e, a) * 100, \
              ratio(i, a), ratio(d, c), rate, desc
    }
}
