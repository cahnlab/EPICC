# Mapping and coverage summary of one mC sample, from its CX report on stdin:
# a header line and one row, the per-sample file prepping_mapping_stats
# gathers (it reads columns 1-9).
#
# Variables (awk -v):
#   mode     bisulfite or dmc
#   l t s r g  group, levels, sample type (Assay), replicate, genome
#   x y z u  reads: total, passing filtering, all mapped, uniquely mapped
#            (dmc: y is unused, every read passes; x empty when the sample
#            came as a bedMethyl, which holds no read counts)
#   gs       dmc only: genome size, the denominator of its coverage columns
#   name     the sample, for the warning
#   method   the words before the control names in the False_positive_rate
#            header ("non-conversion rate from", ...)
# Environment:
#   MC_CONTROLS  the conversion-control chromosomes (genomes.<G>.
#            conversion_control_chroms), separated by spaces. Read from the
#            environment because awk -v would process backslash escapes.
#            Matched exactly against column 1: an array lookup, no regex.
#
# False_positive_rate: methylated calls over all calls on the control
# chromosomes, in percent. When no listed chromosome has a call (absent from
# the reference, uncovered, or none listed) it is NA, the header says
# "not applicable", and a warning goes to stderr.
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
        listed = ""
        for (k = 1; k <= nctrl; k++) listed = listed (k > 1 ? ", " : "") ctrl_list[k]
        if (nctrl == 0)
            why = "none is listed in genomes." g ".conversion_control_chroms; list the " \
                  "unmethylated chromosomes there (a plastid, a lambda or pUC spike-in) to estimate it"
        else
            why = "none of the conversion-control chromosomes of genomes." g \
                  ".conversion_control_chroms (" listed ") has a call in the CX report"
        print "WARNING: no conversion control found for " name ": " why \
              ". False_positive_rate is NA." > "/dev/stderr"
    }

    print "Group", "Levels", "Sample", "Rep", "Reference_genome", "Total_reads", \
          "Passing_filtering", "All_mapped_reads", "Uniquely_mapped_reads", \
          "Percentage_covered", "Percentage_covered_min3reads", "Average_coverage_all", \
          "Average_coverage_covered", "False_positive_rate(" desc ")"

    if (mode == "dmc") {
        cols = sprintf("%.4f\t%.4f\t%.4f\t%.4f", ratio(sites, gs) * 100,
                       ratio(sites3, gs) * 100, ratio(total, gs), ratio(total, sites))
        if (x == "") {
            reads = "NA\tNA\tNA\tNA"
        } else {
            reads = sprintf("%s\t%s (100.00%%)\t%s (%.2f%%)\t%s (%.2f%%)", x, x,
                            z, ratio(z, x) * 100, u, ratio(u, x) * 100)
        }
        print l, t, s, r, g, reads, cols, rate
    } else {
        print l, t, s, r, g, x, y " (" ratio(y, x) * 100 "%)", z " (" ratio(z, x) * 100 "%)", \
              u " (" ratio(u, x) * 100 "%)", ratio(c, a) * 100, ratio(e, a) * 100, \
              ratio(i, a), ratio(d, c), rate
    }
}
