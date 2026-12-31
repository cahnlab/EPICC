#!/usr/bin/env bash
# Shift ATAC-seq alignments onto the Tn5 cut sites: +4 bp for the 5' end of a
# read on the plus strand, -5 bp for one on the minus strand.
#
# Usage: atac_shift.sh IN.bam OUT.bam SORT_PREFIX [THREADS]
#
# Pairs go through deeptools' alignmentSieve --ATACshift, which writes
# properly paired reads only. Single-end reads are shifted here the same way:
# the 5' end moves, the 3' end stays, and the record keeps no sequence. A
# merged sample may hold both kinds. IN.bam must be indexed; OUT.bam is sorted
# by coordinate and indexed. Used by atac_shift_bam and track_coverage.
set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: $0 IN.bam OUT.bam SORT_PREFIX [THREADS]" >&2
    exit 2
fi
in=$1
out=$2
prefix=$3
threads=${4:-1}

{
    samtools view -H "$in"
    # one thread: with more, its output to stdout is not safe
    alignmentSieve --ATACshift -b "$in" -p 1 -o /dev/stdout | samtools view -
    # -F 5: mapped reads that are not one of a pair
    samtools view -F 5 "$in" | awk -F'\t' -v OFS='\t' '
        {
            span = 0
            cigar = $6
            while (match(cigar, /^[0-9]+[MIDNSHP=X]/)) {
                n = substr(cigar, 1, RLENGTH - 1)
                if (index("MDN=X", substr(cigar, RLENGTH, 1))) span += n
                cigar = substr(cigar, RLENGTH + 1)
            }
            if (int($2 / 16) % 2) span -= 5
            else { $4 += 4; span -= 4 }
            if (span > 0) print $1, $2, $3, $4, $5, span "M", "*", 0, 0, "*", "*"
        }'
} | samtools sort -@ "$threads" -T "$prefix" -o "$out" -
samtools index -c -@ "$threads" "$out"
n=$(samtools view -c -@ "$threads" "$out")
printf "Shifted %s alignments\n" "$n"
if (( n == 0 )); then
    echo "[X] $in has no single-end read and no proper pair to shift" >&2
    exit 1
fi
