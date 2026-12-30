#!/usr/bin/env bash
# The read counts of a BAM used as it is, for its mapping-stats row:
#
#   bam_read_counts.sh BAM LAYOUT    ->    "TOTAL MAPPED MULTI"
#
# Reads are the BAM's primary records (secondary and supplementary records,
# 0x900, are copies of a read), fragments for PE (first mates, 0x40), unmapped
# ones included when the aligner kept them. MAPPED are those aligned; MULTI
# the reads (fragments) with a secondary alignment or an NH tag above 1, as
# aligners flag a read placed at several loci (a read without NH counts as
# placed once: bowtie2 and Bismark write none). Each is one pass over the BAM;
# the multi-mapped names are sorted on disk, under TMPDIR.
set -euo pipefail

bam=$1 layout=$2
first=()    # may stay empty: "${first[@]}" alone is then an error under set -u before bash 4.4
[[ "$layout" == PE ]] && first=(-f 0x40)
total=$(samtools view -c ${first[@]+"${first[@]}"} -F 0x900 "$bam")
mapped=$(samtools view -c ${first[@]+"${first[@]}"} -F 0x904 "$bam")
multi=$(samtools view -F 0x804 -e 'flag.secondary || [NH] > 1' "$bam" | cut -f1 \
        | LC_ALL=C sort -u -S 512M -T "${TMPDIR:-/tmp}" | wc -l)
echo "$total $mapped $multi"
