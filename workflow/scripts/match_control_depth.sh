#!/usr/bin/env bash
# Sample a control BAM down to the depth of an IP BAM.
#
# Usage: match_control_depth.sh IP.bam CONTROL.bam OUT.bam SEED [THREADS]
#
# Both files are counted as MACS2 counts tags: one per fragment, i.e. every
# single-end read and the first mate of each pair (mapped primary
# alignments, samtools view -F 0x984). That is MACS2's tag count in BAM
# mode, which skips second mates, and its fragment count in BAMPE mode, so
# it holds for single-end, paired-end and a merged sample of both layouts,
# where IP and control may hold different shares of paired-end reads. The
# control is sampled with samtools' read-name hash (--subsample), which
# keeps both mates of a pair together, so the output holds about as many
# fragments as the IP. A control with no more fragments than the IP is used
# whole (a hard link, or a copy across file
# systems). Used by matching_pseudo_replicate_control (pseudorep_control:
# matched) to give each pseudo-replicate call a control of its own depth.
set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: $0 IP.bam CONTROL.bam OUT.bam SEED [THREADS]" >&2
    exit 2
fi
ip=$1
ctrl=$2
out=$3
seed=$4
threads=${5:-1}

count_reads() {
    samtools view -c -F 0x984 -@ "$threads" "$1"
}

n_ip=$(count_reads "$ip")
n_ctrl=$(count_reads "$ctrl")
printf "IP %s: %s fragments\nControl %s: %s fragments\n" "$ip" "$n_ip" "$ctrl" "$n_ctrl"

rm -f "$out"
if (( n_ip == 0 )); then
    echo "[X] $ip has no mapped fragments: there is nothing to match the control to" >&2
    exit 1
fi
if (( n_ctrl <= n_ip )); then
    printf "The control has no more fragments than the IP: using all of it\n"
    ln "$ctrl" "$out" 2>/dev/null || cp "$ctrl" "$out"
    exit 0
fi

frac=$(awk -v a="$n_ip" -v b="$n_ctrl" 'BEGIN { printf "%.10f", a / b }')
printf "Sampling a fraction %s of the control (seed %s)\n" "$frac" "$seed"
samtools view -b -@ "$threads" --subsample "$frac" --subsample-seed "$seed" \
    -o "$out" "$ctrl"
printf "Sampled control: %s fragments\n" "$(count_reads "$out")"
