#!/usr/bin/env bash
# Trim one sample's reads with fastp.
#
#   trim_reads.sh LAYOUT TRIMMED THREADS ADAPTER1 ADAPTER2 QUALITY MIN_LENGTH TRIM_FRONT \
#                 JSON HTML IN1 OUT1 [IN2 OUT2]
#
# LAYOUT is PE or SE (ADAPTER2, IN2 and OUT2 are PE only; pass "auto" for an
# SE ADAPTER2). TRIMMED "True" means Read_files are already trimmed: the reads
# are copied and the JSON is "{}". An adapter of "auto" leaves it to fastp.
set -euo pipefail

layout=$1 trimmed=$2 threads=$3 adapter1=$4 adapter2=$5 quality=$6 min_length=$7
trim_front=$8 json=$9 html=${10} in1=${11} out1=${12} in2=${13:-} out2=${14:-}

if [[ "$trimmed" == "True" ]]; then
    printf "\nReads are already trimmed\n"
    cp "$in1" "$out1"
    [[ "$layout" == PE ]] && cp "$in2" "$out2"
    printf '{}' > "$json"
    touch "$html"
    exit 0
fi

printf "\nTrimming adapters with fastp version:\n"
fastp --version 2>&1

args=()
[[ "$adapter1" != auto ]] && args+=(--adapter_sequence "$adapter1")
if [[ "$layout" == PE ]]; then
    [[ "$adapter2" != auto ]] && args+=(--adapter_sequence_r2 "$adapter2")
    [[ "$trim_front" -gt 0 ]] && args+=(--trim_front1 "$trim_front" --trim_front2 "$trim_front")
    args+=(--detect_adapter_for_pe --in1 "$in1" --in2 "$in2" --out1 "$out1" --out2 "$out2")
else
    [[ "$trim_front" -gt 0 ]] && args+=(--trim_front1 "$trim_front")
    args+=(--in1 "$in1" --out1 "$out1")
fi

fastp --thread "$threads" \
    --cut_tail --cut_tail_mean_quality "$quality" \
    --length_required "$min_length" \
    "${args[@]}" \
    --json "$json" --html "$html"
