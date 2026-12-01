#!/usr/bin/env bash
# Fetch one sample's reads into gzipped FASTQ(s).
#
#   fetch_reads.sh LAYOUT SEQ_ID FASTQ_PATH THREADS SCRATCH ENA_SCRIPT LABEL OUT1 [OUT2]
#
# LAYOUT is PE (OUT1 = R1, OUT2 = R2) or SE (OUT1 = R0). SEQ_ID and FASTQ_PATH
# are the sample sheet's seq_id / fastq_path (sample_sheet.get_seq_id_and_path):
#   SRA       SEQ_ID = comma-separated accessions, FASTQ_PATH = "SRA"
#   URL       SEQ_ID = "URL", FASTQ_PATH = '+'-joined inputs (R1,R2 pairs if PE)
#   EXPLICIT  SEQ_ID = "EXPLICIT", FASTQ_PATH = '+'-joined local files
#   otherwise FASTQ_PATH is a directory searched for files naming SEQ_ID.
# SCRATCH holds per-accession SRA downloads (ENA, fasterq-dump); LABEL names
# the sample in messages. '+'-merged inputs are concatenated in order.
set -euo pipefail

layout=$1 seq_id=$2 fastq_path=$3 threads=$4 scratch=$5 ena_script=$6 label=$7 out1=$8
out2=${9:-}
mkdir -p "$scratch"

fetch_url() {  # fetch_url URL DEST
    curl --fail --show-error --location --max-redirs 5 \
         --retry 3 --connect-timeout 30 --max-time 7200 \
         --proto '=https,http' -o "$2" "$1"
}

gz_append() {  # gz_append SRC DEST: gzip members concatenate cleanly
    if [[ "$1" == *.gz ]]; then cat "$1" >> "$2"; else pigz -p "$threads" -c "$1" >> "$2"; fi
}

one() {  # one GLOB: the single file a glob names, or nothing
    local m=( $1 )
    [[ ${#m[@]} -eq 1 && -e "${m[0]}" ]] && printf '%s' "${m[0]}"
}

if [[ "$fastq_path" == "SRA" ]]; then
    numbers=${seq_id//,/ }
    ena_ok=true
    printf "Attempting ENA download for %s %s (%s)\n" "$layout" "$label" "$seq_id"
    for nb in $numbers; do
        if ! bash "$ena_script" "$nb" "$scratch" "$layout"; then ena_ok=false; break; fi
    done
    if [[ "$ena_ok" == true ]]; then
        if [[ "$layout" == PE ]]; then
            r1=() r2=()
            for nb in $numbers; do r1+=("$scratch/${nb}_1.fastq.gz"); r2+=("$scratch/${nb}_2.fastq.gz"); done
            cat "${r1[@]}" > "$out1"
            cat "${r2[@]}" > "$out2"
            rm -f "${r1[@]}" "${r2[@]}"
        else
            r0=()
            for nb in $numbers; do r0+=("$scratch/${nb}.fastq.gz"); done
            cat "${r0[@]}" > "$out1"
            rm -f "${r0[@]}"
        fi
        printf "ENA download complete for %s\n" "$label"
    else
        printf "ENA download failed, falling back to fasterq-dump for %s %s\n" "$layout" "$label"
        for nb in $numbers; do
            rm -f "$scratch/${nb}_1.fastq.gz" "$scratch/${nb}_2.fastq.gz" "$scratch/${nb}.fastq.gz"
        done
        r1=() r2=()
        for nb in $numbers; do
            fasterq-dump -e "$threads" --temp "${TMPDIR:-/tmp}" --outdir "$scratch" "$nb"
            # fasterq-dump writes <acc>_1/_2 for a paired run and <acc>.fastq
            # for a single-end one, so a Read_layout that contradicts the run
            # would otherwise concatenate missing files into empty outputs.
            if [[ "$layout" == PE ]]; then
                if [[ ! -s "$scratch/${nb}_1.fastq" || ! -s "$scratch/${nb}_2.fastq" ]]; then
                    if [[ -s "$scratch/${nb}.fastq" ]]; then
                        printf "ERROR: %s is a single-end run but %s is declared PE.\n" "$nb" "$label"
                        printf "Set Read_layout to SE for this sample, or use a PE accession.\n"
                        rm -f "$scratch/${nb}.fastq"
                    else
                        printf "ERROR: fasterq-dump produced no paired reads for %s.\n" "$nb"
                    fi
                    exit 1
                fi
                r1+=("$scratch/${nb}_1.fastq"); r2+=("$scratch/${nb}_2.fastq")
            else
                if [[ ! -s "$scratch/${nb}.fastq" ]]; then
                    if [[ -s "$scratch/${nb}_1.fastq" ]]; then
                        printf "ERROR: %s is a paired-end run but %s is declared SE.\n" "$nb" "$label"
                        printf "Set Read_layout to PE for this sample, or use an SE accession.\n"
                        rm -f "$scratch/${nb}_1.fastq" "$scratch/${nb}_2.fastq"
                    else
                        printf "ERROR: fasterq-dump produced no reads for %s.\n" "$nb"
                    fi
                    exit 1
                fi
                r1+=("$scratch/${nb}.fastq")
            fi
        done
        printf "\n%s (%s) downloaded via fasterq-dump\nCompressing\n" "$label" "$seq_id"
        if [[ "$layout" == PE ]]; then
            half=$(( threads / 2 )); [[ $half -lt 1 ]] && half=1
            cat "${r1[@]}" | pigz -p "$half" > "$out1" &
            p1=$!
            cat "${r2[@]}" | pigz -p "$half" > "$out2" &
            p2=$!
            wait "$p1"; wait "$p2"
            rm -f "${r1[@]}" "${r2[@]}"
        else
            cat "${r1[@]}" | pigz -p "$threads" > "$out1"
            rm -f "${r1[@]}"
        fi
    fi
elif [[ "$seq_id" == "URL" ]]; then
    printf "Downloading %s fastq(s) from URL for %s\n  %s\n" "$layout" "$label" "$fastq_path"
    IFS='+' read -ra parts <<< "$fastq_path"
    p1=() p2=()
    n=0
    for part in "${parts[@]}"; do
        if [[ "$layout" == PE ]]; then
            fetch_url "${part%%,*}" "$out1.part$n" &
            a=$!
            fetch_url "${part#*,}" "$out2.part$n" &
            b=$!
            wait "$a"; wait "$b"
            p2+=("$out2.part$n")
        else
            fetch_url "$part" "$out1.part$n"
        fi
        p1+=("$out1.part$n")
        n=$((n + 1))
    done
    cat "${p1[@]}" > "$out1"
    rm -f "${p1[@]}"
    if [[ "$layout" == PE ]]; then cat "${p2[@]}" > "$out2"; rm -f "${p2[@]}"; fi
    printf "URL download complete for %s %s\n" "$layout" "$label"
elif [[ "$seq_id" == "EXPLICIT" ]]; then
    printf "Copying explicit %s fastq(s) for %s\n  %s\n" "$layout" "$label" "$fastq_path"
    IFS='+' read -ra parts <<< "$fastq_path"
    : > "$out1"
    [[ "$layout" == PE ]] && : > "$out2"
    for part in "${parts[@]}"; do
        if [[ "$layout" == PE ]]; then
            gz_append "${part%%,*}" "$out1"
            gz_append "${part#*,}" "$out2"
        else
            gz_append "$part" "$out1"
        fi
    done
elif [[ "$layout" == PE ]]; then
    # A directory holding files that name seq_id.
    found=false
    for pat in "R1*f*q.gz R2*f*q.gz" "R1*f*q R2*f*q" "_1.f*q.gz _2.f*q.gz" "_1.f*q _2.f*q"; do
        read -r s1 s2 <<< "$pat"
        f1=$(one "$fastq_path/*${seq_id}*$s1" || true)
        f2=$(one "$fastq_path/*${seq_id}*$s2" || true)
        if [[ -n "$f1" && -n "$f2" ]]; then
            printf "Copying PE fastq for %s (%s in %s)\n" "$label" "$seq_id" "$fastq_path"
            : > "$out1"; : > "$out2"
            gz_append "$f1" "$out1"
            gz_append "$f2" "$out2"
            found=true
            break
        fi
    done
    if [[ "$found" != true ]]; then
        printf "Error: no single PE pair found for %s (%s in %s)\n" "$label" "$seq_id" "$fastq_path"
        exit 1
    fi
else
    f0=$(one "$fastq_path/*${seq_id}*q.gz" || true)
    [[ -z "$f0" ]] && f0=$(one "$fastq_path/*${seq_id}*q" || true)
    if [[ -z "$f0" ]]; then
        printf "Error: no single SE fastq found for %s (%s in %s)\n" "$label" "$seq_id" "$fastq_path"
        exit 1
    fi
    printf "Copying SE fastq for %s (%s in %s)\n" "$label" "$seq_id" "$fastq_path"
    : > "$out1"
    gz_append "$f0" "$out1"
fi

# Every branch above must leave reads behind. An empty FASTQ is not a result:
# downstream it becomes a zero-read BAM and, for mC, a zero-coverage CX report
# that only fails much later and far less legibly.
for fq in "$out1" ${out2:+"$out2"}; do
    if [[ $(pigz -dc "$fq" 2>/dev/null | head -c 1 | wc -c) -eq 0 ]]; then
        printf "ERROR: %s is empty after download for %s.\n" "$fq" "$label"
        exit 1
    fi
done
