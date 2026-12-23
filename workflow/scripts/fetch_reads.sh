#!/usr/bin/env bash
# Fetch one sample's reads into gzipped FASTQ(s).
#
#   fetch_reads.sh LAYOUT SEQ_ID FASTQ_PATH THREADS SCRATCH ENA_SCRIPT LABEL OUT1 [OUT2]
#
# LAYOUT is PE (OUT1 = R1, OUT2 = R2) or SE (OUT1 = R0). SEQ_ID and FASTQ_PATH
# are the pair sample_sheet.read_source gives for the row (get_seq_id_and_path):
#   SRA       SEQ_ID = comma-separated accessions, FASTQ_PATH = "SRA"
#   URL       SEQ_ID = "URL", FASTQ_PATH = '+'-joined inputs (R1,R2 pairs if PE)
#   EXPLICIT  SEQ_ID = "EXPLICIT", FASTQ_PATH = '+'-joined local files
#   BAM       SEQ_ID = the file's name, FASTQ_PATH = one BAM (local or URL): a
#             BAM sample on the "reads" route (aligned_input.py), whose reads
#             are taken out of it (primary records, unmapped ones included)
# SCRATCH holds per-accession SRA downloads (ENA, fasterq-dump); LABEL names
# the sample in messages. '+'-merged inputs are concatenated in order.
set -euo pipefail

layout=$1 seq_id=$2 fastq_path=$3 threads=$4 scratch=$5 ena_script=$6 label=$7 out1=$8
out2=${9:-}
mkdir -p "$scratch"

fetch_url() {  # fetch_url URL DEST
    # The retry flags are CURL_RETRY of environment_setup.smk (kept equal by
    # tests/unit/test_download_retries.py): refused connections, cut and
    # stalled transfers are retried, ten times 10 s apart, however long the
    # transfer had been running.
    curl --fail --show-error --location --max-redirs 5 \
         --retry 10 --retry-delay 10 --retry-connrefused \
         --retry-all-errors --speed-limit 1000 --speed-time 120 \
         --connect-timeout 30 \
         --proto '=https,http' -o "$2" "$1"
}

is_bam() {  # is_bam PATH: a BAM by its name (a URL's ?query and #fragment and SRA's .1 aside), any case
    local name="$1"
    if [[ "$name" == http://* || "$name" == https://* ]]; then name="${name%%[?#]*}"; fi
    name="${name,,}"
    [[ "$name" == *.bam || "$name" =~ \.bam\.[0-9]+$ ]]
}

gz_append() {  # gz_append SRC DEST: gzip members concatenate cleanly; a file without gzip's first bytes is
    # compressed, from stdin, as pigz skips a file whose name already ends in .gz
    if [[ "$(head -c 2 "$1" | od -An -tx1 | tr -d ' \n')" == 1f8b ]]; then
        cat "$1" >> "$2"
    else
        pigz -p "$threads" -c < "$1" >> "$2"
    fi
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
    : > "$out1"
    for part in "${p1[@]}"; do gz_append "$part" "$out1"; rm -f "$part"; done
    if [[ "$layout" == PE ]]; then
        : > "$out2"
        for part in "${p2[@]}"; do gz_append "$part" "$out2"; rm -f "$part"; done
    fi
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
elif is_bam "$fastq_path"; then
    bam="$fastq_path"
    if [[ "$bam" == http://* || "$bam" == https://* ]]; then
        printf "Downloading the BAM of %s\n  %s\n" "$label" "$bam"
        fetch_url "$bam" "$scratch/input.bam"
        bam="$scratch/input.bam"
    elif [[ ! -f "$bam" ]]; then
        printf "Error: BAM not found for %s: %s\n" "$label" "$bam"
        exit 1
    fi
    samtools quickcheck -u -v "$bam"
    printf "Taking the %s reads of %s out of its BAM (primary records, unmapped ones included)\n" "$layout" "$label"
    # Secondary and supplementary records (0x900) are copies of a read; a
    # read samtools can't place in a pair goes to the singletons file.
    if [[ "$layout" == PE ]]; then
        samtools collate -u -O -@ "$threads" -T "$scratch/collate" "$bam" \
            | samtools fastq -@ "$threads" -F 0x900 -n -1 "$out1" -2 "$out2" \
                -0 "$scratch/unpaired.fastq" -s "$scratch/singletons.fastq" -
        if [[ $(pigz -dc "$out1" | head -c 1 | wc -c) -eq 0 && -s "$scratch/unpaired.fastq" ]]; then
            printf "ERROR: the reads of %s's BAM are not paired, but it is declared PE.\n" "$label"
            printf "Set Read_layout to SE for this sample.\n"
            rm -f "$scratch/unpaired.fastq" "$scratch/singletons.fastq"
            exit 1
        fi
        dropped=$(( $(wc -l < "$scratch/singletons.fastq") / 4 + $(wc -l < "$scratch/unpaired.fastq") / 4 ))
        printf "%s reads without their mate in the BAM were left out\n" "$dropped"
        rm -f "$scratch/unpaired.fastq" "$scratch/singletons.fastq"
    else
        # -T XW: a ShortStack-condensed BAM holds one record per distinct
        # sequence with its read count in XW; each is written that many times
        # so every read comes back. A record without XW is one read.
        # streamed: the unpaired reads go to stdout, never to disk uncompressed
        samtools fastq -@ "$threads" -F 0x900 -T XW -0 /dev/stdout \
            -1 "$scratch/mate1.fastq" -2 "$scratch/mate2.fastq" -s "$scratch/singletons.fastq" "$bam" \
            | awk 'NR % 4 == 1 {n = 1; if (match($0, /\tXW:i:[0-9]+/)) {n = substr($0, RSTART + 6, RLENGTH - 6) + 0; $0 = substr($0, 1, RSTART - 1) substr($0, RSTART + RLENGTH)}; h = $0; next}
                   NR % 4 == 2 {s = $0; next} NR % 4 == 3 {p = $0; next}
                   {for (i = 0; i < n; i++) print h "\n" s "\n" p "\n" $0}' \
            | pigz -p "$threads" > "$out1"
        if [[ -s "$scratch/mate1.fastq" || -s "$scratch/mate2.fastq" || -s "$scratch/singletons.fastq" ]]; then
            printf "ERROR: the reads of %s's BAM are paired, but it is declared SE.\n" "$label"
            printf "Set Read_layout to PE for this sample.\n"
            rm -f "$scratch"/{mate1,mate2,singletons}.fastq
            exit 1
        fi
        rm -f "$scratch"/{mate1,mate2,singletons}.fastq
    fi
    [[ "$bam" == "$scratch/input.bam" ]] && rm -f "$bam"
    printf "Reads taken out of the BAM for %s\n" "$label"
else
    # get_seq_id_and_path gives only SRA, URL, EXPLICIT or a BAM for read inputs
    printf "Error: unexpected read source for %s (seq_id %s, path %s)\n" "$label" "$seq_id" "$fastq_path"
    exit 1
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
