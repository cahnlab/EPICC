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
# SCRATCH holds every file on its way to the outputs: as downloaded, as
# extracted, as taken out of a BAM, and the tools' own scratch; the caller
# removes it. LABEL names the sample in messages. '+'-merged inputs are
# concatenated in order. SRA_SOURCE_FILE (in the environment) names the file
# that says which of ENA and SRA to try first.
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
    name=$(tr '[:upper:]' '[:lower:]' <<< "$name")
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

# SRA's tools wait on a silent server for ten minutes or more, some for ever.
# Each is stopped once the files in DIR haven't changed for SRA_STALL seconds
# (as curl's --speed-time). When the run's file in DIR/RUN is complete, what is
# left is local work: prefetch reads the whole file back to check it, writing
# nothing, then fasterq-dump converts it. Only a slow disk stops that for long,
# so it gets SRA_LOCAL_STALL seconds.
# No setsid and no du here: macOS lacks the first, and the second's options.
SRA_STALL="${SRA_STALL:-120}"
SRA_LOCAL_STALL="${SRA_LOCAL_STALL:-900}"
running=""          # the process group of the tool, stopped with this script
# KILL, as prefetch goes on after a TERM while its server is silent; its files
# are in SCRATCH, which the caller removes
trap '[[ -z "$running" ]] || kill -KILL -- "-$running" 2>/dev/null || true' EXIT
downloaded() {  # downloaded DIR/RUN: under its final name, and nothing else under way
    [[ -n "$(find "$1" -name '*.sra*' ! -name '*.tmp' ! -name '*.prf' ! -name '*.prt' ! -name '*.lock' 2>/dev/null)" &&
       -z "$(find "$1" -name '*.tmp' 2>/dev/null)" ]]
}
unless_stalled() {  # unless_stalled DIR RUN COMMAND...
    local watched=$1 run=$2 limit files last="" since=$SECONDS status=0
    shift 2
    # A group of its own (set -m), as SRA's commands start a second program
    # that would outlive them
    set -m
    "$@" </dev/null &
    running=$!
    set +m
    while kill -0 "$running" 2>/dev/null; do
        sleep 1
        # Sizes and blocks: a file given its full size at once still fills up
        files=$(ls -lnsR "$watched" 2>/dev/null) || true
        if [[ "$files" != "$last" ]]; then
            last=$files since=$SECONDS
            continue
        fi
        limit=$SRA_STALL
        (( SECONDS - since < limit )) || ! downloaded "$watched/$run" || limit=$SRA_LOCAL_STALL
        if (( SECONDS - since >= limit )); then
            printf "%s stopped: no progress for %s s\n" "$1" "$limit"
            kill -TERM -- "-$running" 2>/dev/null || true
            sleep 2
            kill -KILL -- "-$running" 2>/dev/null || true
            status=1
            break
        fi
    done
    wait "$running" || status=1
    running=""
    return "$status"
}

# The two servers of an SRA run. Each function returns 1 when its server fails,
# for the other one to be tried. They are called in a condition, where `set -e`
# is off, so every step says what its failure does.
problem=""          # what SRA's files showed, when that explains the failure
from_ena() {
    local nb dir r0=() r1=() r2=()
    printf "Attempting ENA download for %s %s (%s)\n" "$layout" "$label" "$seq_id"
    dir=$(mktemp -d "$scratch/ena.XXXXXX") || exit 1
    for nb in $numbers; do
        bash "$ena_script" "$nb" "$dir" "$layout" || return 1
        r0+=("$dir/${nb}.fastq.gz"); r1+=("$dir/${nb}_1.fastq.gz"); r2+=("$dir/${nb}_2.fastq.gz")
    done
    if [[ "$layout" == PE ]]; then
        cat "${r1[@]}" > "$out1" || exit 1
        cat "${r2[@]}" > "$out2" || exit 1
    else
        cat "${r0[@]}" > "$out1" || exit 1
    fi
    printf "ENA download complete for %s\n" "$label"
}

from_sra() {
    local nb dir half p1 p2 r1=() r2=()
    printf "Attempting SRA download for %s %s (%s)\n" "$layout" "$label" "$seq_id"
    dir=$(mktemp -d "$scratch/sra.XXXXXX") || exit 1
    for nb in $numbers; do
        # The whole file first: from the accession, fasterq-dump reads it in
        # many small requests, many times slower. prefetch leaves out runs
        # above 20 GB without --max-size. It makes the folder $dir/$nb, with
        # the reference sequences of an aligned run beside it.
        unless_stalled "$dir" "$nb" \
            prefetch --max-size u --output-directory "$dir" "$nb" || return 1
        unless_stalled "$dir" "$nb" \
            fasterq-dump -e "$threads" --temp "$dir" --outdir "$dir" "$dir/$nb" || return 1
        rm -rf "${dir:?}/$nb"         # converted: only its FASTQs are needed
        # fasterq-dump writes <acc>_1/_2 for a paired run and <acc>.fastq
        # for a single-end one, so a Read_layout that contradicts the run
        # would otherwise concatenate missing files into empty outputs. ENA may
        # still have the pairs of a run that SRA gives none for; a paired run
        # declared SE stops here, as ENA's SE file of it holds only the reads
        # without a mate.
        if [[ "$layout" == PE ]]; then
            if [[ ! -s "$dir/${nb}_1.fastq" || ! -s "$dir/${nb}_2.fastq" ]]; then
                if [[ -s "$dir/${nb}.fastq" ]]; then
                    problem="$nb is a single-end run but $label is declared PE. Set Read_layout to SE for this sample, or use a PE accession."
                else
                    problem="fasterq-dump produced no paired reads for $nb."
                fi
                return 1
            fi
            r1+=("$dir/${nb}_1.fastq"); r2+=("$dir/${nb}_2.fastq")
        else
            if [[ ! -s "$dir/${nb}.fastq" ]]; then
                if [[ -s "$dir/${nb}_1.fastq" ]]; then
                    printf "ERROR: %s is a paired-end run but %s is declared SE.\n" "$nb" "$label"
                    printf "Set Read_layout to PE for this sample, or use an SE accession.\n"
                    exit 1
                fi
                problem="fasterq-dump produced no reads for $nb."
                return 1
            fi
            r1+=("$dir/${nb}.fastq")
        fi
    done
    printf "\n%s (%s) downloaded from SRA\nCompressing\n" "$label" "$seq_id"
    if [[ "$layout" == PE ]]; then
        half=$(( threads / 2 )); [[ $half -lt 1 ]] && half=1
        cat "${r1[@]}" | pigz -p "$half" > "$out1" &
        p1=$!
        cat "${r2[@]}" | pigz -p "$half" > "$out2" &
        p2=$!
        wait "$p1" || exit 1
        wait "$p2" || exit 1
    else
        cat "${r1[@]}" | pigz -p "$threads" > "$out1" || exit 1
    fi
    printf "SRA download complete for %s\n" "$label"
}

if [[ "$fastq_path" == "SRA" ]]; then
    numbers=${seq_id//,/ }
    # The server to try first, chosen when the run started (read_source.py)
    first=ena
    if [[ -s "${SRA_SOURCE_FILE:-}" ]]; then first=$(< "$SRA_SOURCE_FILE"); fi
    if [[ "$first" == sra ]]; then second=ena; else first=ena second=sra; fi
    if ! "from_$first"; then
        rm -rf "$scratch/$first".* || true    # its files, before the other server's come
        printf "%s download failed, falling back to %s for %s %s\n" \
            "$(tr '[:lower:]' '[:upper:]' <<< "$first")" "$(tr '[:lower:]' '[:upper:]' <<< "$second")" "$layout" "$label"
        if ! "from_$second"; then
            printf "ERROR: %s could be downloaded from neither ENA nor SRA. %s\n" "$seq_id" "$problem"
            exit 1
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
