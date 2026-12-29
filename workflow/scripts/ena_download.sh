#!/usr/bin/env bash
# ena_download.sh — Download FASTQ files from ENA for a given SRA/ERA/DRA accession.
#
# Usage: bash ena_download.sh <accession> <output_dir> <SE|PE>
#
# Arguments:
#   accession   SRR/ERR/DRR accession (e.g. SRR20678305)
#   output_dir  Directory to write downloaded .fastq.gz files into
#   layout      SE or PE — determines which files to download
#
# Downloads:
#   SE: {output_dir}/{accession}.fastq.gz
#   PE: {output_dir}/{accession}_1.fastq.gz + {output_dir}/{accession}_2.fastq.gz
#
# Exit codes:
#   0  All files downloaded successfully
#   1  Usage error or download failure

set -euo pipefail

if [[ $# -ne 3 ]]; then
    printf "Usage: %s <accession> <output_dir> <SE|PE>\n" "$0" >&2
    exit 1
fi

accession="$1"
output_dir="$2"
layout="$3"

# --- Construct ENA FTP URL ---
# URL pattern: https://ftp.sra.ebi.ac.uk/vol1/fastq/{first6}/{intermediate}/{accession}/
# The intermediate directory depends on the number of digits after the prefix letters.

# Extract the numeric suffix (strip leading letters)
prefix="${accession%%[0-9]*}"
digits="${accession#"$prefix"}"
ndigits="${#digits}"

first6="${accession:0:6}"

case "$ndigits" in
    6) intermediate="" ;;
    7) intermediate="00${digits: -1}" ;;
    8) intermediate="0${digits: -2}" ;;
    9) intermediate="${digits: -3}" ;;
    *)
        printf "ERROR: Unexpected accession format '%s' (%d digits)\n" "$accession" "$ndigits" >&2
        exit 1
        ;;
esac

if [[ -n "$intermediate" ]]; then
    base_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/${first6}/${intermediate}/${accession}"
else
    base_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/${first6}/${accession}"
fi

# --- Download files ---
# ENA's HTTPS server refuses connections in bursts lasting seconds to a minute
# (curl exit 7, within one round trip) and sometimes cuts a long transfer
# (exit 56). curl's --retry covers neither: a refused connection needs
# --retry-connrefused, and a cut transfer is resumed below with -C -, as ENA
# serves byte ranges. curl's own retries (refusals, timeouts, 5xx) stop two
# minutes after the first attempt (--retry-max-time), so a route that drops
# packets reaches the fasterq-dump fallback in minutes; a transfer that slows
# below 1 kB/s for two minutes counts as a timeout (--speed-limit). Other
# errors, a 404 above all (no FASTQ at ENA, which the caller answers with
# fasterq-dump), fail at once.
curl_opts=(-fsSL --connect-timeout 30 --retry 10 --retry-delay 10 --retry-max-time 120
           --retry-connrefused --speed-limit 1000 --speed-time 120)
max_attempts=4
redo_bytes=1000000

download_file() {
    local url="$1"
    local dest="$2"
    local attempt=1 rc resume
    printf "ENA: downloading %s\n" "$url"
    rm -f "$dest"
    while true; do
        rc=0
        curl "${curl_opts[@]}" -C - -o "$dest" "$url" || rc=$?
        (( rc == 0 )) && break
        # Resume a transfer that was cut (partial file, empty reply, send or
        # receive error, HTTP/2 framing or stream error, TLS handshake reset),
        # and one that stalled (timeout) once it has data: a timeout with
        # nothing received is a dead route, which goes to the fallback.
        resume=false
        case "$rc" in
            16|18|35|52|55|56|92) resume=true ;;
            28) [[ -s "$dest" ]] && resume=true ;;
        esac
        if [[ "$resume" == true ]] && (( attempt < max_attempts )); then
            attempt=$(( attempt + 1 ))
            printf "ENA: transfer interrupted (curl exit %d), resuming, attempt %d of %d\n" "$rc" "$attempt" "$max_attempts"
            # When ENA loses its own storage, it writes an error message
            # (<Error><Code>ConnectionClosedException...) in the middle of the
            # file, then cuts it: the end of what came is downloaded again.
            if [[ -s "$dest" ]]; then truncate -s "-$redo_bytes" "$dest"; fi
            sleep 10
            continue
        fi
        printf "ENA: failed to download %s (curl exit %d)\n" "$url" "$rc" >&2
        rm -f "$dest"
        return 1
    done
    if ! gzip -t "$dest" 2>/dev/null; then
        printf "ENA: gzip integrity check failed for %s\n" "$dest" >&2
        rm -f "$dest"
        return 1
    fi
}

mkdir -p "$output_dir"

if [[ "$layout" == "PE" ]]; then
    download_file "${base_url}/${accession}_1.fastq.gz" "${output_dir}/${accession}_1.fastq.gz" || exit 1
    download_file "${base_url}/${accession}_2.fastq.gz" "${output_dir}/${accession}_2.fastq.gz" || exit 1
elif [[ "$layout" == "SE" ]]; then
    download_file "${base_url}/${accession}.fastq.gz" "${output_dir}/${accession}.fastq.gz" || exit 1
else
    printf "ERROR: layout must be SE or PE, got '%s'\n" "$layout" >&2
    exit 1
fi

printf "ENA: successfully downloaded %s (%s)\n" "$accession" "$layout"
