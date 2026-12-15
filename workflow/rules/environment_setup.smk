def return_log_env(ref_genome, step):
    return os.path.join(REPO_FOLDER, RESULTS_DIR,"logs",f"tmp_{step}_{ref_genome}.log")

# Retry flags for curl downloads into a file: Rfam, genome FASTA/GFF, dmC
# inputs (sample_tree.smk) and, written out the same, fetch_reads.sh's URL
# inputs. Servers refuse connections in bursts (EBI's HTTPS server for one:
# seconds to a minute, seen 2026-12-08) and cut long transfers; plain --retry
# covers neither, hence --retry-connrefused and --retry-all-errors. Ten tries
# 10 s apart: a wrong URL fails after about two minutes of waits, a route that
# drops packets after about seven (each try first waits the 30 s connect
# timeout), and a transfer that is cut, or slows below 1 kB/s for two minutes,
# is retried however long it had been running. No --max-time on these calls:
# the stall limit catches a hung transfer, and curl retries a --max-time expiry
# as a timeout, restarting a long download from zero. No --retry-max-time:
# curl makes no retry at all once that time has passed since the first attempt
# began, so it would leave every cut or stall past the window unretried, and a
# stall (detected only after --speed-time) never retried. --retry-all-errors restarts
# a download and truncates the file, so it must write with -o, never into a
# pipe, which would get the first bytes twice. Needs curl >= 7.71 (every rule
# env carries one; see CLAUDE.md). ena_download.sh has its own flags: a 404
# there must fail at once, and its loop resumes a cut with -C -.
CURL_RETRY = ("--retry 10 --retry-delay 10 --retry-connrefused "
              "--retry-all-errors --speed-limit 1000 --speed-time 120")

rule prepare_reference:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa",
        gff = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gff",
        gtf = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gtf",
        chrom_sizes = f"{GENOMES_DIR}/{{ref_genome}}/chrom.sizes",
        genome_stats = f"{GENOMES_DIR}/{{ref_genome}}/genome_stats.json",
        taxid = f"{GENOMES_DIR}/{{ref_genome}}/taxid.json",
        region_files = [f"{RESULTS_DIR}/combined/bedfiles/{{ref_genome}}__protein_coding_genes.bed", f"{RESULTS_DIR}/combined/bedfiles/{{ref_genome}}__all_genes.bed"],
        logs = lambda wildcards: [ return_log_env(wildcards.ref_genome, step) for step in ["fasta", "gff", "gtf", "chrom_sizes", "genome_stats", "taxid", "region_file"] ]
    output:
        chkpt = f"{RESULTS_DIR}/combined/chkpts/ref__{{ref_genome}}.done",
        log = os.path.join(REPO_FOLDER, RESULTS_DIR,"logs","ref_prep__{ref_genome}.log")
    localrule: True
    shell:
        """
        cat {input.logs} > {output.log}
        rm {input.logs}
        touch {output.chkpt}
        """

rule check_fasta:
    output:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa"
    params:
        fasta = lambda wildcards: config["genomes"][wildcards.ref_genome]['fasta_file'],
        ref_genome = lambda wildcards: wildcards.ref_genome
    log:
        temp(return_log_env("{ref_genome}", "fasta"))
    conda: CONDA_ENV
    shell:
        """
        {{
        fasta_src="{params.fasta}"
        if [[ "$fasta_src" == http://* || "$fasta_src" == https://* ]]; then
            printf "\nDownloading fasta from URL: $fasta_src\n"
            tmpfile=$(mktemp --suffix=.fasta.dl)
            trap 'rm -f "$tmpfile"' EXIT
            curl --fail --silent --show-error --location --max-redirs 5 \
                 {CURL_RETRY} --connect-timeout 30 \
                 --proto '=https,http' -o "$tmpfile" "$fasta_src"
            url_path="${{fasta_src%%\\?*}}"
            if [[ "$url_path" == *.fa.gz || "$url_path" == *.fna.gz || "$url_path" == *.fasta.gz ]]; then
                pigz -p {threads} -dc "$tmpfile" > {output.fasta}
            elif [[ "$url_path" == *.fa || "$url_path" == *.fna || "$url_path" == *.fasta ]]; then
                mv "$tmpfile" {output.fasta}
            else
                printf "\nExtension of downloaded fasta unknown: $fasta_src\n"
                exit 1
            fi
            rm -f "$tmpfile"
        elif [[ ! -s "$fasta_src" ]]; then
            printf "\nFasta file for {params.ref_genome} does not exist:\n$fasta_src\n"
            exit 1
        elif [[ "$fasta_src" == *.fa.gz || "$fasta_src" == *.fna.gz || "$fasta_src" == *.fasta.gz ]]; then
            printf "\nGzipped fasta file found: $fasta_src\n"
            pigz -p {threads} -dc "$fasta_src" > {output.fasta}
        elif [[ "$fasta_src" == *.fa || "$fasta_src" == *.fna || "$fasta_src" == *.fasta ]]; then
            printf "\nUnzipped fasta file found: $fasta_src\n"
            cp "$fasta_src" {output.fasta}
        else
            printf "\nExtension of fasta file unknown, should be .fasta(.gz) or .fa(.gz):\n $fasta_src\n"
            exit 1
        fi
        }} 2>&1 | tee -a "{log}"
        """
        
rule check_gff:
    output:
        gff = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gff"
    params:
        gff = lambda wildcards: config["genomes"][wildcards.ref_genome]['gff_file'],
        ref_genome = lambda wildcards: wildcards.ref_genome
    log:
        temp(return_log_env("{ref_genome}", "gff"))
    conda: CONDA_ENV
    shell:
        """
        {{
        gff_src="{params.gff}"
        if [[ "$gff_src" == http://* || "$gff_src" == https://* ]]; then
            printf "\nDownloading GFF from URL: $gff_src\n"
            tmpfile=$(mktemp --suffix=.gff.dl)
            trap 'rm -f "$tmpfile"' EXIT
            curl --fail --silent --show-error --location --max-redirs 5 \
                 {CURL_RETRY} --connect-timeout 30 \
                 --proto '=https,http' -o "$tmpfile" "$gff_src"
            url_path="${{gff_src%%\\?*}}"
            if [[ "$url_path" == *.gff*.gz ]]; then
                pigz -p {threads} -dc "$tmpfile" > {output.gff}
            elif [[ "$url_path" == *.gff* ]]; then
                mv "$tmpfile" {output.gff}
            else
                printf "\nExtension of downloaded GFF unknown: $gff_src\n"
                exit 1
            fi
            rm -f "$tmpfile"
        elif [[ ! -s "$gff_src" ]]; then
            printf "\nGFF file for {params.ref_genome} does not exist:\n$gff_src\n"
            exit 1
        elif [[ "$gff_src" == *.gff*.gz ]]; then
            printf "\nGzipped gff file found: $gff_src\n"
            pigz -p {threads} -dc "$gff_src" > {output.gff}
        elif [[ "$gff_src" == *.gff* ]]; then
            printf "\nUnzipped gff file found: $gff_src\n"
            cp "$gff_src" {output.gff}
        else
            printf "\nExtension of gff file unknown, should be .gff*(.gz):\n $gff_src\n"
            exit 1
        fi
        }} 2>&1 | tee -a "{log}"
        """

rule check_gtf:
    input:
        gff = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gff"
    output:
        gtf = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gtf"
    params:
        gtf = lambda wildcards: config["genomes"][wildcards.ref_genome].get('gtf_file', '<auto>'),
        ref_genome = lambda wildcards: wildcards.ref_genome
    log:
        temp(return_log_env("{ref_genome}", "gtf"))
    conda: CONDA_ENV
    shell:
        """
        {{
        override="{params.gtf}"
        if [[ "$override" != "<auto>" && -n "$override" ]]; then
            if [[ ! -s "$override" ]]; then
                printf "\nGTF file for {params.ref_genome} does not exist:\n$override\n"
                exit 1
            elif [[ "$override" == *.gtf.gz ]]; then
                printf "\nGzipped gtf file found: $override\n"
                pigz -p {threads} -dc "$override" > {output.gtf}
            elif [[ "$override" == *.gtf ]]; then
                printf "\nUnzipped gtf file found: $override\n"
                cp "$override" {output.gtf}
            else
                printf "\nExtension of gtf file unknown, should be .gtf(.gz):\n $override\n"
                exit 1
            fi
        else
            printf "\nDeriving GTF from GFF for {params.ref_genome} using gffread\n"
            gffread -T {input.gff} -o {output.gtf}
            if [[ ! -s {output.gtf} ]]; then
                printf "\nERROR: gffread produced empty GTF from {input.gff}. Supply a GTF explicitly via gtf_file.\n"
                exit 1
            fi
        fi
        }} 2>&1 | tee -a "{log}"
        """
        
rule check_chrom_sizes:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa"
    output:
        fasta_index = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa.fai",
        chrom_sizes = f"{GENOMES_DIR}/{{ref_genome}}/chrom.sizes"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome
    log:
        temp(return_log_env("{ref_genome}", "chrom_sizes"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "\nMaking chrom.sizes file for {params.ref_genome}\n"
        samtools faidx {input.fasta}
        cut -f1,2 {output.fasta_index} > {output.chrom_sizes}
        }} 2>&1 | tee -a "{log}"
        """

rule compute_genome_stats:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa",
        fai = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa.fai"
    output:
        stats = f"{GENOMES_DIR}/{{ref_genome}}/genome_stats.json"
    log:
        temp(return_log_env("{ref_genome}", "genome_stats"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "\nComputing genome stats for {wildcards.ref_genome}\n"
        total=$(awk '{{s+=$2}} END {{print s}}' {input.fai})
        n_bases=$(awk '!/^>/ {{gsub(/[^Nn]/,""); n+=length}} END {{print n+0}}' {input.fasta})
        effective=$((total - n_bases))
        star_nbases=$(python3 -c "import math; print(min(14, int(math.log2($total)/2 - 1)))")
        printf '{{"total_bases":%d,"n_bases":%d,"effective_size":%d,"star_sa_index_nbases":%d}}\n' \
            "$total" "$n_bases" "$effective" "$star_nbases" > {output.stats}
        printf "Genome stats: total=%d, N=%d, effective=%d, STAR_SAindexNbases=%d\n" \
            "$total" "$n_bases" "$effective" "$star_nbases"
        }} 2>&1 | tee -a "{log}"
        """

rule resolve_taxid:
    output:
        taxid_file = f"{GENOMES_DIR}/{{ref_genome}}/taxid.json"
    params:
        genus = lambda wildcards: config["genomes"][wildcards.ref_genome].get("genus", ""),
        species = lambda wildcards: config["genomes"][wildcards.ref_genome].get("species", ""),
        override = lambda wildcards: str(config["genomes"][wildcards.ref_genome].get("ncbi_taxid", ""))
    log:
        temp(return_log_env("{ref_genome}", "taxid"))
    conda: CONDA_ENV
    shell:
        """
        {{
        override="{params.override}"
        if [[ -n "$override" && "$override" != "<auto>" ]]; then
            printf "Using user-provided NCBI TaxId: %s\n" "$override"
            printf '{{"ncbi_taxid":"%s"}}\n' "$override" > {output.taxid_file}
        else
            printf "Looking up NCBI TaxId for {params.genus} {params.species}\n"
            taxid=$(datasets summary taxonomy taxon "{params.genus} {params.species}" \
                | python3 -c "import sys,json; d=json.load(sys.stdin); print(d['reports'][0]['taxonomy']['tax_id'])" 2>/dev/null) || true
            if [[ -n "$taxid" ]]; then
                printf "Resolved NCBI TaxId: %s\n" "$taxid"
                printf '{{"ncbi_taxid":"%s"}}\n' "$taxid" > {output.taxid_file}
            else
                printf "WARNING: Could not resolve NCBI TaxId for {params.genus} {params.species}. GO analysis requiring TaxId may fail.\n" >&2
                printf '{{"ncbi_taxid":null}}\n' > {output.taxid_file}
            fi
        fi
        }} 2>&1 | tee -a "{log}"
        """

rule prep_region_file:
    input:
        chrom_sizes = f"{GENOMES_DIR}/{{ref_genome}}/chrom.sizes",
        gff = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.gff"
    output:
        region_file1 = f"{RESULTS_DIR}/combined/bedfiles/{{ref_genome}}__protein_coding_genes.bed",
        region_file2 = f"{RESULTS_DIR}/combined/bedfiles/{{ref_genome}}__all_genes.bed"
    params:
        ref_genome = lambda wildcards: wildcards.ref_genome,
        to_ascii   = os.path.join(REPO_FOLDER, "workflow", "scripts", "to_ascii.py")
    log:
        temp(return_log_env("{ref_genome}", "region_file"))
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "\nMaking a bed file with gene coordinates from {params.ref_genome}\n" >> {log} 2>&1
        awk -v OFS="\t" '$3=="gene" {{print $1,$4-1,$5,$9,".",$7}}' {input.gff} | python {params.to_ascii} | bedtools sort -g {input.chrom_sizes} > {output.region_file1}
        awk -v OFS="\t" '$3~"gene" {{print $1,$4-1,$5,$9,".",$7}}' {input.gff} | python {params.to_ascii} | bedtools sort -g {input.chrom_sizes} > {output.region_file2}
        }} 2>&1 | tee -a "{log}"
        """
        
# curl for the Rfam files on EBI's HTTPS server (CURL_RETRY, above). Every
# Rfam rule writes to a file (-o).
RFAM_CURL = f"curl -fsSL --connect-timeout 30 {CURL_RETRY}"

# A lock held by another run (this one takes its own only after planning):
# the Rfam and JASPAR release records are left alone, its jobs re-read them.
_locks = os.path.join(os.getcwd(), ".snakemake", "locks")
try:
    _RUN_LOCKED = os.path.isdir(_locks) and any(os.scandir(_locks))
except OSError:
    _RUN_LOCKED = False

# The Rfam release (workflow/scripts/rfam_release.py): pinned, or with
# rfam_pin_release: false the current one, resolved by the main process and
# recorded for the cluster jobs. It is in the download paths, the paths of
# what is built from them (structural_RNAs/<genome>/rfam_<release>/: cmscan,
# class selection, bowtie2 index) and the sRNA depletion digest
# (_srna_settings), so a new release reruns those and the sRNA steps
# downstream, and nothing else; a release already built is reused.
from scripts import rfam_release as _rfam_release


def _structural_rnas_from_rfam(genome):
    """True unless the genome gives its own structural_rna_fafile."""
    override = config["genomes"].get(genome, {}).get("structural_rna_fafile", "<auto>")
    return not override or override == "<auto>"


_rfam_needed = STRUCTURAL_RNA_DEPLETION and any(
    _structural_rnas_from_rfam(g)
    for g in samples.loc[samples["env"] == "sRNA", "ref_genome"].unique())
try:
    RFAM_RELEASE, _rfam_release_warnings = _rfam_release.release_settings(
        config, f"{RESULTS_DIR}/.epicc", main=workflow.is_main_process,
        needed=_rfam_needed, frozen=_RUN_LOCKED)
except ValueError as e:
    sys.exit(f"ERROR: {e}")
if workflow.is_main_process:
    for _w in _rfam_release_warnings:
        print(f"WARNING: {_w}", file=sys.stderr)
RFAM_FTP = _rfam_release.RFAM_FTP


def structural_rna_source(genome):
    """Where a genome's structural RNAs come from, as a folder name under
    structural_RNAs/<genome>/: `fafile` (its own structural_rna_fafile) or
    `rfam_<release>` (cmscan with this run's Rfam release). Each release keeps
    its cmscan, class selection and index, so analyses that share the genome
    folder on different releases never rebuild each other's files."""
    return f"rfam_{RFAM_RELEASE}" if _structural_rnas_from_rfam(genome) else "fafile"


def structural_rna_index(genome):
    """The bowtie2 index sRNA depletion aligns to (deplete_structural_rnas)."""
    return f"{GENOMES_DIR}/structural_RNAs/{genome}/{structural_rna_source(genome)}/structural_rnas_bt2_index"


# The file make_bt2_indices_for_structural_RNAs leaves in the index folder in
# place of an index when a genome has no structural RNA sequence (bowtie2-build
# fails on an empty FASTA); deplete_structural_rnas then passes the reads
# through.
NO_STRUCTURAL_RNAS = "no_structural_rnas"


rule download_rfam:
    output:
        cm = f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.cm",
        clanin = f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.clanin",
        pressed = touch(f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.cm.pressed")
    wildcard_constraints:
        rfam_release = r"\d+\.\d+"
    log:
        os.path.join(REPO_FOLDER, RESULTS_DIR, "logs", "download_rfam_{rfam_release}.log")
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Downloading Rfam {wildcards.rfam_release} covariance models and clan file\\n"
        mkdir -p "$(dirname {output.cm})"
        # Downloaded to a file and then decompressed, not piped, so a retried
        # transfer starts the file again; the trap removes it however the job
        # ends (this block is a subshell, so the shell prefix's trap stays).
        cm_gz=$(mktemp {output.cm}.XXXXXX.gz)
        trap 'rm -f "$cm_gz"' EXIT
        {RFAM_CURL} -o "$cm_gz" {RFAM_FTP}/{wildcards.rfam_release}/Rfam.cm.gz
        pigz -dc "$cm_gz" > {output.cm}
        {RFAM_CURL} -o {output.clanin} {RFAM_FTP}/{wildcards.rfam_release}/Rfam.clanin

        printf "Pressing covariance model database\\n"
        cmpress -F {output.cm}
        }} 2>&1 | tee -a "{log}"
        """

# Named in build_structural_rna_db's shell text, never a param, so a moved
# checkout reruns no cmscan.
CMSCAN_SLOTS_AWK = os.path.join(REPO_FOLDER, "workflow", "scripts", "cmscan_slots.awk")

rule build_structural_rna_db:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa",
        fai = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa.fai",
        rfam_cm = f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.cm",
        rfam_clanin = f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.clanin",
        rfam_pressed = f"{GENOMES_DIR}/rfam/{{rfam_release}}/Rfam.cm.pressed"
    output:
        structural_fa = f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/rfam_{{rfam_release}}/structural_rnas.fa",
        tblout = f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/rfam_{{rfam_release}}/infernal.tblout"
    wildcard_constraints:
        ref_genome = "[^/]+",
        rfam_release = r"\d+\.\d+"
    params:
        threshold = config.get("infernal_threshold", "ga"),
        bin_size_bp = 1000000
    resources:
        # The shell sizes from mem_mb both how many cmscan run at once and
        # their threads; the default profile's value for this rule, for runs
        # without it.
        mem_mb = 32000
    log:
        return_log_env("{ref_genome}", "structural_rna_rfam{rfam_release}")
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Building structural RNA database for {wildcards.ref_genome} via Infernal\\n"

        workdir=$(mktemp -d)
        trap 'rm -rf "$workdir"' EXIT
        chroms_dir="$workdir/chroms"
        mkdir -p "$chroms_dir"

        # Compute search space: total bases * 2 (both strands), in Mb
        search_space=$(awk '{{s+=$2}} END {{printf "%d", s*2/1000000}}' {input.fai})
        printf "Search space (-Z): %s Mb\\n" "$search_space"

        # Threshold flag
        threshold="{params.threshold}"
        if [[ "$threshold" == "ga" ]]; then
            threshold_flag="--cut_ga"
        else
            threshold_flag="-E $threshold --incE $threshold"
        fi
        printf "Infernal threshold: %s (flag: %s)\\n" "$threshold" "$threshold_flag"

        # Split genome: large contigs (>= bin_size) get their own file,
        # small contigs (< bin_size) are binned together
        bin_size={params.bin_size_bp}
        bin_idx=0
        bin_total=0
        bin_file="$chroms_dir/bin_${{bin_idx}}.fa"

        while IFS=$'\\t' read -r chrom size rest; do
            if [[ "$size" -ge "$bin_size" ]]; then
                samtools faidx {input.fasta} "$chrom" > "$chroms_dir/${{chrom}}.fa"
            else
                if [[ "$bin_total" -gt 0 && $(( bin_total + size )) -gt "$bin_size" ]]; then
                    bin_idx=$(( bin_idx + 1 ))
                    bin_total=0
                    bin_file="$chroms_dir/bin_${{bin_idx}}.fa"
                fi
                samtools faidx {input.fasta} "$chrom" >> "$bin_file"
                bin_total=$(( bin_total + size ))
            fi
        done < {input.fai}

        n_chunks=$(find "$chroms_dir" -name '*.fa' | wc -l)
        printf "Split genome into %d chunks (bin_size=%d bp)\\n" "$n_chunks" "$bin_size"

        if [[ "$n_chunks" -le 0 ]]; then
            printf "ERROR: No genome chunks produced\\n" >&2
            exit 1
        fi
        # Up to {threads} cmscan run at once, the largest chunks first, each
        # with as many threads as memory allows, up to {threads}: a chunk that
        # finishes leaves its cores to the larger ones still running. An even
        # split of the threads idled them, as chunks differ in size (a
        # chromosome against a 1 Mb bin), and gave one thread to every
        # chunk, the largest chromosome's included, once there were more
        # chunks than threads.
        # Chunks listed by find, as counted above (a glob skips dot-named
        # files), with their sizes, largest first.
        find "$chroms_dir" -name '*.fa' | while IFS= read -r chunk; do
            printf '%d\t%s\n' "$(( $(wc -c < "$chunk") ))" "$chunk"
        done | sort -t "$(printf '\t')" -k1,1nr > "$workdir/chunks_sized.txt"
        cut -f2- "$workdir/chunks_sized.txt" > "$workdir/chunks.txt"
        largest_mb=$(( $(wc -c < "$(head -1 "$workdir/chunks.txt")") / 1000000 + 1 ))
        # Memory: mem_mb, or what the machine has free when that is less (a
        # local run, where mem_mb is no limit anyone enforces). 85% of it is
        # shared out: a cmscan took at most 0.7 GB + 125 MB per thread,
        # measured up to 16 threads and 28 Mb, barely more on 28 Mb than on
        # 5.6 Mb, plus twice its sequence, counted for safety.
        mem_budget={resources.mem_mb}
        mem_avail=$(awk '/^MemAvailable:/ {{ printf "%d", $2 / 1024 }}' /proc/meminfo 2>/dev/null || true)
        if [[ -n "$mem_avail" && "$mem_avail" -lt "$mem_budget" ]]; then mem_budget=$mem_avail; fi
        mem_free=$(( mem_budget * 85 / 100 ))
        n_parallel=$(( n_chunks < {threads} ? n_chunks : {threads} ))
        n_fit=$(( mem_free / (825 + 2 * largest_mb) ))
        if [[ "$n_fit" -lt "$n_parallel" ]]; then n_parallel=$n_fit; fi
        if [[ "$n_parallel" -lt 1 ]]; then n_parallel=1; fi
        threads_per=$(( (mem_free / n_parallel - 700 - 2 * largest_mb) / 125 ))
        if [[ "$threads_per" -gt {threads} ]]; then threads_per={threads}; fi
        if [[ "$threads_per" -lt 1 ]]; then threads_per=1; fi
        # Together the cmscan run more threads than {threads}, which only
        # shares the job's own cores when it is confined to them (SLURM core
        # binding, or --cores equal to the CPUs it sees). When it sees more
        # CPUs than {threads} (a local run with fewer cores than the
        # machine's, a scheduler that doesn't bind cores), they would spread
        # over cores other jobs booked, so their threads add up to
        # {threads} instead. nproc counts the CPUs the job may run on but
        # honours OMP_NUM_THREADS, which Snakemake sets to {threads}.
        n_cpus=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc 2>/dev/null \
            || getconf _NPROCESSORS_ONLN 2>/dev/null || true)
        # Each chunk's threads go in a file beside it (<chunk>.cpu). Confined,
        # every cmscan gets threads_per. Not confined, {threads} are shared
        # out over the cmscan running at once, the largest chunks taking the
        # remainder, so the running total never passes {threads}; how many
        # run at once comes from a model of cmscan's thread scaling
        # (cmscan_slots.awk): one per thread would give the largest
        # chromosome a single thread once there are as many chunks.
        share=$threads_per
        extra=0
        if [[ "$n_cpus" =~ ^[0-9]+$ && "$n_cpus" -gt {threads} ]]; then
            n_parallel=$(cut -f1 "$workdir/chunks_sized.txt" \\
                | awk -v T={threads} -v max="$n_parallel" -v mem="$mem_free" -v big="$largest_mb" \\
                    -f "{CMSCAN_SLOTS_AWK}")
            # Fewer at once leave each more memory, so more threads.
            threads_per=$(( (mem_free / n_parallel - 700 - 2 * largest_mb) / 125 ))
            if [[ "$threads_per" -gt {threads} ]]; then threads_per={threads}; fi
            if [[ "$threads_per" -lt 1 ]]; then threads_per=1; fi
            share=$(( {threads} / n_parallel ))
            extra=$(( {threads} % n_parallel ))
            if [[ "$share" -lt 1 ]]; then share=1; extra=0; fi
        fi
        i=0
        min_cpu={threads}
        max_cpu=1
        while IFS= read -r chunk; do
            cpu=$share
            if [[ "$i" -lt "$extra" ]]; then cpu=$(( share + 1 )); fi
            if [[ "$cpu" -gt "$threads_per" ]]; then cpu=$threads_per; fi
            printf '%d\n' "$cpu" > "$chunk.cpu"
            if [[ "$cpu" -lt "$min_cpu" ]]; then min_cpu=$cpu; fi
            if [[ "$cpu" -gt "$max_cpu" ]]; then max_cpu=$cpu; fi
            i=$(( i + 1 ))
        done < "$workdir/chunks.txt"
        if [[ "$min_cpu" -eq "$max_cpu" ]]; then cpu_range=$min_cpu; else cpu_range="$min_cpu-$max_cpu"; fi
        printf "Running up to %d cmscan jobs at once, %s threads each, largest chunk first (%s CPUs visible)\\n" \
            "$n_parallel" "$cpu_range" "${{n_cpus:-unknown}}"

        # Run cmscan per chunk
        xargs -P "$n_parallel" -I {{}} bash -c '
                cmscan --cpu "$(cat "{{}}.cpu")" \
                    -Z '"$search_space"' \
                    '"$threshold_flag"' \
                    --rfam --nohmmonly --fmt 2 \
                    --tblout "{{}}.tblout" \
                    --clanin {input.rfam_clanin} \
                    {input.rfam_cm} \
                    {{}} > /dev/null
            ' < "$workdir/chunks.txt"

        # Merge tblout results: keep header from first file, concatenate data lines,
        # remove lower-scoring clan overlaps (marked with " = " in olp column)
        printf "Merging and filtering Infernal results\\n"
        # The tblouts listed by find, like the chunks (a glob skips dot-named
        # files, whose hits were dropped).
        head -2 "$(find "$chroms_dir" -name '*.tblout' | head -1)" > {output.tblout}
        find "$chroms_dir" -name '*.tblout' -exec cat {{}} + | grep -v '^#' | grep -v ' = ' \
            | sort -k16,16g >> {output.tblout} || true

        # Count significant hits
        # grep -c prints 0 and exits 1 when nothing matches, so "|| echo 0"
        # gave two lines and printf failed the job on a genome with no hit.
        n_hits=$(grep -vc '^#' {output.tblout} || true)
        printf "Found %d structural RNA loci\\n" "$n_hits"

        if [[ "$n_hits" -eq 0 ]]; then
            printf "WARNING: no structural RNA found for {wildcards.ref_genome}: its FASTA is empty, and its sRNA reads will not be depleted.\\n" >&2
            touch {output.structural_fa}
        else
            # Convert tblout to BED (0-based coords)
            awk '$0 !~ /^#/ {{
                chrom = $4; start = $10; end = $11; name = $2; strand = $12
                if (strand == "+") {{ s = start - 1; e = end }}
                else {{ s = end - 1; e = start }}
                printf "%s\\t%d\\t%d\\t%s::%s:%d-%d(%s)\\t0\\t%s\\n",
                    chrom, s, e, name, chrom, s, e, strand, strand
            }}' {output.tblout} \
                | sort -k1,1 -k2,2n > "$workdir/structural.bed"

            # Extract sequences
            bedtools getfasta -fi {input.fasta} -bed "$workdir/structural.bed" \
                -s -name -fo {output.structural_fa}
        fi

        printf "Structural RNA database built: %s\\n" "{output.structural_fa}"
        }} 2>&1 | tee -a "{log}"
        """

# build_structural_rna_db above annotates every Rfam family (its FASTA holds
# all hits and is no longer what sRNA depletion uses). Its shell is edited
# only when a change needs it: each edit trips Snakemake's code
# rerun-trigger and re-runs cmscan, the slow step, for every genome. The
# class selection lives in its own cheap rule below, so changing
# structural_rna_classes reruns only this, the bowtie2 index and the sRNA
# steps downstream of it.

rule download_rfam_family_table:
    output:
        family = f"{GENOMES_DIR}/rfam/{{rfam_release}}/family.txt.gz"
    wildcard_constraints:
        rfam_release = r"\d+\.\d+"
    log:
        os.path.join(REPO_FOLDER, RESULTS_DIR, "logs", "download_rfam_family_table_{rfam_release}.log")
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Downloading Rfam {wildcards.rfam_release} family table (family class annotations)\\n"
        mkdir -p "$(dirname {output.family})"
        {RFAM_CURL} -o {output.family} {RFAM_FTP}/{wildcards.rfam_release}/database_files/family.txt.gz
        }} 2>&1 | tee -a "{log}"
        """

rule select_structural_rna_classes:
    input:
        fasta = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa",
        fai = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}.fa.fai",
        tblout = f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/rfam_{{rfam_release}}/infernal.tblout",
        family = f"{GENOMES_DIR}/rfam/{{rfam_release}}/family.txt.gz"
    output:
        bed = f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/rfam_{{rfam_release}}/structural_rnas_selected.bed",
        structural_fa = f"{GENOMES_DIR}/structural_RNAs/{{ref_genome}}/rfam_{{rfam_release}}/structural_rnas_selected.fa"
    wildcard_constraints:
        ref_genome = "[^/]+",
        rfam_release = r"\d+\.\d+"
    params:
        selection = STRUCTURAL_RNA_SELECTION,
        script = os.path.join(REPO_FOLDER, "workflow", "scripts", "rfam_classes.py")
    log:
        return_log_env("{ref_genome}", "structural_rna_select_rfam{rfam_release}")
    conda: CONDA_ENV
    shell:
        """
        {{
        printf "Selecting Rfam classes for {wildcards.ref_genome} structural RNA depletion\\n"
        python {params.script} --family-table {input.family} --tblout {input.tblout} \
            --selection "{params.selection}" --out-bed {output.bed}
        if [[ -s {output.bed} ]]; then
            bedtools getfasta -fi {input.fasta} -bed {output.bed} \
                -s -name -fo {output.structural_fa}
        else
            printf "WARNING: no Rfam hit selected for {wildcards.ref_genome}: its FASTA is empty, and its sRNA reads will not be depleted.\\n" >&2
            : > {output.structural_fa}
        fi
        }} 2>&1 | tee -a "{log}"
        """

def alt_te_source(wildcards):
    """Source of <G>__TE_file_<tag>.bed: the run's alt_te_file, if that's its tag."""
    g = wildcards.ref_genome
    if te_suffix(g) != "_" + wildcards.te_tag:
        raise ValueError(
            f"{g}__TE_file_{wildcards.te_tag}.bed was requested, but this run's "
            f"alternative TE file for {g} is "
            f"{config['genomes'].get(g, {}).get(ALT_TE_KEY) or 'not set'}"
            f"{' (tag ' + te_suffix(g)[1:] + ')' if te_suffix(g) else ''}."
        )
    return config["genomes"][g][ALT_TE_KEY]

# The TE-preparation shell is shared by the options-file annotation and an
# alternative one given for a run (alt_te_file, `epicc --te-file`). It is kept
# as a string, byte-identical to what check_te_file always ran, so moving it
# here does not trip Snakemake's code rerun-trigger on existing TE files.
TE_PREP_SHELL = """
        {{
        te_src="{params.te_file}"

        # If URL, download first to a temp file, then treat as local
        if [[ "$te_src" == http://* || "$te_src" == https://* ]]; then
            printf "\nDownloading TE file from URL: $te_src\n"
            url_path="${{te_src%%\\?*}}"
            dl_ext="${{url_path##*/}}"
            tmpfile=$(mktemp --suffix=".$dl_ext")
            trap 'rm -f "$tmpfile"' EXIT
            curl --fail --silent --show-error --location --max-redirs 5 \
                 --retry 3 --retry-delay 5 --connect-timeout 30 --max-time 1800 \
                 --proto '=https,http' -o "$tmpfile" "$te_src"
            te_src="$tmpfile"
        fi

        # Determine format and convert to BED6
        if [[ "$te_src" == *.gff3.gz || "$te_src" == *.gff.gz ]]; then
            printf "\nGFF3 TE annotation found, converting to BED6: $te_src\n"
            pigz -p {threads} -dc "$te_src" | awk -F'\t' 'BEGIN{{OFS="\t"}} /^[^#]/ && NF>=9 {{
                id = ""
                n = split($9, attrs, ";")
                for (i=1; i<=n; i++) {{
                    if (attrs[i] ~ /^ID=/) {{ sub(/^ID=/, "", attrs[i]); id = attrs[i] }}
                }}
                if (id == "") id = "TE_" NR
                score = ($6 == "." ? "0" : $6)
                print $1, $4-1, $5, id, score, $7
            }}' > {output.te_file}
        elif [[ "$te_src" == *.gff3 || "$te_src" == *.gff ]]; then
            printf "\nUncompressed GFF3 TE annotation found, converting to BED6: $te_src\n"
            awk -F'\t' 'BEGIN{{OFS="\t"}} /^[^#]/ && NF>=9 {{
                id = ""
                n = split($9, attrs, ";")
                for (i=1; i<=n; i++) {{
                    if (attrs[i] ~ /^ID=/) {{ sub(/^ID=/, "", attrs[i]); id = attrs[i] }}
                }}
                if (id == "") id = "TE_" NR
                score = ($6 == "." ? "0" : $6)
                print $1, $4-1, $5, id, score, $7
            }}' "$te_src" > {output.te_file}
        elif [[ ! -s "$te_src" ]]; then
            printf "\nThe TE file for {wildcards.ref_genome} does not exist:\n $te_src\n"
            exit 1
        elif [[ "$te_src" == *.bed.gz ]]; then
            printf "\nGzipped TE file found: $te_src\n"
            pigz -p {threads} -dc "$te_src" > {output.te_file}
        elif [[ "$te_src" == *.bed ]]; then
            printf "\nUnzipped TE file found: $te_src\n"
            cp "$te_src" {output.te_file}
        else
            printf "\nExtension of TE file unknown, should be .bed(.gz) or .gff3(.gz):\n $te_src\n"
            exit 1
        fi

        # Transliterate non-ASCII characters (e.g. Greek letters in TE names)
        # to avoid deeptools computeMatrix assertion errors on region files.
        python {params.to_ascii} < {output.te_file} > {output.te_file}.tmp \
            && mv {output.te_file}.tmp {output.te_file}

        # Validate uniqueness of TE names (column 4)
        tot=$(cat {output.te_file} | wc -l)
        unique=$(cat {output.te_file} | cut -f4 | sort -u | wc -l)
        if [[ ${{unique}} -ne ${{tot}} ]]; then
            printf "\nNot all the names of TEs are unique. This is required for follow-up. Remove redundant rows or add unique identifiers.\n"
            exit 1
        fi
        }} 2>&1 | tee -a "{log}"
        """

rule check_te_file:
    output:
        te_file = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}__TE_file.bed"
    params:
        te_file    = lambda wildcards: config["genomes"][wildcards.ref_genome]['te_file'],
        ref_genome = lambda wildcards: wildcards.ref_genome,
        to_ascii   = os.path.join(REPO_FOLDER, "workflow", "scripts", "to_ascii.py")
    log:
        temp(return_log_env("{ref_genome}", "TEs"))
    conda: CONDA_ENV
    shell:
        TE_PREP_SHELL

rule check_alt_te_file:
    # <G>__TE_file_<tag>.bed for genomes.<G>.alt_te_file; the .source record
    # lets a later run with a different file of the same name pick a new tag
    # (te_files.resolve_te_tag) instead of overwriting this one.
    output:
        te_file = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}__TE_file_{{te_tag}}.bed",
        source  = f"{GENOMES_DIR}/{{ref_genome}}/{{ref_genome}}__TE_file_{{te_tag}}.source"
    wildcard_constraints:
        te_tag = r"[A-Za-z0-9_-]+"
    params:
        te_file    = lambda wildcards: alt_te_source(wildcards),
        ref_genome = lambda wildcards: wildcards.ref_genome,
        to_ascii   = os.path.join(REPO_FOLDER, "workflow", "scripts", "to_ascii.py")
    log:
        temp(return_log_env("{ref_genome}", "TEs_{te_tag}"))
    conda: CONDA_ENV
    shell:
        TE_PREP_SHELL + """
        printf '%s\\n' "{params.te_file}" > {output.source}
        """


# ---------------------------------------------------------------------------
# JASPAR motif databases for tomtom (workflow/scripts/jaspar.py)
# ---------------------------------------------------------------------------
# One database per genome, genomes.<G>.jaspar_db: auto (the JASPAR group of
# its taxonomy, from the checkpoint below), a group, a URL or a local path.
# Group files and URL downloads go in {genome_dir}/JASPAR/, shared by every
# genome that asks for the same file.
import json
from scripts import jaspar as _jaspar

# a boolean (motif_switches in the Snakefile); motifs_allreps only adds to it
_motifs_on = config["motifs"]
try:
    JASPAR_DBS, _jaspar_warnings = _jaspar.genome_settings(config, strict=_motifs_on)
    JASPAR_RELEASE, _jaspar_release_warnings = _jaspar.release_settings(
        config, f"{RESULTS_DIR}/.epicc", main=workflow.is_main_process,
        needed=_motifs_on, frozen=_RUN_LOCKED)
except ValueError as e:
    sys.exit(f"ERROR: {e}")
if workflow.is_main_process:
    for _w in _jaspar_warnings + _jaspar_release_warnings:
        print(f"WARNING: {_w}", file=sys.stderr)
JASPAR_DIR = f"{GENOMES_DIR}/JASPAR"
# In the shell text, not a param: a moved checkout or a reinstalled epicc
# would otherwise change the params and download every database again.
JASPAR_SCRIPT = os.path.join(REPO_FOLDER, "workflow", "scripts", "jaspar.py")
JASPAR_URLS = {_jaspar.url_file_name(v): v
               for kind, v in JASPAR_DBS.values() if kind == "url"}


def jaspar_group_file(group):
    return f"{JASPAR_DIR}/{_jaspar.group_file_name(JASPAR_RELEASE, group)}"


def jaspar_db_for(ref_genome):
    """The JASPAR MEME file tomtom reads for this genome's motifs.

    auto goes through the resolve_jaspar_group checkpoint, so only a genome
    that asks for it needs the taxonomy lookup.
    """
    kind, value = JASPAR_DBS.get(ref_genome, (_jaspar.AUTO, None))
    if kind == "path":
        return resolve_repo_data(value)
    if kind == "url":
        return f"{JASPAR_DIR}/{_jaspar.url_file_name(value)}"
    if kind == "group":
        return jaspar_group_file(value)
    group_json = checkpoints.resolve_jaspar_group.get(ref_genome=ref_genome).output.group
    with open(group_json) as fh:
        return jaspar_group_file(json.load(fh)["group"])


def _taxon_name(ref_genome):
    g = config["genomes"].get(ref_genome) or {}
    genus, species = str(g.get("genus") or "").strip(), str(g.get("species") or "").strip()
    return f"{genus} {species}" if genus and species else ""


checkpoint resolve_jaspar_group:
    # The lineage of the TaxId resolve_taxid found (for GO) gives the group;
    # resolve_taxid itself is left alone, so GO doesn't rerun. When it found
    # none, genus and species are looked up again here: its null may be a
    # network failure, and a null kept as all-taxa would stay for good.
    input:
        taxid_file = f"{GENOMES_DIR}/{{ref_genome}}/taxid.json"
    output:
        group = f"{GENOMES_DIR}/{{ref_genome}}/jaspar_group.json"
    params:
        name = lambda wildcards: _taxon_name(wildcards.ref_genome)
    log:
        os.path.join(REPO_FOLDER, RESULTS_DIR, "logs", "jaspar_group__{ref_genome}.log")
    conda: CONDA_ENV
    shell:
        """
        {{
        report=$(mktemp --suffix=.taxonomy.json)
        err=$(mktemp --suffix=.taxonomy.err)
        trap 'rm -f "$report" "$err"' EXIT
        taxid=$(python3 -c "import json; print(json.load(open('{input.taxid_file}')).get('ncbi_taxid') or '')")
        name="{params.name}"
        if [[ -n "$taxid" ]]; then
            source=taxid
            printf "Looking up the lineage of NCBI TaxId %s\\n" "$taxid"
            query="$taxid"
        elif [[ -n "$name" ]]; then
            source=name
            printf "No TaxId in taxid.json; looking up %s\\n" "$name"
            query="$name"
        else
            source=none
        fi
        if [[ "$source" != none ]] && ! datasets summary taxonomy taxon "$query" > "$report" 2> "$err"; then
            cat "$err" >&2
            # An unknown name is an answer; anything else (network, service)
            # fails the job so the next run retries.
            if [[ "$source" == name ]] && grep -q "is not recognized" "$err"; then
                source=unknown_name
            else
                printf "ERROR: the taxonomy lookup of %s failed; rerun, or set genomes.{wildcards.ref_genome}.jaspar_db\\n" "$query" >&2
                exit 1
            fi
        fi
        python3 "{JASPAR_SCRIPT}" group {input.taxid_file} "$report" {output.group} "$source"
        }} 2>&1 | tee -a "{log}"
        """

JASPAR_DOWNLOAD_SHELL = """
        {{
        tmpfile="{output.db}.dl.$$"
        trap 'rm -f "$tmpfile"' EXIT
        printf "Downloading JASPAR motifs: %s\\n" "{params.url}"
        curl --fail --silent --show-error --location --max-redirs 5 \\
             --retry 3 --retry-delay 5 --connect-timeout 30 --max-time 1800 \\
             --proto '=https,http' -o "$tmpfile" "{params.url}"
        python3 "{JASPAR_SCRIPT}" check "$tmpfile"
        mv "$tmpfile" {output.db}
        }} 2>&1 | tee -a "{log}"
        """

rule download_jaspar_group:
    output:
        db = f"{JASPAR_DIR}/{{jaspar_file}}"
    wildcard_constraints:
        jaspar_file = _jaspar.GROUP_FILE_RE
    params:
        url = lambda wildcards: _jaspar.url_from_group_file(wildcards.jaspar_file)
    log:
        os.path.join(REPO_FOLDER, RESULTS_DIR, "logs", "download_jaspar__{jaspar_file}.log")
    conda: CONDA_ENV
    shell:
        JASPAR_DOWNLOAD_SHELL

rule download_jaspar_url:
    output:
        db = f"{JASPAR_DIR}/{{jaspar_file}}"
    wildcard_constraints:
        jaspar_file = _jaspar.URL_FILE_RE
    params:
        url = lambda wildcards: JASPAR_URLS[wildcards.jaspar_file]
    log:
        os.path.join(REPO_FOLDER, RESULTS_DIR, "logs", "download_jaspar__{jaspar_file}.log")
    conda: CONDA_ENV
    shell:
        JASPAR_DOWNLOAD_SHELL
