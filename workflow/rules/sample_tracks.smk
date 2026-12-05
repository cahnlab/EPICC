# Per-replicate bigwig tracks in the sample cache (dev/docs/sample-uid-cache.md
# §14). Each replicate's tracks are built under the directory they read, in a
# track digest (w…, _track_settings in the Snakefile):
#
#   {uid}/{tdig}/{genome}/{adig}/{wdig}/coverage.bw        ChIP; ATAC (Tn5-shifted)
#   {uid}/{tdig}/{genome}/{rdig}/{wdig}/plus.bw, minus.bw, unstranded.bw   RNA
#   {uid}/{tdig}/{genome}/{kdig}/{wdig}/{size}nt__plus.bw, __minus.bw       sRNA
#   {cx dir}/{wdig}/CG.bw, CG__plus.bw, CG__minus.bw, ... mC (bisulfite or dmC)
#
# and linked into results/<env>/tracks/ under the names every consumer reads
# (link_track, link_mc_tracks). A renamed sample, or one reused in another
# analysis, then needs only links: not its BAM, which keep_final_bams: false
# releases, nor its CX report, which keep_cx_reports: false releases.
# Merged-replicate and fold-change tracks stay in results/ (they depend on an
# analysis or a control), made by the rules in the env files, which still make
# a replicate's tracks where it is not in the cache (ChIP and ATAC under
# aligned_bams). Those rules are constrained to the names they still make
# (MERGED_TRACK_NAME, REPLICATE_TRACKS_IN_RESULTS), and the links match only
# the names in TREE_TRACKS / TREE_MC_TRACKS, so this file is included after
# the Snakefile builds them. (ruleorder is no way out: Snakemake keeps the
# losing candidate job in the DAG and then calls the two ambiguous.)
#
# Like the other cache rules, these take their settings from TREE_DIGESTS only
# and no path into the checkout as a param or input (BG2BW goes into the shell
# text). Several jobs can write into one track directory at once (sRNA's
# sizes), so each scratch directory has a prefix of its own. RNA's stranded
# and unstranded tracks have digests of their own (strandedness changes only
# the stranded pair), so they sit in separate directories.

wildcard_constraints:
    wdig = TRACK_DIGEST_PATTERN

BG2BW = os.path.join(REPO_FOLDER, "workflow", "scripts", "bedgraph_to_bigwig.sh")

# A bisulfite extraction directory, or a dmC CX conversion directory.
MC_CX_DIR_PATTERN = (
    f"{UID_PATTERN}/{TRIM_DIGEST_PATTERN}/[^/]+/{BISMARK_DIGEST_PATTERN}/{EXTRACT_DIGEST_PATTERN}"
    f"|{UID_PATTERN}/[^/]+/(?:{MODBAM_DIGEST_PATTERN}/{PILEUP_DIGEST_PATTERN}"
    f"|{IMPORT_DIGEST_PATTERN})/{CX_DIGEST_PATTERN}")

def _track_chrom_sizes(wildcards):
    return f"{GENOMES_DIR}/{_settings(wildcards.wdig, 'genome')}/chrom.sizes"

rule track_coverage:
    # bamCoverage on the replicate's BAM: ChIP, and ATAC after the Tn5 shift
    # (the shifted BAM is scratch here; peak calling shifts its own).
    input:
        bam = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/final.bam",
        bai = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/final.bam.bai"
    output:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/{{wdig}}/coverage.bw"
    params:
        shift = lambda wildcards: "true" if "shift" in TREE_DIGESTS[wildcards.wdig] else "false",
        binsize = lambda wildcards: _settings(wildcards.wdig, "binsize"),
        extra = lambda wildcards: TREE_DIGESTS[wildcards.wdig].get("params", "")
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{adig}}/{{wdig}}/logs/coverage.log"
    conda: CONDA_ENV_CHIP
    shell:
        """
        {{
        dir=$(dirname "{output}")
        rm -rf "$dir"/work.coverage.*
        work=$(mktemp -d "$dir/work.coverage.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        bam="{input.bam}"
        if [[ "{params.shift}" == true ]]; then
            printf "\nApplying the Tn5 shift\n"
            alignmentSieve --ATACshift -b "{input.bam}" -p 1 -o /dev/stdout \
                | samtools sort -@ {threads} -T "$work/shift.sort" -o "$work/shifted.bam" -
            samtools index -@ {threads} "$work/shifted.bam"
            bam="$work/shifted.bam"
        fi
        printf "\nMaking the coverage bigwig with deeptools version:\n"
        deeptools --version
        bamCoverage -b "$bam" -o "$work/coverage.bw" -bs {params.binsize} -p {threads} {params.extra}
        mv "$work/coverage.bw" "{output}"
        }} 2>&1 | tee -a "{log}"
        """

# STAR's signal file for the multimap setting, as the env rules pick it.
STAR_SIGNAL = """case "{params.multimap}" in
            multiple) signal=UniqueMultiple ;;
            unique) signal=Unique ;;
            *) printf "ERROR: rna_tracks multimap must be multiple or unique, not %s\\n" "{params.multimap}"; exit 1 ;;
        esac"""

def _rna_track_params(key):
    return lambda wildcards: _settings(wildcards.wdig, key)

rule track_rna_stranded:
    input:
        bam = f"{RNA_ALIGN_DIR}/final.bam",
        chrom_sizes = _track_chrom_sizes
    output:
        plus = f"{RNA_ALIGN_DIR}/{{wdig}}/plus.bw",
        minus = f"{RNA_ALIGN_DIR}/{{wdig}}/minus.bw"
    params:
        param_bg = _rna_track_params("param_bg"),
        strandedness = _rna_track_params("strandedness"),
        multimap = _rna_track_params("multimap")
    log:
        f"{RNA_ALIGN_DIR}/{{wdig}}/logs/stranded.log"
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        dir=$(dirname "{output.plus}")
        rm -rf "$dir"/work.stranded.*
        work=$(mktemp -d "$dir/work.stranded.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        """ + STAR_SIGNAL + """
        case "{params.strandedness}" in
            forward) plus=str1; minus=str2 ;;
            reverse) plus=str2; minus=str1 ;;
            *) printf "ERROR: stranded tracks need rna_tracks strandedness forward or reverse, not %s\\n" "{params.strandedness}"; exit 1 ;;
        esac
        printf "\nMaking bedGraph files\n"
        STAR --runMode inputAlignmentsFromBAM --runThreadN {threads} --inputBAMfile "{input.bam}" \
            --outWigStrand Stranded {params.param_bg} --outFileNamePrefix "$work/"
        printf "\nConverting bedGraphs to bigWigs\n"
        for s in str1 str2; do
            bedSort "$work/Signal.$signal.$s.out.bg" "$work/$s.bg"
        done
        bash "{BG2BW}" "$work/$plus.bg" "{input.chrom_sizes}" "$work/plus.bw"
        bash "{BG2BW}" "$work/$minus.bg" "{input.chrom_sizes}" "$work/minus.bw"
        mv "$work/plus.bw" "{output.plus}"
        mv "$work/minus.bw" "{output.minus}"
        }} 2>&1 | tee -a "{log}"
        """

rule track_rna_unstranded:
    input:
        bam = f"{RNA_ALIGN_DIR}/final.bam",
        chrom_sizes = _track_chrom_sizes
    output:
        f"{RNA_ALIGN_DIR}/{{wdig}}/unstranded.bw"
    params:
        param_bg = _rna_track_params("param_bg"),
        multimap = _rna_track_params("multimap")
    log:
        f"{RNA_ALIGN_DIR}/{{wdig}}/logs/unstranded.log"
    conda: CONDA_ENV_RNA
    shell:
        """
        {{
        dir=$(dirname "{output}")
        rm -rf "$dir"/work.unstranded.*
        work=$(mktemp -d "$dir/work.unstranded.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        """ + STAR_SIGNAL + """
        printf "\nMaking bedGraph files\n"
        STAR --runMode inputAlignmentsFromBAM --runThreadN {threads} --inputBAMfile "{input.bam}" \
            --outWigStrand Unstranded {params.param_bg} --outFileNamePrefix "$work/"
        printf "\nConverting bedGraphs to bigWigs\n"
        bedSort "$work/Signal.$signal.str1.out.bg" "$work/str1.bg"
        bash "{BG2BW}" "$work/str1.bg" "{input.chrom_sizes}" "$work/unstranded.bw"
        mv "$work/unstranded.bw" "{output}"
        }} 2>&1 | tee -a "{log}"
        """

rule track_srna:
    # One read size of the condensed alignment, per strand, by ShortTracks;
    # minus-strand values made positive. A strand with no reads at the size
    # gets an all-zero track.
    input:
        bam = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/condensed.bam",
        chrom_sizes = _track_chrom_sizes
    output:
        plus = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/{{wdig}}/{{size}}nt__plus.bw",
        minus = f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/{{wdig}}/{{size}}nt__minus.bw"
    wildcard_constraints:
        size = r"\d+"
    log:
        f"{SAMPLES_DIR}/{{uid}}/{{tdig}}/{{genome}}/{{kdig}}/{{wdig}}/logs/{{size}}nt.log"
    conda: CONDA_ENV_SRNA
    shell:
        """
        {{
        dir=$(dirname "{output.plus}")
        rm -rf "$dir"/work.{wildcards.size}nt.*
        work=$(mktemp -d "$dir/work.{wildcards.size}nt.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        printf "Getting stranded coverage of {wildcards.size}nt reads\n"
        samtools view -h "{input.bam}" | awk -v n={wildcards.size} '(length($10) == n) || $1 ~ /^@/' \
            | samtools view -b -o "$work/sized.bam" -
        samtools index "$work/sized.bam"
        ShortTracks --mode simple --stranded --bamfile "$work/sized.bam"
        # Each strand on its own: ShortTracks writes no bigwig for a strand
        # with no reads at this size, and the other strand may still have
        # some. ShortTracks also writes chromosomes with reads only, so both
        # tracks are re-derived through the padding converter.
        for s in p m; do
            if [[ -f "$work/sized_$s.bw" ]]; then
                bigWigToBedGraph "$work/sized_$s.bw" "$work/$s.bg"
            else
                printf "No %s-strand reads at {wildcards.size}nt: all-zero track\n" "$s"
                : > "$work/$s.bg"
            fi
        done
        bash "{BG2BW}" "$work/p.bg" "{input.chrom_sizes}" "$work/plus.bw"
        awk -v OFS="\\t" '{{print $1,$2,$3,-$4}}' "$work/m.bg" > "$work/m_rev.bg"
        if [[ -s "$work/m_rev.bg" ]]; then
            bedSort "$work/m_rev.bg" "$work/m_sort.bg"
        else
            : > "$work/m_sort.bg"
        fi
        bash "{BG2BW}" "$work/m_sort.bg" "{input.chrom_sizes}" "$work/minus.bw"
        mv "$work/plus.bw" "{output.plus}"
        mv "$work/minus.bw" "{output.minus}"
        }} 2>&1 | tee -a "{log}"
        """

MC_TRACK_FILES = [f"{c}{s}" for c in ("CG", "CHG", "CHH") for s in ("", "__plus", "__minus")]
MC_TRACK_FILES_SH = " ".join(MC_TRACK_FILES)

rule track_mc:
    # Per-context methylation tracks from the CX report, combined and per
    # strand. Contexts outside methylation_contexts get all-zero tracks (the
    # plot rules expect every file).
    input:
        cx = f"{SAMPLES_DIR}/{{cxdir}}/CX_report.txt.gz",
        chrom_sizes = _track_chrom_sizes
    output:
        [f"{SAMPLES_DIR}/{{cxdir}}/{{wdig}}/{f}.bw" for f in MC_TRACK_FILES]
    wildcard_constraints:
        cxdir = MC_CX_DIR_PATTERN
    params:
        contexts = lambda wildcards: " ".join(_settings(wildcards.wdig, "contexts")),
        # named by its UID, as convert_dmc_cx is, never a Sample_ID
        label = lambda wildcards: (f"{wildcards.cxdir.split('/')[0]} "
                                   "(epicc cache status names its samples)")
    log:
        f"{SAMPLES_DIR}/{{cxdir}}/{{wdig}}/logs/tracks.log"
    conda: CONDA_ENV_MC
    shell:
        """
        {{
        dir=$(dirname "{output[0]}")
        rm -rf "$dir"/work.*
        work=$(mktemp -d "$dir/work.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        active=" {params.contexts} "
        for c in CG CHG CHH; do
            : > "$work/$c.bg"; : > "$work/${{c}}__plus.bg"; : > "$work/${{c}}__minus.bg"
        done
        zcat "{input.cx}" | awk -v OFS="\\t" -v dir="$work" '
            ($4+$5) > 0 && ($6=="CG" || $6=="CHG" || $6=="CHH") {{
                v = $4/($4+$5)*100
                print $1, $2-1, $2, v > (dir "/" $6 ".bg")
                if ($3=="+") print $1, $2-1, $2, v > (dir "/" $6 "__plus.bg")
                else if ($3=="-") print $1, $2-1, $2, v > (dir "/" $6 "__minus.bg")
            }}'
        # No covered cytosine anywhere is a failed sample, not a result: stop
        # here, where the cause is plain, rather than in metilene.
        if ! [[ -s "$work/CG.bg" || -s "$work/CHG.bg" || -s "$work/CHH.bg" ]]; then
            printf "\nERROR: %s has no covered cytosine in any context.\n" "{params.label}"
            printf "The CX report is all-zero coverage, so mapping produced no usable reads.\n"
            printf "Check results/mC/reports for this sample: an empty input FASTQ (a run\n"
            printf "whose real layout does not match Read_layout is the usual cause) or a\n"
            printf "failed alignment both end up here.\n"
            exit 1
        fi
        for c in CG CHG CHH; do
            if [[ "$active" != *" $c "* ]]; then
                printf "\nContext $c not in methylation_contexts: all-zero tracks\n"
                : > "$work/$c.bg"; : > "$work/${{c}}__plus.bg"; : > "$work/${{c}}__minus.bg"
            fi
            for f in "$c" "${{c}}__plus" "${{c}}__minus"; do
                bash "{BG2BW}" "$work/$f.bg" "{input.chrom_sizes}" "$work/$f.bw"
            done
        done
        for f in {MC_TRACK_FILES_SH}; do
            mv "$work/$f.bw" "$dir/$f.bw"
        done
        }} 2>&1 | tee -a "{log}"
        """

# --- Links into results/<env>/tracks/ -----------------------------------------

rule link_track:
    input:
        lambda wildcards: TREE_TRACKS[wildcards.track]
    output:
        f"{RESULTS_DIR}/{{track}}.bw"
    wildcard_constraints:
        track = TRACK_LINK_PATTERN
    params:
        target = _rel_link
    localrule: True
    shell:
        """
        ln -sfn "{params.target}" "{output}"
        """

rule link_mc_tracks:
    input:
        lambda wildcards: [f"{TREE_MC_TRACKS[wildcards.sample_name]}/{f}.bw" for f in MC_TRACK_FILES]
    output:
        *[f"{RESULTS_DIR}/mC/tracks/{{sample_name}}__{f}.bw" for f in MC_TRACK_FILES],
        touch = f"{RESULTS_DIR}/mC/chkpts/bigwig__{{sample_name}}.done"
    wildcard_constraints:
        sample_name = MC_TRACK_NAME_PATTERN
    params:
        target = _rel_link
    localrule: True
    shell:
        """
        targets=({params.target})
        links=({output})
        for i in "${{!targets[@]}}"; do
            ln -sfn "${{targets[$i]}}" "${{links[$i]}}"
        done
        touch "{output.touch}"
        """
