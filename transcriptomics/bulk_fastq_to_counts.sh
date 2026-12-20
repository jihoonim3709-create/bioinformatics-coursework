#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

usage() {
    printf '%s\n' \
        'Usage: bash bulk_fastq_to_counts.sh samples.tsv genome.fa annotation.gtf adapters.fa output_dir [threads] [strandedness]' \
        'The manifest requires the tab-separated columns sample_id, read1, read2.' \
        'Use absolute FASTQ paths. Reference FASTA and GTF must be uncompressed and use matching contig names.' \
        'Set TRIMMOMATIC_JAR for a JAR installation. Strandedness defaults to 0 (unstranded).'
}

if [[ "${1:-}" == --help ]]; then
    usage
    exit 0
fi
if [[ $# -lt 5 || $# -gt 7 ]]; then
    usage >&2
    exit 2
fi

manifest=$1
reference=$2
annotation=$3
adapters=$4
out=$5
threads=${6:-2}
strand=${7:-0}

for input in "$manifest" "$reference" "$annotation" "$adapters"; do
    [[ -f "$input" && -s "$input" ]] || { printf 'Missing or empty input: %s\n' "$input" >&2; exit 1; }
done
[[ "$reference" != *.gz && "$annotation" != *.gz ]] || { usage >&2; exit 2; }

[[ "$threads" =~ ^[1-9][0-9]*$ && "$strand" =~ ^[012]$ ]] || { usage >&2; exit 2; }
for tool in hisat2-build hisat2 samtools featureCounts; do
    command -v "$tool" >/dev/null || { printf 'Command not found: %s\n' "$tool" >&2; exit 1; }
done

if [[ -n "${TRIMMOMATIC_JAR:-}" ]]; then
    [[ -s "$TRIMMOMATIC_JAR" ]] && command -v java >/dev/null || {
        printf 'TRIMMOMATIC_JAR must point to an existing JAR and java must be on PATH.\n' >&2
        exit 1
    }
    trim=(java -jar "$TRIMMOMATIC_JAR" PE)
elif command -v TrimmomaticPE >/dev/null; then
    trim=(TrimmomaticPE)
elif command -v trimmomatic >/dev/null; then
    trim=(trimmomatic PE)
else
    printf 'Install Trimmomatic or supply TRIMMOMATIC_JAR.\n' >&2
    exit 1
fi

sample_ids=()
reads1=()
reads2=()
declare -A seen=()
{
    IFS= read -r header
    [[ "${header%$'\r'}" == $'sample_id\tread1\tread2' ]] || {
        printf 'Expected a tab-separated sample_id, read1, read2 header.\n' >&2
        exit 1
    }
    while IFS= read -r row || [[ -n "$row" ]]; do
        row=${row%$'\r'}
        [[ -n "$row" ]] || continue
        if [[ ! "$row" =~ ^([A-Za-z0-9][A-Za-z0-9_.-]*)$'\t'(/[^$'\t']+)$'\t'(/[^$'\t']+)$ ]]; then
            printf 'Invalid sample identifier or FASTQ path in manifest row: %s\n' "$row" >&2
            exit 1
        fi
        sample=${BASH_REMATCH[1]}
        read1=${BASH_REMATCH[2]}
        read2=${BASH_REMATCH[3]}
        [[ -z "${seen[$sample]+x}" && "$read1" != "$read2" ]] || {
            printf 'Duplicate sample ID or identical FASTQ paths for %s.\n' "$sample" >&2
            exit 1
        }
        [[ -f "$read1" && -s "$read1" && -f "$read2" && -s "$read2" ]] || {
            printf 'Missing or empty FASTQ for %s.\n' "$sample" >&2
            exit 1
        }
        seen[$sample]=1
        sample_ids+=("$sample")
        reads1+=("$read1")
        reads2+=("$read2")
    done
} < "$manifest"
(("${#sample_ids[@]}" > 0)) || { printf 'Manifest contains no samples.\n' >&2; exit 1; }

mkdir -- "$out"
mkdir -p -- "$out/index" "$out/trimmed" "$out/bam" "$out/log"
index="$out/index/genome"
hisat2-build -p "$threads" "$reference" "$index" > "$out/log/hisat2-build.log" 2>&1

bams=()
for i in "${!sample_ids[@]}"; do
    sample=${sample_ids[$i]}
    prefix="$out/trimmed/$sample"
    bam="$out/bam/$sample.bam"
    printf 'Processing %s\n' "$sample"
    "${trim[@]}" -threads "$threads" "${reads1[$i]}" "${reads2[$i]}" \
        "${prefix}_R1_paired.fq.gz" "${prefix}_R1_unpaired.fq.gz" \
        "${prefix}_R2_paired.fq.gz" "${prefix}_R2_unpaired.fq.gz" \
        "ILLUMINACLIP:$adapters:2:30:10:2:True" LEADING:3 TRAILING:3 MINLEN:36 \
        > "$out/log/$sample.trimmomatic.log" 2>&1

    hisat2 -p "$threads" -x "$index" \
        -1 "${prefix}_R1_paired.fq.gz" -2 "${prefix}_R2_paired.fq.gz" \
        2> "$out/log/$sample.hisat2.log" | samtools sort -o "$bam" -
    samtools quickcheck "$bam"
    samtools index "$bam"
    bams+=("$bam")
done

featureCounts -T "$threads" -p --countReadPairs -s "$strand" -t exon -g gene_id \
    -a "$annotation" -o "$out/gene_counts.tsv" "${bams[@]}" \
    > "$out/log/featureCounts.log" 2>&1
printf 'Count table: %s\n' "$out/gene_counts.tsv"
