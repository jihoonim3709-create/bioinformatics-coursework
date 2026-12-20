#!/usr/bin/env bash
set -euo pipefail

usage() {
    printf '%s\n' \
        'Usage: bash v3v4_asv.sh prepare V3V4_input_list.txt' \
        '       bash v3v4_asv.sh denoise 230 220'
}

check_new_outputs() {
    for output in "$@"; do
        if [[ -e "$output" || -L "$output" ]]; then
            printf 'Output already exists: %s\n' "$output" >&2
            return 1
        fi
    done
}

command -v qiime >/dev/null || {
    printf 'Activate your QIIME 2 Conda environment first.\n' >&2
    exit 1
}

case "${1:-}" in
    prepare)
        [[ $# -eq 2 ]] || { usage; exit 2; }
        manifest=$2
        imported=V3V4_paired_reads.qza
        trimmed=V3V4_trimmed_reads.qza
        trim_summary=V3V4_trimmed_reads_summary.qzv
        primer_forward=CCTACGGGNGGCWGCAG
        primer_reverse=GACTACHVGGGTATCTAATCC

        check_new_outputs "$imported" "$trimmed" "$trim_summary" V3V4_trim_stats.qza
        python3 - "$manifest" <<'PY'
import csv
import os
from pathlib import Path
import sys

required = ["sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"]
manifest = Path(sys.argv[1])
if not manifest.is_file():
    sys.exit(f"Manifest not found: {manifest}")

seen_samples = set()
seen_files = set()
with manifest.open(encoding="utf-8-sig", newline="") as source:
    records = csv.DictReader(source, delimiter="\t")
    if records.fieldnames != required:
        sys.exit("Expected a tab-separated manifest with columns: " + ", ".join(required))
    for line_number, record in enumerate(records, start=2):
        if None in record or any(not record[column] for column in required):
            sys.exit(f"Incomplete or malformed manifest row {line_number}.")
        sample_id = record["sample-id"]
        if sample_id in seen_samples:
            sys.exit(f"Duplicate sample ID: {sample_id}")
        seen_samples.add(sample_id)
        for column in required[1:]:
            path = Path(os.path.expandvars(record[column]))
            if not path.is_absolute() or not path.is_file() or path.stat().st_size == 0:
                sys.exit(f"{sample_id}: {column} must identify an existing, nonempty FASTQ: {path}")
            resolved = path.resolve()
            if resolved in seen_files:
                sys.exit(f"FASTQ appears more than once in the manifest: {path}")
            seen_files.add(resolved)
if not seen_samples:
    sys.exit("The manifest has no samples.")
print(f"Manifest checked: {len(seen_samples)} samples, {len(seen_files)} FASTQ files.")
PY

        cutadapt_help=$(qiime cutadapt trim-paired --help)
        cutadapt_outputs=()
        if [[ "$cutadapt_help" == *--o-stats* ]]; then
            cutadapt_outputs=(--o-stats V3V4_trim_stats.qza)
        fi

        qiime tools import \
            --type 'SampleData[PairedEndSequencesWithQuality]' \
            --input-path "$manifest" \
            --input-format PairedEndFastqManifestPhred33V2 \
            --output-path "$imported"

        qiime cutadapt trim-paired \
            --i-demultiplexed-sequences "$imported" \
            --p-front-f "$primer_forward" \
            --p-front-r "$primer_reverse" \
            --p-cores 1 \
            --o-trimmed-sequences "$trimmed" \
            "${cutadapt_outputs[@]}"

        qiime demux summarize \
            --i-data "$trimmed" \
            --o-visualization "$trim_summary"

        printf 'Review forward/reverse quality before denoising: qiime tools view %s\n' "$trim_summary"
        ;;
    denoise)
        [[ $# -eq 3 && "$2" =~ ^[0-9]+$ && "$3" =~ ^[0-9]+$ ]] || { usage; exit 2; }
        [[ -s V3V4_trimmed_reads.qza ]] || {
            printf 'V3V4_trimmed_reads.qza is missing. Run prepare first.\n' >&2
            exit 1
        }
        check_new_outputs V3V4_table.qza V3V4_representative_sequences.qza \
            V3V4_denoising_stats.qza V3V4_base_transition_stats.qza \
            V3V4_denoising_stats.qzv V3V4_representative_sequences.qzv

        dada_help=$(qiime dada2 denoise-paired --help)
        dada_outputs=()
        if [[ "$dada_help" == *--o-base-transition-stats* ]]; then
            dada_outputs=(--o-base-transition-stats V3V4_base_transition_stats.qza)
        fi

        qiime dada2 denoise-paired \
            --i-demultiplexed-seqs V3V4_trimmed_reads.qza \
            --p-trunc-len-f "$2" \
            --p-trunc-len-r "$3" \
            --p-n-threads 1 \
            --o-table V3V4_table.qza \
            --o-representative-sequences V3V4_representative_sequences.qza \
            --o-denoising-stats V3V4_denoising_stats.qza \
            "${dada_outputs[@]}"

        qiime metadata tabulate \
            --m-input-file V3V4_denoising_stats.qza \
            --o-visualization V3V4_denoising_stats.qzv

        qiime feature-table tabulate-seqs \
            --i-data V3V4_representative_sequences.qza \
            --o-visualization V3V4_representative_sequences.qzv

        printf '%s\n' 'ASV count table: V3V4_table.qza' \
            'ASV representative sequences: V3V4_representative_sequences.qza' \
            'Review per-sample merged and non-chimeric counts: qiime tools view V3V4_denoising_stats.qzv'
        ;;
    *)
        usage
        exit 2
        ;;
esac
