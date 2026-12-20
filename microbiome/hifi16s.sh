#!/usr/bin/env bash
# Run with QIIME 2 and Cutadapt available in the current environment.
set -euo pipefail
export LC_ALL=C

usage() {
    cat <<'USAGE'
Usage: bash hifi16s.sh STAGE [ARGUMENTS]

  trim MANIFEST_TSV      Cutadapt, manifest, Treatment metadata, QIIME import and quality summary
  dada2                  DADA2, ASV table, representative sequences and denoising report
  taxonomy               SILVA BLAST classification and unfiltered bar plot
  filter                 Remove organelles and low-frequency ASVs, then summarize and plot
  tree                   MAFFT and FastTree
  rarefaction MAX_DEPTH  Plot rarefaction curves
  diversity DEPTH        Core metrics, four alpha group tests, Bray-Curtis visualization
  ancombc REFERENCE_GROUP  Collapse to genus and test against REFERENCE_GROUP

Outputs default to HIFI_*. For a separate run use, for example,
RUN_PREFIX=HIFI2 bash hifi16s.sh trim samples.tsv
and use the same RUN_PREFIX for later stages. Existing outputs are protected.
USAGE
}

stage=${1:-}
if [[ -z "$stage" || "$stage" == --help ]]; then
    usage
    exit 0
fi
shift

prefix=${RUN_PREFIX:-HIFI}
[[ "$prefix" =~ ^[A-Za-z][A-Za-z0-9_]*$ ]] || {
    printf 'RUN_PREFIX must start with a letter and contain only letters, numbers or underscores.\n' >&2
    exit 2
}

need() {
    for file in "$@"; do
        [[ -s "$file" ]] || { printf 'Missing or empty input: %s\n' "$file" >&2; return 1; }
    done
}

new_outputs() {
    for file in "$@"; do
        if [[ -e "$file" || -L "$file" ]]; then
            printf 'Output already exists: %s. Choose a different RUN_PREFIX for a new run.\n' "$file" >&2
            return 1
        fi
    done
}

case "$stage" in
    trim|ancombc)
        [[ $# -eq 1 ]] || { usage; exit 2; }
        ;;
    rarefaction|diversity)
        [[ $# -eq 1 && "${1:-}" =~ ^[1-9][0-9]*$ ]] || { usage; exit 2; }
        ;;
    *)
        [[ $# -eq 0 ]] || { usage; exit 2; }
        ;;
esac

command -v qiime >/dev/null || {
    printf 'Activate the QIIME 2 environment with conda activate qiime2.\n' >&2
    exit 1
}

metadata=${prefix}_metadata.tsv
trimmed=${prefix}_trimmed_reads.qza
table=${prefix}_table.qza
sequences=${prefix}_representative_sequences.qza
taxonomy=${prefix}_taxonomy.qza
final_table=${prefix}_table_final.qza
final_sequences=${prefix}_rep_seq_final.qza
tree=${prefix}_tree/rooted_tree.qza
core=${prefix}_core_metrics

case "$stage" in
    trim)
        command -v cutadapt >/dev/null || {
            printf 'Cutadapt is required. Activate qiime2 or install the course Cutadapt tool.\n' >&2
            exit 1
        }
        input_manifest=$1
        manifest=${prefix}_manifest.tsv
        need "$input_manifest"
        new_outputs "$manifest" "$metadata" "$trimmed" "${prefix}_trimmed_reads_summary.qzv"

        python3 - "$input_manifest" "$manifest" "$metadata" "$prefix" <<'VALIDATE_AND_TRIM'
import csv
import gzip
from pathlib import Path
import re
import subprocess
import sys

source, manifest, metadata, prefix = sys.argv[1:]
expected_header = ["sample-id", "absolute-filepath", "Treatment"]
with open(source, newline="", encoding="utf-8-sig") as stream:
    reader = csv.DictReader(stream, delimiter="\t")
    if reader.fieldnames != expected_header:
        sys.exit(f"Expected tab-separated columns: {expected_header}")
    rows = list(reader)
if not rows:
    sys.exit("The manifest contains no samples.")
sample_ids = set()
for row in rows:
    sample = row["sample-id"]
    if not sample or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample):
        sys.exit(f"Invalid sample identifier: {sample!r}")
    if sample in sample_ids or not row["Treatment"]:
        sys.exit(f"Duplicate sample or missing Treatment: {sample}")
    sample_ids.add(sample)
    raw_path = Path(row["absolute-filepath"])
    if not raw_path.is_absolute() or not raw_path.is_file():
        sys.exit(f"Provide an existing absolute FASTQ path for {sample}: {raw_path}")
    for output in (Path(f"{prefix}_trimmed_{sample}.fastq.gz"), Path(f"{prefix}_{sample}_cutadapt.log")):
        if output.exists() or output.is_symlink():
            sys.exit(f"Output already exists: {output}")

with open(manifest, "x", newline="") as manifest_stream, open(metadata, "x", newline="") as metadata_stream:
    writer = csv.writer(manifest_stream, delimiter="\t", lineterminator="\n")
    groups = csv.writer(metadata_stream, delimiter="\t", lineterminator="\n")
    writer.writerow(expected_header[:2])
    groups.writerow(["sample-id", "Treatment"])
    for row in rows:
        sample = row["sample-id"]
        output = Path(f"{prefix}_trimmed_{sample}.fastq.gz").resolve()
        log = Path(f"{prefix}_{sample}_cutadapt.log")
        with log.open("x") as report:
            subprocess.run([
                "cutadapt", "-g", "AGRGTTYGATYMTGGCTCAG...AAGTCGTAACAAGGTARCCGT",
                "--revcomp", "--discard-untrimmed", "--no-indels", "-e", "0.05",
                "-m", "1200", "-M", "1800", "-j", "1", "-o", str(output),
                row["absolute-filepath"],
            ], stdout=report, stderr=subprocess.STDOUT, check=True)
        with gzip.open(output, "rb") as reads:
            if not reads.read(1):
                sys.exit(f"No reads passed Cutadapt for {sample}. See {log}.")
        writer.writerow([sample, output])
        groups.writerow([sample, row["Treatment"]])
        for line in log.read_text().splitlines():
            if "Reads written" in line:
                print(sample, line.strip())
VALIDATE_AND_TRIM
        qiime tools import --type 'SampleData[SequencesWithQuality]' \
            --input-path "$manifest" --output-path "$trimmed" \
            --input-format SingleEndFastqManifestPhred33V2
        qiime demux summarize --i-data "$trimmed" \
            --o-visualization "${prefix}_trimmed_reads_summary.qzv"
        ;;
    dada2)
        stats=${prefix}_denoising_stats.qza
        need "$trimmed"
        new_outputs "$table" "$sequences" "$stats" "${prefix}_base_transition_stats.qza" \
            "${prefix}_representative_sequences.qzv" "${prefix}_feature_frequencies.qza" \
            "${prefix}_sample_frequencies.qza" "${prefix}_table_summary.qzv" \
            "${prefix}_dada_denoise.qzv"

        qiime dada2 denoise-single --i-demultiplexed-seqs "$trimmed" \
            --p-trunc-len 0 --p-max-ee 3 --p-n-threads 1 --p-n-reads-learn 4000 \
            --o-table "$table" --o-representative-sequences "$sequences" \
            --o-denoising-stats "$stats" --o-base-transition-stats "${prefix}_base_transition_stats.qza" \
            --verbose
        qiime feature-table tabulate-seqs --i-data "$sequences" \
            --o-visualization "${prefix}_representative_sequences.qzv"
        qiime feature-table summarize --i-table "$table" \
            --o-feature-frequencies "${prefix}_feature_frequencies.qza" \
            --o-sample-frequencies "${prefix}_sample_frequencies.qza" \
            --o-summary "${prefix}_table_summary.qzv"
        qiime metadata tabulate --m-input-file "$stats" \
            --o-visualization "${prefix}_dada_denoise.qzv"
        ;;
    taxonomy)
        ref_reads=${SILVA_SEQS:-DB/silva-144-99-seqs.qza}
        ref_tax=${SILVA_TAX:-DB/silva-144-99-tax.qza}
        need "$table" "$sequences" "$metadata" "$ref_reads" "$ref_tax"
        reference=(--i-reference-reads "$ref_reads")
        if [[ -n "${SILVA_BLASTDB:-}" ]]; then
            need "$SILVA_BLASTDB"
            reference=(--i-blastdb "$SILVA_BLASTDB")
        fi
        new_outputs "$taxonomy" "${prefix}_blast_hits.qza" "${prefix}_taxonomy_export" \
            "${prefix}_taxa_barplot_unfiltered.qzv"

        qiime feature-classifier classify-consensus-blast --i-query "$sequences" \
            "${reference[@]}" --i-reference-taxonomy "$ref_tax" \
            --p-perc-identity 0.97 --p-maxaccepts 10 --p-query-cov 0.95 \
            --o-classification "$taxonomy" --o-search-results "${prefix}_blast_hits.qza"
        qiime tools export --input-path "$taxonomy" --output-path "${prefix}_taxonomy_export"
        qiime taxa barplot --i-table "$table" --i-taxonomy "$taxonomy" \
            --m-metadata-file "$metadata" --o-visualization "${prefix}_taxa_barplot_unfiltered.qzv"
        ;;
    filter)
        taxa_filtered=${prefix}_table_taxa_filtered.qza
        need "$table" "$sequences" "$taxonomy" "$metadata"
        new_outputs "$taxa_filtered" "$final_table" "$final_sequences" \
            "${prefix}_rep_seq_final.qzv" "${prefix}_final_feature_frequencies.qza" \
            "${prefix}_final_sample_frequencies.qza" "${prefix}_table_final_summary.qzv" \
            "${prefix}_taxa_barplot_final.qzv"

        qiime taxa filter-table --i-table "$table" --i-taxonomy "$taxonomy" \
            --p-exclude mitochondria,chloroplast --o-filtered-table "$taxa_filtered"
        qiime feature-table filter-features --i-table "$taxa_filtered" \
            --p-min-frequency 5 --o-filtered-table "$final_table"
        qiime feature-table filter-seqs --i-data "$sequences" --i-table "$final_table" \
            --o-filtered-data "$final_sequences"
        qiime feature-table tabulate-seqs --i-data "$final_sequences" \
            --o-visualization "${prefix}_rep_seq_final.qzv"
        qiime feature-table summarize --i-table "$final_table" --m-metadata-file "$metadata" \
            --o-feature-frequencies "${prefix}_final_feature_frequencies.qza" \
            --o-sample-frequencies "${prefix}_final_sample_frequencies.qza" \
            --o-summary "${prefix}_table_final_summary.qzv"
        qiime taxa barplot --i-table "$final_table" --i-taxonomy "$taxonomy" \
            --m-metadata-file "$metadata" --o-visualization "${prefix}_taxa_barplot_final.qzv"
        ;;
    tree)
        need "$final_sequences"
        new_outputs "${prefix}_tree"
        qiime phylogeny align-to-tree-mafft-fasttree --i-sequences "$final_sequences" \
            --p-n-threads 1 --output-dir "${prefix}_tree"
        ;;
    rarefaction)
        need "$final_table" "$tree" "$metadata"
        new_outputs "${prefix}_rarefaction_curves.qzv"
        qiime diversity alpha-rarefaction --i-table "$final_table" --i-phylogeny "$tree" \
            --p-max-depth "$1" --p-steps 10 --m-metadata-file "$metadata" \
            --o-visualization "${prefix}_rarefaction_curves.qzv"
        ;;
    diversity)
        need "$final_table" "$tree" "$metadata"
        new_outputs "$core" "${prefix}_shannon.qzv" "${prefix}_bray_curtis.qzv" \
            "${prefix}_faith_pd_significance.qzv" "${prefix}_evenness_significance.qzv" \
            "${prefix}_observed_features_significance.qzv"

        qiime diversity core-metrics-phylogenetic --i-phylogeny "$tree" --i-table "$final_table" \
            --p-sampling-depth "$1" --p-n-jobs-or-threads 1 --m-metadata-file "$metadata" \
            --output-dir "$core"
        for metric in faith_pd evenness shannon observed_features; do
            output=${prefix}_${metric}_significance.qzv
            if [[ "$metric" == shannon ]]; then output=${prefix}_shannon.qzv; fi
            qiime diversity alpha-group-significance --i-alpha-diversity "$core/${metric}_vector.qza" \
                --m-metadata-file "$metadata" --o-visualization "$output"
        done
        qiime emperor plot --i-pcoa "$core/bray_curtis_pcoa_results.qza" \
            --m-metadata-file "$metadata" --o-visualization "${prefix}_bray_curtis.qzv"
        ;;
    ancombc)
        genus=${prefix}_table_genus.qza
        differentials=${prefix}_genus_differentials.qza
        need "$final_table" "$taxonomy" "$metadata"
        new_outputs "$genus" "$differentials" "${prefix}_genus_significant_barplot.qzv"

        qiime taxa collapse --i-table "$final_table" --i-taxonomy "$taxonomy" \
            --p-level 6 --o-collapsed-table "$genus"
        qiime composition ancombc --i-table "$genus" --m-metadata-file "$metadata" \
            --p-formula 'Treatment' --p-reference-levels "Treatment::$1" \
            --p-p-adj-method BH --p-prv-cut 0.10 --p-lib-cut 0 --p-alpha 0.05 \
            --o-differentials "$differentials"
        qiime composition da-barplot --i-data "$differentials" \
            --o-visualization "${prefix}_genus_significant_barplot.qzv"
        ;;
    *)
        usage
        exit 2
        ;;
esac
