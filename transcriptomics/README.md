# Transcriptomics Coursework Workflows

## Bulk RNA-seq

`bulk_fastq_to_counts.sh` runs Trimmomatic PE, builds a HISAT2 index, aligns reads, sorts and indexes BAM files with samtools, and runs featureCounts. It requires paired FASTQ files, a reference FASTA, a compatible GTF, and an adapter FASTA. Provide matching reference and annotation assemblies with matching contig names.

Prepare a tab-separated manifest with `sample_id`, `read1`, and `read2` in that order. Use absolute FASTQ paths and unique sample IDs. For group selection in the next step, use distinct substrings in the sample IDs, such as `Control_01` and `Treated_01`.

Run from the repository root with your own paths.

```bash
bash transcriptomics/bulk_fastq_to_counts.sh samples.tsv genome.fa genes.gtf adapters.fa bulk_alignment 2 0
Rscript transcriptomics/bulk_counts.R bulk_alignment/gene_counts.tsv bulk_results Control Treated
```

The final shell argument is featureCounts strandedness. Use 0 for unstranded, 1 for stranded, and 2 for reversely stranded data according to the library protocol. The coursework used 0. This workflow expects Subread with `--countReadPairs` support. The count analysis uses DESeq2 for sample QC and edgeR for differential expression. It expects at least two independent samples per group.

## Functional enrichment

Export the annotation chart from DAVID as TSV. The plotting script uses the exported raw p-values for visual ranking. Check multiple-testing-adjusted results before interpreting enrichment significance.

```bash
Rscript transcriptomics/enrichment_dotplot.R david_chart.tsv enrichment_dotplot.png 20
```

The coursework also used Cytoscape with ClueGO. Use the upregulated and downregulated gene lists from the count analysis as inputs. Choose the matching organism and identifier type in ClueGO and document the settings used for the network.

## Single-cell RNA-seq

```bash
Rscript transcriptomics/seurat_10x.R /path/to/10x_matrix scrna_results SampleA human
```

The Seurat script starts from a 10x count matrix, performs quality control, computes UMAP and clusters at resolutions 0.4 and 0.8, and exports cluster markers. Review marker combinations and the tissue context before assigning cell types.

## Verification

The shell wrapper was checked with shell syntax validation and mock command-line tools. The portable R templates have been reviewed for inputs and outputs. Course datasets, answer sheets, and full-scale runtime checks are outside this repository.
