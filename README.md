# Bioinformatics Coursework Workflows

Reusable scripts adapted from undergraduate bioinformatics coursework. The examples begin with user-supplied data and use QIIME 2, DESeq2, edgeR, or Seurat.

| Workflow | Input | Outputs and methods |
|---|---|---|
| [Full-length 16S HiFi](microbiome/hifi16s.sh) | Sample manifest and CCS FASTQ files | Cutadapt, DADA2, SILVA BLAST consensus, taxonomic bar plots, alpha and beta diversity, ANCOM-BC |
| [V3–V4 amplicon profiling](microbiome/v3v4_asv.sh) | Illumina paired-end FASTQ manifest | Primer trimming, quality summary, ASV table, representative sequences and denoising report |
| [Bulk RNA-seq preprocessing](transcriptomics/bulk_fastq_to_counts.sh) | Paired FASTQ, reference FASTA, GTF and adapters | Trimmomatic, HISAT2, samtools and featureCounts |
| [Bulk RNA-seq counts](transcriptomics/bulk_counts.R) | Raw gene count matrix or featureCounts output | DESeq2 sample QC, edgeR differential expression and gene lists |
| [Enrichment dot plot](transcriptomics/enrichment_dotplot.R) | DAVID functional annotation chart | GO or KEGG term visualization with ggplot2 |
| [Single-cell RNA-seq](transcriptomics/seurat_10x.R) | 10x gene expression matrix with gene symbols | QC, cell-cycle scoring, SCTransform, UMAP at two resolutions, cluster markers and cell counts |

## Full-length 16S HiFi

Use a QIIME 2 environment with Cutadapt and Python 3. The scripts were adapted from workflows executed with QIIME 2 2026.7 and 2026.10. Run the stages from a working directory where you want the outputs. The tab-separated sample manifest must contain `sample-id`, `absolute-filepath` and `Treatment`. Each sample must have one FASTQ file. The workflow uses a coursework 27F/1492R-family primer pair. Check the actual primers before applying it to another dataset.

```bash
bash microbiome/hifi16s.sh trim samples.tsv
bash microbiome/hifi16s.sh dada2
bash microbiome/hifi16s.sh taxonomy
bash microbiome/hifi16s.sh filter
bash microbiome/hifi16s.sh tree
```

Taxonomy uses `DB/silva-144-99-seqs.qza` and `DB/silva-144-99-tax.qza` by default. Supply matching artifacts with `SILVA_SEQS` and `SILVA_TAX` to change the release or location. Optionally set `SILVA_BLASTDB` to the matching indexed BLAST artifact. Inspect `HIFI_table_final_summary.qzv` for sample depths and choose an appropriate maximum depth for `rarefaction` and sampling depth for `diversity`. Use `bash microbiome/hifi16s.sh --help` for stage arguments. Use `RUN_PREFIX` consistently across stages for an additional run.

See the [full-length 16S HiFi coursework outputs](examples/microbiome/README.md) for taxonomic composition, Bray–Curtis PCoA, Shannon diversity, and DADA2 statistics.

## V3–V4 paired-end amplicons

The manifest has three tab-separated columns named `sample-id`, `forward-absolute-filepath`, and `reverse-absolute-filepath`.

```bash
bash microbiome/v3v4_asv.sh prepare samples_paired.tsv
bash microbiome/v3v4_asv.sh denoise 230 220
```

The truncation lengths above come from the coursework example. Inspect the quality report and retained R1/R2 overlap before using them with new data.

## Transcriptomics

See the [transcriptomics workflow guide](transcriptomics/README.md) for paired FASTQ preprocessing, DAVID dot plots, and the ClueGO workflow.

Run the R scripts from an R environment containing their dependencies. The bulk workflow uses DESeq2, edgeR, pheatmap, RColorBrewer and ggplot2. The single-cell workflow uses Seurat, dplyr, stringr, ggplot2 and patchwork. Gene symbol mapping for bulk analysis can use AnnotationDbi and the matching organism annotation package.

```bash
Rscript transcriptomics/bulk_counts.R /path/to/counts.tsv bulk_results Control Treated
Rscript transcriptomics/seurat_10x.R /path/to/10x_matrix scrna_results SampleA human
```

The bulk count script selects sample columns by literal substrings. Select unique group substrings with at least two samples each. The scRNA-seq script starts from a count matrix and runs PCA on the SCT assay before clustering. These templates were adapted for new inputs, so numerical results can differ from the classroom runs.

## Additional coursework

- Compared provided PICRUSt2-predicted pathway profiles in STAMP using PCA and Kruskal–Wallis tests.
- Reviewed Kraken2 taxonomic classification reports for paired-end shotgun sequencing reads.

## Verification

Shell syntax and selected input/output paths were checked locally. The reorganized R templates were reviewed against the source snippets. Run the workflows with your own inputs and inspect QC before using the results.
