# Full-length 16S HiFi coursework outputs

These QIIME 2 visualizations summarize six coursework samples, with three samples each from Region1 and Region4.

## Taxonomic composition

![Stacked relative abundances at the phylum level for six samples, including unassigned reads](silva144-phylum-composition.png)

The preview shows the phylum level of the SILVA 144 SSURef NR99 bar plot, including the unassigned fraction. Use the interactive visualization to browse other taxonomic levels.

## Bray–Curtis PCoA

![Bray–Curtis PCoA of six samples colored by region](bray-curtis-pcoa.png)

This is a static view of the first two axes using the display coordinates in the Emperor visualization.

## QIIME 2 visualizations

| File | Contents |
|---|---|
| [DADA2 denoising statistics](1_dada_denoise_CLASS.qzv) | Read counts retained at each denoising stage |
| [Shannon alpha diversity](2_shannon_CLASS.qzv) | Within-sample diversity by region |
| [Bray–Curtis PCoA](4_bray_curtis_CLASS.qzv) | Interactive ordination of between-sample dissimilarities |
| [SILVA 144 taxonomic bar plot](6_taxa_barplot_SILVA144.qzv) | Relative taxonomic composition by sample |

Open a file link, download the original `.qzv`, and load it in [QIIME 2 View](https://view.qiime2.org/) or open it locally with `qiime tools view`.
