# Usage: Rscript seurat_10x.R matrix_dir output_dir sample_id human|mouse
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || !args[4] %in% c("human", "mouse")) {
  stop("Usage: Rscript seurat_10x.R matrix_dir output_dir sample_id human|mouse")
}
data_dir <- normalizePath(args[1], mustWork = TRUE)
out_dir <- args[2]
if (file.exists(out_dir)) stop("Choose a new output directory: ", out_dir)
dir.create(out_dir, recursive = TRUE)
sample_nm <- args[3]
species <- args[4]
res <- c(0.4, 0.8)
use_res <- 0.8
fast_markers <- FALSE
min_umi <- 500
min_gene <- 250
min_complexity <- 0.80
max_mito <- 0.20

suppressMessages({ library(dplyr); library(Seurat); library(stringr); library(ggplot2) })
setwd(out_dir)

## ---------------- [1] 데이터 읽기 ----------------
cnt <- Read10X(data.dir = data_dir)
if (is.list(cnt)) {
  if (!"Gene Expression" %in% names(cnt)) stop("No Gene Expression matrix found")
  cnt <- cnt[["Gene Expression"]]
}
ova <- CreateSeuratObject(counts = cnt, project = sample_nm, min.features = 100)
rm(cnt); invisible(gc())
print(ova)

## ---------------- [2] ★ 사람 / 쥐 판별 ★ ----------------
genes <- rownames(ova)
n_MT_upper <- sum(grepl("^MT-", genes))   # 사람
n_mt_lower <- sum(grepl("^mt-", genes))   # 쥐
ff <- list.files(data_dir, pattern = "^(features|genes)\\.tsv", full.names = TRUE)[1]
id1 <- if (!is.na(ff)) read.delim(ff, header = FALSE, nrows = 50)$V1 else character(0)
cat("MT- (대문자, 사람):", n_MT_upper, "개 / mt- (소문자, 쥐):", n_mt_lower, "개\n")
cat("유전자 ID 예시:", head(id1, 3), "\n")
mt_pattern <- if (species == "mouse") "^mt-" else "^MT-"
fix_case <- function(g) if (species == "mouse") str_to_title(g) else toupper(g)
cat(">>> 판별 결과:", species, " / 미토콘드리아 패턴:", mt_pattern, "\n")
print(head(grep(mt_pattern, genes, value = TRUE), 13))

## ---------------- [3] QC 지표 + 필터 ----------------
ova$log10GenesPerUMI <- log10(ova$nFeature_RNA) / log10(ova$nCount_RNA)
ova$mitoRatio <- PercentageFeatureSet(ova, pattern = mt_pattern) / 100
if (!any(grepl(mt_pattern, genes))) {
  stop("No mitochondrial genes matched. Check species and use gene symbols for row names.")
}
md <- ova@meta.data
md$cells <- rownames(md); md$sample <- sample_nm
md <- md %>% dplyr::rename(seq_folder = orig.ident, nUMI = nCount_RNA, nGene = nFeature_RNA)
ova@meta.data <- md

p_qc <- VlnPlot(ova, features = c("nUMI", "nGene", "mitoRatio", "log10GenesPerUMI"), pt.size = 0, ncol = 4)
print(p_qc); ggsave("S7_QC_violin_before.png", p_qc, width = 12, height = 4, dpi = 200)

filtered <- subset(ova, subset = (nUMI >= min_umi) & (nGene >= min_gene) &
                     (log10GenesPerUMI > min_complexity) & (mitoRatio < max_mito))
cat("QC 필터 전:", ncol(ova), " -> 필터 후:", ncol(filtered), "cells\n")
rm(ova); invisible(gc())

## ---------------- [4] 정규화 + 세포주기 ----------------
seurat_phase <- NormalizeData(filtered, verbose = FALSE)
s_genes   <- fix_case(cc.genes.updated.2019$s.genes)      # Seurat 내장 세포주기 유전자 (사람 표기 -> 종에 맞게)
g2m_genes <- fix_case(cc.genes.updated.2019$g2m.genes)
seurat_phase <- CellCycleScoring(seurat_phase, s.features = s_genes, g2m.features = g2m_genes)
print(table(seurat_phase$Phase))

## ---------------- [5] 변동 유전자 / 스케일 / PCA ----------------
seurat_phase <- FindVariableFeatures(seurat_phase, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
seurat_phase <- ScaleData(seurat_phase, verbose = FALSE)
seurat_phase <- RunPCA(seurat_phase, verbose = FALSE)
p_ph <- DimPlot(seurat_phase, reduction = "pca", group.by = "Phase", split.by = "Phase")
print(p_ph); ggsave("S7_PCA_by_Phase.png", p_ph, width = 10, height = 4, dpi = 200)

## ---------------- [6] SCTransform (미토/세포주기 효과 제거) ----------------
if (ncol(seurat_phase) < 45L) stop("At least 45 cells are needed for this workflow")
seurat_phase <- SCTransform(seurat_phase, vars.to.regress = c("mitoRatio", "S.Score", "G2M.Score"),
                            vst.flavor = "v2", verbose = FALSE)
seurat_phase <- RunPCA(seurat_phase, assay = "SCT", npcs = 40, verbose = FALSE)

## ---------------- [7] UMAP + 클러스터링 ----------------
seurat_phase <- RunUMAP(seurat_phase, dims = 1:40, reduction = "pca", verbose = FALSE)
seurat_phase <- FindNeighbors(seurat_phase, dims = 1:40, graph.name = c("SCT_nn", "SCT_snn"), verbose = FALSE)
seurat_phase <- FindClusters(seurat_phase, graph.name = "SCT_snn", resolution = res, verbose = FALSE)

## ===== 7단계 답: resolution 별 클러스터 개수 =====
col_of <- function(r) paste0("SCT_snn_res.", r)
res_table <- data.frame(resolution = res,
                        n_clusters = sapply(res, function(r) length(unique(seurat_phase[[col_of(r)]][, 1]))))
cat("\n===== 7단계: resolution 별 클러스터 개수 =====\n"); print(res_table)
write.table(res_table, "S7_resolution_cluster_count.txt", sep = "\t", quote = FALSE, row.names = FALSE)

plots <- lapply(res, function(r)
  DimPlot(seurat_phase, reduction = "umap", group.by = col_of(r), label = TRUE, label.size = 4) +
    NoLegend() + ggtitle(paste0("res ", r, " (", res_table$n_clusters[res_table$resolution == r], " clusters)")))
p_res <- patchwork::wrap_plots(plots, ncol = 3)
print(p_res); ggsave("S7_UMAP_by_resolution.png", p_res, width = 18, height = 11, dpi = 200)

## ---------------- [8] 8단계: 클러스터별 세포 수 + 마커(DEG) ----------------
Idents(seurat_phase) <- col_of(use_res)
p_u <- DimPlot(seurat_phase, reduction = "umap", label = TRUE, label.size = 6)
print(p_u); ggsave(paste0("S8_UMAP_res", use_res, ".png"), p_u, width = 9, height = 7, dpi = 300)

cell_count <- as.data.frame(table(cluster = Idents(seurat_phase)))
cell_count$pct <- round(cell_count$Freq / sum(cell_count$Freq) * 100, 2)
cat("\n===== 8단계: 클러스터별 세포 수 =====\n"); print(cell_count)
write.table(cell_count, paste0("S8_res", use_res, "_cluster_cell_count.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n마커 계산 시작 (presto 없으면 클러스터당 15초~3분, 전체 20~40분). R 을 끄지 마세요.\n")
if (fast_markers) {
  markers <- FindAllMarkers(seurat_phase, only.pos = TRUE, logfc.threshold = 0.25, max.cells.per.ident = 1000)
} else {
  markers <- FindAllMarkers(seurat_phase, only.pos = TRUE, logfc.threshold = 0.25)
}
write.table(markers, paste0("S8_res", use_res, "_cluster_marker_gene.txt"), sep = "\t", quote = FALSE)

## annotation 용 상위 마커: 해당 클러스터 세포의 25% 이상이 발현하는 유전자 중 log2FC 상위 10개
top10 <- markers %>% filter(pct.1 >= 0.25, p_val_adj < 0.05) %>%
  group_by(cluster) %>% slice_max(avg_log2FC, n = 10, with_ties = FALSE)
write.table(top10, paste0("S8_res", use_res, "_top10_marker.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n===== 클러스터별 상위 마커 (9단계 annotation 에 사용) =====\n")
for (cl in levels(Idents(seurat_phase)))
  cat("cluster", cl, ":", paste(top10$gene[top10$cluster == cl], collapse = ", "), "\n")

seurat_phase@misc$species <- species
saveRDS(seurat_phase, paste0("S7_", sample_nm, "_clustered.rds"))
cat("\n완료! 저장:", paste0("S7_", sample_nm, "_clustered.rds"), "\n")
