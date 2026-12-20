# Usage: Rscript bulk_counts.R counts.tsv output_dir control_substring treatment_substring
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript bulk_counts.R counts.tsv output_dir control_substring treatment_substring")
}
count_file <- normalizePath(args[1], mustWork = TRUE)
work_dir <- args[2]
if (file.exists(work_dir)) stop("Choose a new output directory: ", work_dir)
dir.create(work_dir, recursive = TRUE)
ctrl_key <- args[3]
trt_key <- args[4]
use_samples <- NULL
fdr_cut <- 0.05
lfc_cut <- 1
mart_file <- ""

pkgs <- c("DESeq2", "edgeR", "pheatmap", "RColorBrewer", "ggplot2")
miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(miss)) stop("패키지 없음: ", paste(miss, collapse = ", "), "  -> 설치 명령을 먼저 실행하세요")
suppressMessages({ library(DESeq2); library(edgeR); library(pheatmap); library(RColorBrewer); library(ggplot2) })

setwd(work_dir)

## ---------- [1] count 파일 읽기 (# 설명줄 / featureCounts 앞 5개 열 자동 처리) ----------
sep <- if (grepl("\\.csv$", count_file, ignore.case = TRUE)) "," else "\t"
raw <- read.table(count_file, sep = sep, header = TRUE, comment.char = "#",
                  row.names = 1, check.names = FALSE, quote = "")
drop <- intersect(colnames(raw), c("Chr", "Start", "End", "Strand", "Length", "gene_name", "GeneName", "Gene.name"))
raw  <- raw[, setdiff(colnames(raw), drop), drop = FALSE]
raw  <- raw[, sapply(raw, is.numeric), drop = FALSE]          # 숫자 열(샘플)만 남김
colnames(raw) <- sub("\\.bam$", "", basename(colnames(raw)))  # 경로 / .bam 제거
cat("샘플 열:", colnames(raw), "\n")

## ---------- [2] 사용할 샘플 고르기 (대조군 먼저, 비교군 나중) ----------
if (is.null(use_samples)) {
  ctrl <- grep(ctrl_key, colnames(raw), value = TRUE, fixed = TRUE)
  trt  <- grep(trt_key,  colnames(raw), value = TRUE)
  use_samples <- c(ctrl, trt)
} else {
  ctrl <- grep(ctrl_key, use_samples, value = TRUE)
  trt  <- grep(trt_key,  use_samples, value = TRUE)
}
if (length(ctrl) < 2 || length(trt) < 2) stop("그룹마다 샘플이 2개 이상 필요합니다. ctrl_key / trt_key 를 확인하세요")
if (length(intersect(ctrl, trt))) stop("Control and treatment sample selectors overlap")
raw_count <- as.matrix(raw[, c(ctrl, trt), drop = FALSE])
if (anyNA(raw_count) || any(raw_count < 0) || any(raw_count != floor(raw_count))) {
  stop("Raw counts must be nonnegative integers")
}
raw_count <- raw_count[rowSums(raw_count) > 0, , drop = FALSE]
if (nrow(raw_count) < 2L) stop("Fewer than two expressed genes")
group <- factor(c(rep(ctrl_key, length(ctrl)), rep(trt_key, length(trt))), levels = c(ctrl_key, trt_key))
Design <- data.frame(condition = group, row.names = colnames(raw_count))
print(Design)

## ---------- [3] 종 판별 (유전자 ID 앞글자) ----------
ids <- sub("\\..*$", "", rownames(raw_count))       # ENSG00000123.5 -> ENSG00000123
species <- if (mean(grepl("^ENSMUSG", ids)) > 0.5) "mouse" else if (mean(grepl("^ENSG", ids)) > 0.5) "human" else "unknown(유전자 이름일 수 있음)"
cat("종 판별:", species, "\n")

## ---------- [4] DESeq2: 샘플 QC (거리 히트맵, PCA) ----------
Data <- DESeqDataSetFromMatrix(countData = raw_count, colData = Design, design = ~ condition)
vsd <- varianceStabilizingTransformation(Data, blind = FALSE)
sampleDists <- dist(t(assay(vsd)))
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
p_heat <- pheatmap(as.matrix(sampleDists), clustering_distance_rows = sampleDists,
                   clustering_distance_cols = sampleDists, col = colors)
png("S4_sample_distance_heatmap.png", width = 1600, height = 1400, res = 200); print(p_heat); dev.off()
p_pca <- plotPCA(vsd, intgroup = "condition")
print(p_pca); ggsave("S4_PCA.png", p_pca, width = 6, height = 5, dpi = 300)

## ---------- [5] edgeR: DEG 검정 ----------
filter_count <- raw_count
y <- DGEList(counts = filter_count, group = group)
y <- calcNormFactors(y)                                  # TMM 정규화
CPM <- cpm(y, normalized.lib.sizes = TRUE, log = TRUE)
design <- model.matrix(~ group)
y   <- estimateDisp(y, design)                           # 음이항분포 dispersion
fit <- glmFit(y, design)
lrt <- glmLRT(fit, coef = 2)                             # logFC = 비교군 / 대조군
LRT_Result <- topTags(lrt, n = nrow(lrt$table), sort.by = "none")$table
Result <- cbind(CPM, LRT_Result[, c("logFC", "logCPM", "LR", "PValue", "FDR")])
write.table(Result, "S4_DEG_result.txt", sep = "\t", quote = FALSE, col.names = NA)

cat("\n=== FDR <", fdr_cut, "(변화 크기 기준 없음) ===\n"); print(summary(decideTests(lrt, p.value = fdr_cut)))
up   <- rownames(Result)[Result$FDR < fdr_cut & Result$logFC >=  lfc_cut]
down <- rownames(Result)[Result$FDR < fdr_cut & Result$logFC <= -lfc_cut]
cat("\n=== FDR <", fdr_cut, "& |logFC| >=", lfc_cut, "===\n UP(", trt_key, "에서 증가):", length(up),
    "\n DOWN(", trt_key, "에서 감소):", length(down), "\n")

## ---------- [6] DAVID / ClueGO 용 유전자 목록 ----------
writeLines(sub("\\..*$", "", up),   "S4_DEG_UP_ID.txt")     # DAVID 에 그대로 붙여넣기 가능 (Ensembl ID)
writeLines(sub("\\..*$", "", down), "S4_DEG_DOWN_ID.txt")

to_symbol <- function(x) {
  x <- sub("\\..*$", "", x)
  if (!any(grepl("^ENS", x))) return(unique(x))           # 이미 유전자 이름이면 그대로
  if (nzchar(mart_file) && file.exists(mart_file)) {
    mart <- read.delim(mart_file, check.names = FALSE)
    s <- mart[["Gene name"]][match(x, mart[["Gene stable ID"]])]
  } else {
    db <- if (species == "mouse") "org.Mm.eg.db" else "org.Hs.eg.db"
    if (species == "unknown(유전자 이름일 수 있음)" || !requireNamespace(db, quietly = TRUE) ||
        !requireNamespace("AnnotationDbi", quietly = TRUE)) {
      warning("Gene symbol mapping skipped. Install the matching annotation package if needed.")
      return(character())
    }
    s <- AnnotationDbi::mapIds(getExportedValue(db, db), keys = x, keytype = "ENSEMBL",
                               column = "SYMBOL", multiVals = "first")
  }
  s <- unname(s); unique(s[!is.na(s) & s != ""])
}
up_sym <- to_symbol(up); down_sym <- to_symbol(down)
writeLines(up_sym,   "S4_DEG_UP_symbol.txt")    # ClueGO Cluster 1 에 붙여넣기
writeLines(down_sym, "S4_DEG_DOWN_symbol.txt")  # ClueGO Cluster 2 에 붙여넣기
cat("유전자 이름 변환: UP", length(up_sym), "/ DOWN", length(down_sym), "\n")
cat("\n완료! 생성 파일: S4_DEG_result.txt, S4_PCA.png, S4_sample_distance_heatmap.png, S4_DEG_UP/DOWN_ID.txt, S4_DEG_UP/DOWN_symbol.txt\n")
