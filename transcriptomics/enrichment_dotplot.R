# Usage: Rscript enrichment_dotplot.R david.tsv dotplot.png [top_n]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L) {
  stop("Usage: Rscript enrichment_dotplot.R david.tsv dotplot.png [top_n]")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2")
if (file.exists(args[2])) stop("Output already exists: ", args[2])
top_n <- if (length(args) == 3L) suppressWarnings(as.integer(args[3])) else 20L
if (is.na(top_n) || top_n < 1L) stop("top_n must be positive")

chart <- read.delim(args[1], check.names = FALSE, quote = "")
required <- c("Term", "Count", "%", "PValue")
if (!all(required %in% names(chart))) {
  stop("Expected DAVID Functional Annotation Chart columns: ", paste(required, collapse = ", "))
}
chart$PValue <- suppressWarnings(as.numeric(chart$PValue))
chart$Count <- suppressWarnings(as.numeric(chart$Count))
chart[["%"]] <- suppressWarnings(as.numeric(sub("%$", "", chart[["%"]])))
valid <- with(chart, !is.na(Term) & nzchar(Term) & is.finite(PValue) &
  PValue >= 0 & PValue <= 1 & is.finite(Count) & Count >= 0)
valid <- valid & is.finite(chart[["%"]]) & chart[["%"]] >= 0
chart <- chart[valid, , drop = FALSE]
if (!nrow(chart)) stop("The chart contains no plottable terms")
chart <- head(chart[order(chart$PValue), , drop = FALSE], top_n)

chart$label <- sub("^GO:[0-9]+~", "", chart$Term)
chart$label <- sub("^[a-z]{2,4}[0-9]+:", "", chart$label)
chart$label <- make.unique(chart$label)
chart$label <- factor(chart$label, levels = rev(chart$label))
chart$score <- -log10(pmax(chart$PValue, .Machine$double.xmin))
chart$percent <- chart[["%"]]

plot <- ggplot2::ggplot(chart, ggplot2::aes(x = score, y = label, size = Count, color = percent)) +
  ggplot2::geom_point() +
  ggplot2::scale_color_gradient(low = "steelblue", high = "firebrick") +
  ggplot2::labs(x = expression(-log[10](italic(p))), y = NULL,
                color = "Gene percentage", size = "Gene count") +
  ggplot2::theme_bw()
ggplot2::ggsave(args[2], plot, width = 9, height = 6, dpi = 300)
