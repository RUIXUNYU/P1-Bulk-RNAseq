# Run from the project root with Rscript --vanilla scripts/airway_deseq2.R.
# Existing outputs are protected. Supply two new directory arguments to rerun.
options(warn = 1)
suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
    args <- c("results/deseq2_airway", "results/large/deseq2_airway")
}
stopifnot(length(args) == 2L, !anyDuplicated(args), !any(file.exists(args)))

cat("Started (UTC):", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
print(sessionInfo())
for (package in c("airway", "DESeq2", "ggplot2", "pheatmap")) {
    cat(package, as.character(packageVersion(package)), "\n")
}

data("airway", package = "airway")
raw_counts <- assay(airway, "counts")
sample_data <- as.data.frame(colData(airway))
stopifnot(
    identical(dim(raw_counts), c(63677L, 8L)),
    is.integer(raw_counts), !anyNA(raw_counts), all(raw_counts >= 0),
    !anyDuplicated(rownames(raw_counts)), !anyDuplicated(colnames(raw_counts)),
    identical(colnames(raw_counts), rownames(sample_data)),
    all(table(sample_data$cell, sample_data$dex) == 1L),
    all(sample_data$albut == "untrt")
)

sample_data$dex <- relevel(sample_data$dex, ref = "untrt")
design_formula <- ~ cell + dex
design_matrix <- model.matrix(design_formula, data = sample_data)
design_rank <- qr(design_matrix)$rank
stopifnot(design_rank == ncol(design_matrix))

minimum_count <- 10L
minimum_samples <- 4L
alpha <- 0.05
comparison <- c("dex", "trt", "untrt")
keep <- rowSums(raw_counts >= minimum_count) >= minimum_samples
cat("Design:", deparse(design_formula), "rank:", design_rank,
    "residual df:", nrow(design_matrix) - design_rank, "\n")
cat("Retained samples:", paste(colnames(raw_counts), collapse = ", "), "\n")
cat("Genes before and after filtering:", nrow(raw_counts), sum(keep), "\n")
cat("Fit: Wald, parametric requested, median-ratio size factors, unshrunken LFC.\n")
cat("Comparison:", paste(comparison, collapse = " "), "BH alpha:", alpha, "\n")

dds <- DESeqDataSetFromMatrix(
    countData = raw_counts[keep, , drop = FALSE],
    colData = sample_data, design = design_formula
)
dds <- DESeq(dds, test = "Wald", fitType = "parametric", sfType = "ratio")
stopifnot(identical(counts(dds), raw_counts[keep, , drop = FALSE]))
fit_type <- attr(dispersionFunction(dds), "fitType")
cat("Dispersion fit used:", fit_type, "\n")
res <- results(dds, contrast = comparison, alpha = alpha,
               pAdjustMethod = "BH", independentFiltering = TRUE)
without_cook_cutoff <- results(
    dds, contrast = comparison, alpha = alpha, pAdjustMethod = "BH",
    independentFiltering = FALSE, cooksCutoff = FALSE
)

cooks <- assays(dds)[["cooks"]]
cook_threshold <- qf(0.99, design_rank, nrow(design_matrix) - design_rank)
cook_exceeds <- is.finite(cooks) & cooks > cook_threshold
replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    sum(assays(dds)[["replaceCounts"]] != counts(dds), na.rm = TRUE)
} else {
    0L
}
status <- rep("tested", nrow(res))
status[!is.na(res$pvalue) & is.na(res$padj)] <- "independent_filter"
status[is.na(res$pvalue)] <- "pvalue_NA"
status[is.na(res$pvalue) & !is.na(without_cook_cutoff$pvalue)] <- "Cook_cutoff"
significant <- !is.na(res$padj) & res$padj < alpha
result_table <- data.frame(gene_id = rownames(res), as.data.frame(res),
                           result_status = status, significant = significant)
result_table <- result_table[order(result_table$padj, result_table$pvalue,
                                   result_table$gene_id, na.last = TRUE), ]

qc <- data.frame(
    run = rownames(sample_data), cell = sample_data$cell, dex = sample_data$dex,
    avgLength = sample_data$avgLength, total_gene_counts = colSums(raw_counts),
    detected_genes = colSums(raw_counts > 0), size_factor = sizeFactors(dds),
    cooks_above_nominal_cutoff = colSums(cook_exceeds)
)

vsd <- varianceStabilizingTransformation(dds, blind = TRUE, fitType = "parametric")
pca <- plotPCA(vsd, intgroup = c("dex", "cell"), ntop = 500, returnData = TRUE)
variance <- 100 * attr(pca, "percentVar")
pca_plot <- ggplot2::ggplot(pca, ggplot2::aes(PC1, PC2, colour = dex, shape = cell)) +
    ggplot2::geom_point(size = 4) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = "Sample PCA", subtitle = "VST, 500 most variable genes",
                  x = sprintf("PC1 (%.1f%%)", variance[1]),
                  y = sprintf("PC2 (%.1f%%)", variance[2])) +
    ggplot2::theme_bw()
distances <- dist(t(assay(vsd)))
annotations <- sample_data[, c("dex", "cell"), drop = FALSE]

for (path in args) {
    stopifnot(isTRUE(dir.create(path, recursive = TRUE)))
}
out <- args[1]
full <- args[2]
write_tsv <- function(x, path) {
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
draw_png <- function(name, draw, width = 8, height = 6) {
    png(file.path(out, name), width = width, height = height, units = "in",
        res = 160, type = "cairo")
    on.exit(dev.off())
    draw()
}
ggplot2::ggsave(file.path(out, "pca.png"), pca_plot, width = 8, height = 6,
                dpi = 160, device = "png", type = "cairo")
draw_png("sample_distances.png", function() {
    pheatmap::pheatmap(as.matrix(distances), clustering_distance_rows = distances,
                       clustering_distance_cols = distances, annotation_row = annotations,
                       annotation_col = annotations, main = "Euclidean distance on VST counts")
}, height = 7)
draw_png("ma_plot.png", function() {
    lfc_limit <- max(abs(res$log2FoldChange), na.rm = TRUE)
    point_colours <- c("#224FAF", "gray60")
    plotMA(res, alpha = alpha, ylim = c(-lfc_limit, lfc_limit),
           colSig = point_colours[1], colNonSig = point_colours[2],
           main = "Dex vs untreated, unshrunken log2 fold changes")
    legend("topright", legend = c(sprintf("BH-adjusted P < %.2f", alpha),
                                   "Not significant or padj unavailable"),
           pch = 16, col = point_colours, cex = 0.88, bg = "white")
})
draw_png("dispersion_plot.png", function() {
    plotDispEsts(dds)
    title(main = "DESeq2 gene-wise dispersion and model fit")
})
draw_png("cooks_distance.png", function() {
    par(mar = c(8, 4, 3, 1))
    transformed_cutoff <- log1p(cook_threshold)
    boxplot(as.data.frame(log1p(cooks)), las = 2, outline = TRUE,
            ylim = c(0, 1.22 * max(transformed_cutoff, log1p(cooks), na.rm = TRUE)),
            ylab = "log(1 + Cook's distance)", main = "Cook's distance by sample")
    abline(h = transformed_cutoff, col = "firebrick", lty = 2, lwd = 2)
    legend("topright", legend = sprintf("Nominal cutoff: Cook's distance = %.2f", cook_threshold),
           col = "firebrick", lty = 2, lwd = 2, cex = 0.9, bg = "white")
})
write_tsv(qc, file.path(out, "sample_qc.tsv"))
write_tsv(result_table, file.path(full, "differential_expression.tsv"))

summary <- c(
    samples = ncol(dds), genes_before = nrow(raw_counts), genes_after = nrow(dds),
    genes_removed = sum(!keep), design_rank = design_rank,
    residual_df = nrow(design_matrix) - design_rank,
    valid_pvalue = sum(!is.na(res$pvalue)), valid_padj = sum(!is.na(res$padj)),
    pvalue_NA = sum(is.na(res$pvalue)), padj_NA = sum(is.na(res$padj)),
    independent_filter_NA = sum(status == "independent_filter"),
    cook_cutoff_pvalue_NA = sum(status == "Cook_cutoff"),
    other_pvalue_NA = sum(status == "pvalue_NA"), alpha = alpha,
    significant = sum(significant),
    positive_lfc = sum(significant & res$log2FoldChange > 0),
    negative_lfc = sum(significant & res$log2FoldChange < 0),
    missing_lfc = sum(is.na(res$log2FoldChange)), missing_lfc_se = sum(is.na(res$lfcSE)),
    missing_stat = sum(is.na(res$stat)),
    failed_beta_convergence = sum(!mcols(dds)$betaConv, na.rm = TRUE),
    dispersion_outliers = sum(mcols(dds)$dispOutlier, na.rm = TRUE),
    missing_final_dispersion = sum(!is.finite(dispersions(dds))),
    nominal_cooks_cutoff = cook_threshold, cook_cells_above_cutoff = sum(cook_exceeds),
    cook_genes_above_cutoff = sum(rowSums(cook_exceeds) > 0),
    max_cooks = max(cooks, na.rm = TRUE), missing_cook_cells = sum(is.na(cooks)),
    replaced_counts = replaced, pca_pc1_percent = variance[1], pca_pc2_percent = variance[2],
    normalized_mean_filter_threshold = unname(metadata(res)$filterThreshold)
)
write_tsv(data.frame(metric = names(summary), value = unname(summary)),
          file.path(out, "analysis_summary.tsv"))
print(summary)
print(qc, row.names = FALSE)
cat("Completed (UTC):", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
