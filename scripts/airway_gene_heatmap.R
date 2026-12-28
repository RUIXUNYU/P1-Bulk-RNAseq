# Run from the project root. The output directory must not exist.
options(warn = 1)
suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
out <- if (length(args)) args[1] else "results/heatmap"
stopifnot(!file.exists(out), getRversion() == "4.3.3", capabilities("cairo"),
          packageVersion("airway") == "1.22.0", packageVersion("DESeq2") == "1.42.1",
          packageVersion("SummarizedExperiment") == "1.32.0", packageVersion("pheatmap") == "1.0.13")

paths <- c(
    qc = "results/deseq2_airway/sample_qc.tsv",
    formal = "results/large/deseq2_airway/differential_expression.tsv",
    up = "results/volcano_deg/deg_up.tsv",
    down = "results/volcano_deg/deg_down.tsv"
)
stopifnot(all(file.exists(paths)))
cat("Started UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
print(sessionInfo())
cat("airway:", as.character(packageVersion("airway")),
    "pheatmap:", as.character(packageVersion("pheatmap")), "\n")
print(tools::md5sum(paths))

data("airway", package = "airway")
raw <- assay(airway, "counts")
samples <- as.data.frame(colData(airway))
samples$dex <- relevel(samples$dex, ref = "untrt")
qc <- read.delim(paths[["qc"]], colClasses = "character")
formal <- read.delim(paths[["formal"]], colClasses = "character")
stopifnot(
    identical(dim(raw), c(63677L, 8L)), is.integer(raw), !anyNA(raw), all(raw >= 0),
    !anyDuplicated(rownames(raw)), !anyDuplicated(colnames(raw)), !anyDuplicated(formal$gene_id),
    identical(colnames(raw), rownames(samples)), identical(colnames(raw), qc$run),
    identical(as.character(samples$cell), qc$cell), identical(as.character(samples$dex), qc$dex),
    all(table(samples$cell, samples$dex) == 1L), all(samples$albut == "untrt")
)
retained <- raw[rowSums(raw >= 10L) >= 4L, , drop = FALSE]
stopifnot(nrow(retained) == 16139L, setequal(rownames(retained), formal$gene_id))

select_genes <- function(direction, sign) {
    genes <- read.delim(paths[[direction]], colClasses = "character")
    reference_rows <- which(formal$significant == "TRUE" &
                            sign * as.numeric(formal$log2FoldChange) > 0)
    stopifnot(!anyDuplicated(genes$gene_id),
              all(grepl("^ENSG[0-9]{11}$", genes$gene_id)),
              setequal(genes$gene_id, formal$gene_id[reference_rows]))
    expected <- formal[match(genes$gene_id, formal$gene_id), names(genes)]
    rownames(expected) <- NULL
    stopifnot(identical(genes, expected))
    genes$padj <- as.numeric(genes$padj)
    genes$pvalue <- as.numeric(genes$pvalue)
    genes$log2FoldChange <- as.numeric(genes$log2FoldChange)
    stopifnot(all(is.finite(genes$padj)), all(genes$padj < 0.05),
              all(is.finite(genes$pvalue)), all(is.finite(genes$log2FoldChange)))
    chosen <- head(genes[order(genes$padj, genes$pvalue, genes$gene_id, method = "radix"), ], 20L)
    data.frame(direction, selection_rank = seq_len(nrow(chosen)),
               chosen[, c("gene_id", "log2FoldChange", "pvalue", "padj")])
}
selected <- rbind(select_genes("up", 1), select_genes("down", -1))
stopifnot(!anyDuplicated(selected$gene_id))

donors <- unique(qc$cell)
column_order <- order(match(qc$cell, donors), match(qc$dex, c("untrt", "trt")))
sample_order <- data.frame(display_column = seq_along(column_order),
                           qc[column_order, c("run", "cell", "dex")])
stopifnot(identical(sample_order$cell, rep(donors, each = 2L)),
          identical(sample_order$dex, rep(c("untrt", "trt"), length(donors))))

# Recreate only the normalization and dispersion stages of the formal paired object.
# VST uses its fitted dispersion trend. No differential expression test is run.
formula <- ~ cell + dex
model_matrix <- model.matrix(formula, samples)
stopifnot(qr(model_matrix)$rank == 5L, ncol(model_matrix) == 5L)
dds <- DESeqDataSetFromMatrix(retained, samples, formula)
dds <- estimateSizeFactors(dds, type = "ratio")
stopifnot(isTRUE(all.equal(unname(sizeFactors(dds)), as.numeric(qc$size_factor),
                           tolerance = 1e-12)))
dds <- estimateDispersions(dds, fitType = "parametric", minmu = 0.5)
stopifnot(identical(attr(dispersionFunction(dds), "fitType"), "parametric"),
          identical(counts(dds), retained))
vsd <- varianceStabilizingTransformation(dds, blind = FALSE, fitType = "parametric")
vst <- assay(vsd)[selected$gene_id, sample_order$run, drop = FALSE]
stopifnot(identical(rownames(vst), selected$gene_id), identical(colnames(vst), sample_order$run))

selected$missing_vst_values <- rowSums(is.na(vst))
selected$infinite_vst_values <- rowSums(is.infinite(vst))
selected$vst_sd <- apply(vst, 1, sd)
selected$row_status <- ifelse(selected$missing_vst_values > 0L, "missing_vst",
                              ifelse(selected$infinite_vst_values > 0L, "infinite_vst",
                                     ifelse(!is.finite(selected$vst_sd), "nonfinite_sd",
                                            ifelse(selected$vst_sd == 0, "zero_variance", "displayed"))))
displayed <- selected$row_status == "displayed"
stopifnot(any(displayed))
z <- t(scale(t(vst[displayed, , drop = FALSE]), center = TRUE, scale = TRUE))
stopifnot(all(is.finite(z)), all(abs(rowMeans(z)) < 1e-12),
          all(abs(apply(z, 1, sd) - 1) < 1e-12))

# Cluster rows separately by direction. Keep the sample columns in paired order.
block_order <- function(direction) {
    ids <- selected$gene_id[displayed & selected$direction == direction]
    if (length(ids) < 2L) return(ids)
    tree <- hclust(dist(z[ids, , drop = FALSE], method = "euclidean"), method = "complete")
    ids[tree$order]
}
blocks <- list(up = block_order("up"), down = block_order("down"))
display_ids <- unlist(blocks, use.names = FALSE)
selected$display_row <- match(selected$gene_id, display_ids)
z <- z[display_ids, , drop = FALSE]
directions <- selected$direction[match(display_ids, selected$gene_id)]
stopifnot(setequal(display_ids, selected$gene_id[displayed]))

summary <- do.call(rbind, lapply(names(blocks), function(direction) {
    rows <- selected[selected$direction == direction, ]
    data.frame(direction, selected = nrow(rows), displayed = sum(rows$row_status == "displayed"),
               zero_variance = sum(rows$row_status == "zero_variance"),
               missing_vst_rows = sum(rows$row_status == "missing_vst"),
               infinite_vst_rows = sum(rows$row_status == "infinite_vst"),
               nonfinite_sd_rows = sum(rows$row_status == "nonfinite_sd"),
               missing_vst_values = sum(rows$missing_vst_values),
               infinite_vst_values = sum(rows$infinite_vst_values))
}))
print(summary, row.names = FALSE)
cat("Display columns:", paste(sample_order$run, collapse = " "), "\n")
cat("VST: blind = FALSE, parametric trend. No differential expression test run.\n")

write_tsv <- function(table, name) {
    write.table(table, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
matrix_table <- function(x) data.frame(gene_id = rownames(x), x, check.names = FALSE)
stopifnot(dir.create(out, recursive = TRUE))
write_tsv(selected, "selected_genes.tsv")
write_tsv(matrix_table(vst), "selected_vst.tsv")
write_tsv(data.frame(direction = directions, matrix_table(z), check.names = FALSE), "display_matrix.tsv")
write_tsv(sample_order, "sample_order.tsv")
write_tsv(summary, "qc_summary.tsv")

annotation_col <- data.frame(Donor = factor(sample_order$cell, levels = donors),
                             Treatment = factor(sample_order$dex, levels = c("untrt", "trt")),
                             row.names = sample_order$run)
annotation_row <- data.frame(Direction = factor(directions, levels = c("up", "down")),
                             row.names = display_ids)
limit <- max(2, ceiling(2 * max(abs(z))) / 2)
plot_heatmap <- function() {
    figure <- pheatmap::pheatmap(
        z, scale = "none", cluster_rows = FALSE, cluster_cols = FALSE,
        gaps_row = if (all(lengths(blocks) > 0L)) length(blocks$up) else NULL,
        gaps_col = seq.int(2L, ncol(z) - 2L, 2L),
        annotation_row = annotation_row, annotation_col = annotation_col, annotation_names_row = FALSE,
        annotation_colors = list(
            Donor = setNames(c("#7E9A4B", "#8662A5", "#CC8C39", "#4B92A3"), donors),
            Treatment = c(untrt = "#D8E0E8", trt = "#385A78"),
            Direction = c(up = "#A43838", down = "#2B628F")
        ),
        color = grDevices::colorRampPalette(c("#245B87", "#F7F7F5", "#AA3836"))(100),
        breaks = seq(-limit, limit, length.out = 101L), legend_breaks = c(-limit, 0, limit),
        border_color = NA, angle_col = "45", fontsize_row = 8, fontsize_col = 9,
        main = "Dexamethasone response | selected paired DEGs\nDescriptive expression heatmap: row z-scores of design-aware VST",
        silent = TRUE
    )
    grid::grid.newpage()
    grid::grid.draw(figure$gtable)
}
grDevices::png(file.path(out, "gene_expression_heatmap.png"),
               width = 10, height = 12, units = "in", res = 180, type = "cairo")
plot_heatmap()
invisible(grDevices::dev.off())
grDevices::cairo_pdf(file.path(out, "gene_expression_heatmap.pdf"), width = 10, height = 12)
plot_heatmap()
invisible(grDevices::dev.off())
cat("Completed UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
