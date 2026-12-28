# Run from the project root. The output directory must not exist.
options(warn = 1)
suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
out <- if (length(args)) args[1] else "results/sensitivity/low_count"
stopifnot(!file.exists(out), getRversion() == "4.3.3",
          packageVersion("airway") == "1.22.0", packageVersion("DESeq2") == "1.42.1",
          packageVersion("SummarizedExperiment") == "1.32.0")

alpha <- 0.05
contrast <- c("dex", "trt", "untrt")
formula <- ~ cell + dex
formal_path <- "results/large/deseq2_airway/differential_expression.tsv"
qc_path <- "results/deseq2_airway/sample_qc.tsv"
cat("Started UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
print(sessionInfo())
cat("Formal references and checksums (MD5):\n")
print(tools::md5sum(c(formal_path, qc_path)))

data("airway", package = "airway")
raw <- assay(airway, "counts")
samples <- as.data.frame(colData(airway))
samples$dex <- relevel(samples$dex, ref = "untrt")
qc <- read.delim(qc_path, colClasses = "character")
stopifnot(
    identical(dim(raw), c(63677L, 8L)), is.integer(raw), !anyNA(raw), all(raw >= 0),
    !anyDuplicated(rownames(raw)), !anyDuplicated(colnames(raw)),
    identical(colnames(raw), rownames(samples)), identical(colnames(raw), qc$run),
    identical(as.character(samples$cell), qc$cell), identical(as.character(samples$dex), qc$dex),
    all(table(samples$cell, samples$dex) == 1L), all(samples$albut == "untrt")
)
design_matrix <- model.matrix(formula, samples)
rank <- qr(design_matrix)$rank
df <- nrow(design_matrix) - rank
stopifnot(rank == ncol(design_matrix), rank == 5L, df == 3L)
cutoff <- qf(0.99, rank, df)
thresholds <- c(5L, 10L, 20L)
keep <- setNames(lapply(thresholds, function(k) rowSums(raw >= k) >= 4L), thresholds)
stopifnot(all(!keep[["20"]] | keep[["10"]]), all(!keep[["10"]] | keep[["5"]]),
          sum(keep[["10"]]) == 16139L)
cat("Design:", deparse(formula), "Contrast:", paste(contrast, collapse = " "),
    "Wald, ratio size factors, parametric requested, BH alpha:", alpha, "\n")
cat("Matched sample IDs:", paste(qc$run, collapse = ", "), "\n")
cat("Prefilter counts for thresholds 5, 10, 20:", vapply(keep, sum, integer(1)), "\n")

write_tsv <- function(table, path) {
    write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

fit_threshold <- function(threshold) {
    retained <- raw[keep[[as.character(threshold)]], , drop = FALSE]
    cat("\nFitting threshold", threshold, "with", nrow(retained), "genes\n")
    dds <- DESeqDataSetFromMatrix(retained, samples, formula)
    dds <- DESeq(dds, test = "Wald", fitType = "parametric", sfType = "ratio")
    stopifnot(identical(counts(dds), retained), identical(colnames(dds), qc$run))
    fit_type <- attr(dispersionFunction(dds), "fitType")
    stopifnot(identical(fit_type, "parametric"))
    result <- results(dds, contrast = contrast, alpha = alpha, pAdjustMethod = "BH",
                      independentFiltering = TRUE)
    diagnostic <- results(dds, contrast = contrast, alpha = alpha, pAdjustMethod = "BH",
                          independentFiltering = FALSE, cooksCutoff = FALSE)
    stopifnot(identical(rownames(result), rownames(retained)),
              identical(rownames(result), rownames(diagnostic)))
    status <- rep("tested", nrow(result))
    status[is.finite(result$pvalue) & is.na(result$padj)] <- "independent_filter"
    status[is.na(result$pvalue)] <- "pvalue_NA"
    status[is.na(result$pvalue) & is.finite(diagnostic$pvalue)] <- "Cook_cutoff"
    valid <- is.finite(result$padj)
    stopifnot(identical(!valid, status != "tested"),
              isTRUE(all.equal(result$padj[valid], p.adjust(result$pvalue[valid], method = "BH"),
                               tolerance = 1e-14)))
    significant <- valid & result$padj < alpha
    table <- data.frame(gene_id = rownames(result), as.data.frame(result),
                        result_status = status, significant = significant)
    table <- table[order(table$padj, table$pvalue, table$gene_id, na.last = TRUE), ]
    cooks <- assays(dds)[["cooks"]]
    max_cooks <- mcols(dds)$maxCooks
    replaced <- if ("replaceCounts" %in% assayNames(dds)) {
        sum(assays(dds)[["replaceCounts"]] != retained, na.rm = TRUE)
    } else {
        0L
    }
    summary <- data.frame(
        threshold, minimum_samples = 4L, samples = ncol(retained),
        genes_retained = nrow(retained), genes_prefiltered_out = nrow(raw) - nrow(retained),
        valid_pvalue = sum(is.finite(result$pvalue)), valid_padj = sum(valid),
        pvalue_NA = sum(is.na(result$pvalue)), padj_NA = sum(is.na(result$padj)),
        independent_filter_NA = sum(status == "independent_filter"),
        cook_cutoff_pvalue_NA = sum(status == "Cook_cutoff"), other_pvalue_NA = sum(status == "pvalue_NA"),
        significant = sum(significant), up = sum(significant & result$log2FoldChange > 0),
        down = sum(significant & result$log2FoldChange < 0),
        design_rank = rank, residual_df = df, dispersion_fit = fit_type,
        dispersion_outliers = sum(mcols(dds)$dispOutlier, na.rm = TRUE),
        failed_beta_convergence = sum(!mcols(dds)$betaConv, na.rm = TRUE),
        missing_final_dispersion = sum(!is.finite(dispersions(dds))),
        independent_filter_threshold = unname(metadata(result)$filterThreshold),
        nominal_cooks_cutoff = cutoff, max_cooks_all_samples = max(cooks, na.rm = TRUE),
        cook_cells_above_nominal_cutoff = sum(cooks > cutoff, na.rm = TRUE),
        genes_with_finite_default_max_cooks = sum(is.finite(max_cooks)),
        missing_cook_cells = sum(is.na(cooks)), replaced_counts = replaced
    )
    stopifnot(summary$up + summary$down == summary$significant)
    list(table = table, summary = summary,
         samples = data.frame(threshold, run = qc$run, cell = qc$cell, dex = qc$dex,
                              size_factor = sizeFactors(dds)))
}

baseline <- fit_threshold(10L)
if (!identical(capture.output(write_tsv(baseline$table, stdout())), readLines(formal_path))) {
    stop("The 10-count fit differs from the formal DE table. Stop before fitting alternatives.")
}
stopifnot(isTRUE(all.equal(unname(baseline$samples$size_factor), as.numeric(qc$size_factor),
                           tolerance = 1e-12)))
cat("10-count DE table matches the formal table line for line, including missingness.\n")
fits <- list("5" = fit_threshold(5L), "10" = baseline, "20" = fit_threshold(20L))

classify <- function(tab) {
    label <- ifelse(tab$significant, ifelse(tab$log2FoldChange > 0, "up", "down"), "not_significant")
    ifelse(is.na(tab$gene_id), "prefiltered_out",
           ifelse(is.na(tab$padj), tab$result_status, label))
}

compare_threshold <- function(threshold) {
    base <- baseline$table
    alternative <- fits[[as.character(threshold)]]$table
    ids <- sort(union(base$gene_id, alternative$gene_id))
    b <- base[match(ids, base$gene_id), ]
    a <- alternative[match(ids, alternative$gene_id), ]
    b_class <- classify(b)
    a_class <- classify(a)
    raw_common <- is.finite(b$pvalue) & is.finite(a$pvalue)
    lfc_common <- raw_common & is.finite(b$log2FoldChange) & is.finite(a$log2FoldChange)
    adj_common <- raw_common & is.finite(b$padj) & is.finite(a$padj)
    stopifnot(!anyNA(b_class), !anyNA(a_class))
    same_sign <- sign(b$log2FoldChange[lfc_common]) == sign(a$log2FoldChange[lfc_common])
    delta <- a$log2FoldChange[lfc_common] - b$log2FoldChange[lfc_common]
    gene_table <- data.frame(
        threshold, gene_id = ids, baseline_state = b_class, alternative_state = a_class,
        baseline_lfc = b$log2FoldChange, alternative_lfc = a$log2FoldChange,
        baseline_pvalue = b$pvalue, alternative_pvalue = a$pvalue,
        baseline_padj = b$padj, alternative_padj = a$padj,
        common_finite_pvalue = raw_common, common_finite_lfc = lfc_common,
        common_valid_padj = adj_common
    )
    summary <- data.frame(
        threshold, baseline_threshold = 10L, retained_by_either = length(ids),
        retained_by_both = sum(!is.na(b$gene_id) & !is.na(a$gene_id)),
        common_finite_pvalue = sum(raw_common), common_finite_lfc = sum(lfc_common),
        common_valid_padj = sum(adj_common), same_lfc_sign = sum(same_sign),
        lfc_sign_agreement = mean(same_sign),
        lfc_spearman = cor(b$log2FoldChange[lfc_common], a$log2FoldChange[lfc_common],
                           method = "spearman"),
        lfc_delta_median = median(delta), absolute_lfc_delta_median = median(abs(delta)),
        absolute_lfc_delta_95th_percentile = unname(quantile(abs(delta), 0.95)),
        absolute_padj_delta_median = median(abs(a$padj[adj_common] - b$padj[adj_common]))
    )
    overlap <- do.call(rbind, lapply(c("any", "up", "down"), function(direction) {
        classes <- if (direction == "any") c("up", "down") else direction
        b_hit <- b_class[adj_common] %in% classes
        a_hit <- a_class[adj_common] %in% classes
        both <- sum(b_hit & a_hit)
        total <- sum(b_hit | a_hit)
        data.frame(threshold, direction, denominator = sum(adj_common),
                   baseline = sum(b_hit), alternative = sum(a_hit), intersection = both,
                   baseline_only = sum(b_hit & !a_hit), alternative_only = sum(a_hit & !b_hit),
                   union = total, jaccard = both / total)
    }))
    # Include prefilter exclusions and missing results in the status cross-tab.
    transitions <- as.data.frame(table(baseline_state = b_class, alternative_state = a_class),
                                 stringsAsFactors = FALSE)
    names(transitions)[3] <- "genes"
    transitions <- data.frame(threshold, transitions[transitions$genes > 0L, ])
    stopifnot(sum(transitions$genes) == length(ids))
    list(genes = gene_table, summary = summary, overlap = overlap, transitions = transitions)
}

comparisons <- lapply(c(5L, 20L), compare_threshold)
bind <- function(items, field) do.call(rbind, lapply(items, "[[", field))
model_summary <- bind(fits, "summary")
comparison_summary <- bind(comparisons, "summary")
overlap <- bind(comparisons, "overlap")
stopifnot(dir.create(out, recursive = TRUE))
for (threshold in thresholds) {
    write_tsv(fits[[as.character(threshold)]]$table,
              file.path(out, sprintf("count_%d_results.tsv", threshold)))
}
write_tsv(model_summary, file.path(out, "model_summary.tsv"))
write_tsv(bind(fits, "samples"), file.path(out, "sample_size_factors.tsv"))
write_tsv(comparison_summary, file.path(out, "comparison_summary.tsv"))
write_tsv(bind(comparisons, "genes"), file.path(out, "gene_comparisons.tsv"))
write_tsv(overlap, file.path(out, "deg_overlap.tsv"))
write_tsv(bind(comparisons, "transitions"), file.path(out, "status_transitions.tsv"))
print(model_summary, row.names = FALSE)
print(comparison_summary, row.names = FALSE)
print(overlap, row.names = FALSE)
cat("Completed UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
