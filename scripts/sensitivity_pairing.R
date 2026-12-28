# Run from the project root. The output directory must not exist.
options(warn = 1)
suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
out <- if (length(args)) args[1] else "results/sensitivity/pairing"
stopifnot(!file.exists(out))

alpha <- 0.05
contrast <- c("dex", "trt", "untrt")
formal_path <- "results/large/deseq2_airway/differential_expression.tsv"
qc_path <- "results/deseq2_airway/sample_qc.tsv"
stopifnot(
    getRversion() == "4.3.3", capabilities("cairo"),
    packageVersion("airway") == "1.22.0", packageVersion("DESeq2") == "1.42.1",
    packageVersion("SummarizedExperiment") == "1.32.0"
)
cat("Started UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
print(sessionInfo())
cat("Formal references and checksums (MD5):\n")
print(tools::md5sum(c(formal_path, qc_path)))

data("airway", package = "airway")
raw <- assay(airway, "counts")
samples <- as.data.frame(colData(airway))
samples$dex <- relevel(samples$dex, ref = "untrt")
formal <- read.delim(formal_path, colClasses = "character")
qc <- read.delim(qc_path, colClasses = "character")
stopifnot(
    identical(dim(raw), c(63677L, 8L)), is.integer(raw), !anyNA(raw), all(raw >= 0),
    !anyDuplicated(rownames(raw)), !anyDuplicated(colnames(raw)),
    identical(colnames(raw), rownames(samples)), identical(colnames(raw), qc$run),
    identical(as.character(samples$cell), qc$cell), identical(as.character(samples$dex), qc$dex),
    all(table(samples$cell, samples$dex) == 1L), all(samples$albut == "untrt")
)
kept <- raw[rowSums(raw >= 10L) >= 4L, , drop = FALSE]
stopifnot(nrow(kept) == 16139L, !anyDuplicated(formal$gene_id),
          setequal(rownames(kept), formal$gene_id))
cat("Shared input:", ncol(kept), "samples and", nrow(kept), "prefiltered genes. Contrast:",
    paste(contrast, collapse = " "), "BH alpha:", alpha, "\n")

fit_model <- function(label, formula) {
    cat("\nFitting", label, deparse(formula), "\n")
    design_matrix <- model.matrix(formula, samples)
    rank <- qr(design_matrix)$rank
    df <- nrow(design_matrix) - rank
    stopifnot(rank == ncol(design_matrix), df > 0)
    dds <- DESeqDataSetFromMatrix(kept, samples, formula)
    dds <- DESeq(dds, test = "Wald", fitType = "parametric", sfType = "ratio")
    stopifnot(identical(counts(dds), kept), identical(colnames(dds), qc$run))
    fit_type <- attr(dispersionFunction(dds), "fitType")
    default <- results(dds, contrast = contrast, alpha = alpha,
                       pAdjustMethod = "BH", independentFiltering = TRUE)
    no_independent <- results(dds, contrast = contrast, alpha = alpha,
                              pAdjustMethod = "BH", independentFiltering = FALSE)
    no_filters <- results(dds, contrast = contrast, alpha = alpha, pAdjustMethod = "BH",
                          independentFiltering = FALSE, cooksCutoff = FALSE)
    stopifnot(identical(rownames(default), rownames(kept)),
              identical(rownames(no_independent), rownames(default)),
              identical(rownames(no_filters), rownames(default)),
              identical(default$pvalue, no_independent$pvalue),
              all(is.na(default$pvalue) | default$pvalue == no_filters$pvalue))
    status <- rep("tested", nrow(default))
    status[!is.na(default$pvalue) & is.na(default$padj)] <- "independent_filter"
    status[is.na(default$pvalue)] <- "pvalue_NA"
    status[is.na(default$pvalue) & !is.na(no_filters$pvalue)] <- "Cook_cutoff"
    stopifnot(identical(is.na(default$padj), status != "tested"))
    significant <- !is.na(default$padj) & default$padj < alpha
    tab <- data.frame(gene_id = rownames(default), as.data.frame(default),
                      result_status = status, significant = significant)

    # DESeq2 records maxCooks only over model-matrix rows replicated at least three times.
    disp_matrix <- attr(dds, "dispModelMatrix")
    stopifnot(ncol(disp_matrix) == rank, nrow(disp_matrix) == ncol(kept))
    cutoff <- qf(0.99, rank, df)
    model_rows <- apply(design_matrix, 1, paste, collapse = ",")
    replicates <- as.integer(table(model_rows)[model_rows])
    cooks <- assays(dds)[["cooks"]]
    max_default <- mcols(dds)$maxCooks
    stopifnot(identical(dimnames(cooks), dimnames(kept)))
    exceeds <- is.finite(cooks) & cooks > cutoff
    above_default <- is.finite(max_default) & max_default > cutoff
    replacement <- if ("replaceCounts" %in% assayNames(dds)) {
        assays(dds)[["replaceCounts"]] != kept
    } else {
        matrix(FALSE, nrow(kept), ncol(kept))
    }
    stopifnot(all(status != "Cook_cutoff" | above_default))
    summary <- data.frame(
        model = label, formula = deparse(formula), samples = ncol(kept), genes = nrow(kept),
        design_rank = rank, residual_df = df, dispersion_fit = fit_type,
        dispersion_outliers = sum(mcols(dds)$dispOutlier, na.rm = TRUE),
        failed_beta_convergence = sum(!mcols(dds)$betaConv, na.rm = TRUE),
        missing_final_dispersion = sum(!is.finite(dispersions(dds))),
        nominal_cooks_cutoff = cutoff, samples_eligible_for_default_max_cooks = sum(replicates >= 3L),
        genes_with_finite_default_max_cooks = sum(is.finite(max_default)),
        cook_cells_above_nominal_cutoff = sum(exceeds),
        cook_genes_above_nominal_cutoff = sum(rowSums(exceeds) > 0),
        cook_genes_above_default_screen = sum(above_default),
        cook_cutoff_pvalue_NA = sum(status == "Cook_cutoff"),
        max_cooks_all_samples = max(cooks, na.rm = TRUE), missing_cook_cells = sum(is.na(cooks)),
        samples_eligible_for_replacement = sum(replicates >= 7L),
        replaced_counts = sum(replacement), genes_with_replaced_counts = sum(rowSums(replacement) > 0),
        independent_filter_threshold = unname(metadata(default)$filterThreshold),
        valid_pvalue = sum(is.finite(default$pvalue)), valid_padj = sum(is.finite(default$padj)),
        pvalue_NA = sum(is.na(default$pvalue)), padj_NA = sum(is.na(default$padj)),
        independent_filter_NA = sum(status == "independent_filter"),
        other_pvalue_NA = sum(status == "pvalue_NA"),
        significant = sum(significant), up = sum(significant & default$log2FoldChange > 0),
        down = sum(significant & default$log2FoldChange < 0)
    )
    diagnostics <- data.frame(
        gene_id = tab$gene_id, raw_p_default = default$pvalue,
        padj_default = default$padj, raw_p_without_independent_filter = no_independent$pvalue,
        raw_p_without_both_filters = no_filters$pvalue, result_status = status,
        rank_eligible_max_cooks = max_default, any_nominal_cooks_exceedance = rowSums(exceeds) > 0,
        above_default_cooks_screen = above_default, replaced_counts = rowSums(replacement)
    )
    sample_diagnostics <- data.frame(
        model = label, run = qc$run, cell = qc$cell, dex = qc$dex, size_factor = sizeFactors(dds),
        identical_design_rows = replicates, eligible_for_default_max_cooks = replicates >= 3L,
        eligible_for_replacement = replicates >= 7L, nominal_exceedances = colSums(exceeds),
        replaced_counts = colSums(replacement)
    )
    list(tab = tab, summary = summary, diagnostics = diagnostics, samples = sample_diagnostics)
}

write_tsv <- function(table, path) {
    write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

paired <- fit_model("paired", ~ cell + dex)
sort_index <- with(paired$tab, order(padj, pvalue, gene_id, na.last = TRUE))
paired_lines <- capture.output(write_tsv(paired$tab[sort_index, ], stdout()))
if (!identical(paired_lines, readLines(formal_path))) {
    stop("Paired fit does not match the formal DE table. Stop before fitting the sensitivity model.")
}
stopifnot(isTRUE(all.equal(unname(paired$samples$size_factor), as.numeric(qc$size_factor),
                           tolerance = 1e-12)))
cat("Paired result matches the formal DE table byte for byte, including missingness.\n")
unpaired <- fit_model("unpaired", ~ dex)
stopifnot(isTRUE(all.equal(unname(paired$samples$size_factor),
                           unname(unpaired$samples$size_factor), tolerance = 1e-12)))

p <- paired$tab
u <- unpaired$tab[match(p$gene_id, unpaired$tab$gene_id), ]
stopifnot(identical(p$gene_id, u$gene_id))
estimable <- is.finite(p$log2FoldChange) & is.finite(u$log2FoldChange) &
    is.finite(p$lfcSE) & is.finite(u$lfcSE)
eligible <- estimable & is.finite(p$padj) & is.finite(u$padj)
raw_p_p <- paired$diagnostics$raw_p_without_both_filters
raw_p_u <- unpaired$diagnostics$raw_p_without_both_filters[
    match(p$gene_id, unpaired$diagnostics$gene_id)]
raw_common <- is.finite(raw_p_p) & is.finite(raw_p_u)
classify <- function(tab) {
    ifelse(is.na(tab$padj), "padj_missing",
           ifelse(!tab$significant, "not_significant",
                  ifelse(tab$log2FoldChange > 0, "up", "down")))
}
p_class <- classify(p)
u_class <- classify(u)
stopifnot(all(!p$significant | p$log2FoldChange != 0), all(!u$significant | u$log2FoldChange != 0))
comparison <- data.frame(
    gene_id = p$gene_id, paired_lfc = p$log2FoldChange, unpaired_lfc = u$log2FoldChange,
    lfc_delta_unpaired_minus_paired = u$log2FoldChange - p$log2FoldChange,
    paired_lfc_se = p$lfcSE, unpaired_lfc_se = u$lfcSE,
    se_delta_unpaired_minus_paired = u$lfcSE - p$lfcSE,
    paired_padj = p$padj, unpaired_padj = u$padj,
    paired_class = p_class, unpaired_class = u_class, common_estimable = estimable,
    common_valid_padj = eligible, common_finite_unfiltered_pvalue = raw_common
)
delta <- comparison$lfc_delta_unpaired_minus_paired[estimable]
se_delta <- comparison$se_delta_unpaired_minus_paired[estimable]
same_sign <- sign(p$log2FoldChange[estimable]) == sign(u$log2FoldChange[estimable])
summary <- c(
    shared_input_genes = nrow(p), common_estimable = sum(estimable),
    common_valid_padj = sum(eligible), only_paired_valid_padj = sum(!is.na(p$padj) & is.na(u$padj)),
    only_unpaired_valid_padj = sum(is.na(p$padj) & !is.na(u$padj)),
    neither_valid_padj = sum(is.na(p$padj) & is.na(u$padj)),
    same_lfc_sign = sum(same_sign), sign_agreement_fraction = mean(same_sign),
    lfc_pearson = cor(p$log2FoldChange[estimable], u$log2FoldChange[estimable]),
    lfc_spearman = cor(p$log2FoldChange[estimable], u$log2FoldChange[estimable], method = "spearman"),
    lfc_delta_median = median(delta), absolute_lfc_delta_median = median(abs(delta)),
    absolute_lfc_delta_95th_percentile = unname(quantile(abs(delta), 0.95)),
    paired_se_median = median(p$lfcSE[estimable]), unpaired_se_median = median(u$lfcSE[estimable]),
    se_delta_median = median(se_delta), common_finite_unfiltered_pvalue = sum(raw_common),
    unfiltered_raw_p_spearman = cor(raw_p_p[raw_common], raw_p_u[raw_common], method = "spearman")
)
overlap <- do.call(rbind, lapply(c("any", "up", "down"), function(direction) {
    classes <- if (direction == "any") c("up", "down") else direction
    p_hit <- p_class[eligible] %in% classes
    u_hit <- u_class[eligible] %in% classes
    both <- sum(p_hit & u_hit)
    union <- sum(p_hit | u_hit)
    data.frame(direction, denominator = sum(eligible), paired = sum(p_hit), unpaired = sum(u_hit),
               intersection = both, paired_only = sum(p_hit & !u_hit),
               unpaired_only = sum(u_hit & !p_hit), union, jaccard = both / union)
}))
transitions <- as.data.frame(table(paired = p_class[eligible], unpaired = u_class[eligible]))
names(transitions)[3] <- "genes"
model_summary <- rbind(paired$summary, unpaired$summary)
stopifnot(sum(transitions$genes) == sum(eligible))

stopifnot(dir.create(out, recursive = TRUE))
write_tsv(model_summary, file.path(out, "model_summary.tsv"))
write_tsv(data.frame(metric = names(summary), value = unname(summary)),
          file.path(out, "comparison_summary.tsv"))
write_tsv(comparison, file.path(out, "gene_comparison.tsv"))
write_tsv(overlap, file.path(out, "deg_overlap.tsv"))
write_tsv(transitions, file.path(out, "deg_transitions.tsv"))
write_tsv(rbind(paired$samples, unpaired$samples), file.path(out, "sample_diagnostics.tsv"))
for (label in c("paired", "unpaired")) {
    fit <- if (label == "paired") paired else unpaired
    write_tsv(fit$tab, file.path(out, paste0(label, "_results.tsv")))
    write_tsv(fit$diagnostics, file.path(out, paste0(label, "_filter_diagnostics.tsv")))
}
png(file.path(out, "lfc_comparison.png"), width = 1400, height = 1150, res = 160, type = "cairo")
limits <- range(c(p$log2FoldChange[estimable], u$log2FoldChange[estimable]))
plot(p$log2FoldChange[estimable], u$log2FoldChange[estimable],
     xlim = limits, ylim = limits, asp = 1, pch = 16, cex = 0.5, col = "#246C8560",
     xlab = "Paired unshrunken log2 fold change", ylab = "Unpaired unshrunken log2 fold change",
     main = "Dexamethasone effect estimates by donor model",
     sub = sprintf("%s jointly estimable genes, Spearman rho = %.3f",
                   format(sum(estimable), big.mark = ","), summary[["lfc_spearman"]]))
abline(h = 0, v = 0, col = "grey65", lty = 3)
abline(0, 1, col = "#953B35", lty = 2)
invisible(dev.off())
print(model_summary, row.names = FALSE)
print(summary)
print(overlap, row.names = FALSE)
print(transitions, row.names = FALSE)
cat("Completed UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
