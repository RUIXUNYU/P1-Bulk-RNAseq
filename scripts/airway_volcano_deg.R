# Run from the project root. See the generated enrichment_background_rules.md
# for the annotation files required in the resource directory.
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(1L, 3L))
resources <- args[1]
out <- if (length(args) == 3L) args[2] else "results/volcano_deg"
audit <- if (length(args) == 3L) args[3] else "results/large/volcano_deg"
stopifnot(out != audit, !any(file.exists(c(out, audit))))

input <- "results/large/deseq2_airway/differential_expression.tsv"
fields <- c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
de <- read.delim(input, colClasses = "character", na.strings = "NA")
stopifnot(all(c(fields, "result_status", "significant") %in% names(de)))
lfc <- as.numeric(de$log2FoldChange)
padj <- as.numeric(de$padj)
eligible <- !is.na(padj)
alpha <- 0.05
stopifnot(all(is.finite(lfc)), all(is.finite(padj[eligible])),
          all(padj[eligible] > 0 & padj[eligible] <= 1),
          all(is.na(padj) == is.na(de$padj)),
          all(is.na(padj) == (de$result_status == "independent_filter")))
significant <- eligible & padj < alpha
up <- significant & lfc > 0
down <- significant & lfc < 0
small <- abs(lfc) < 1
stopifnot(all(significant == (de$significant == "TRUE")),
          sum(up) + sum(down) == sum(significant))

base_id <- sub("\\.[0-9]+$", "", de$gene_id)
valid_id <- grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", de$gene_id)
stopifnot(!anyNA(de$gene_id), all(valid_id), !anyDuplicated(de$gene_id),
          !anyDuplicated(base_id))

sqlite <- file.path(resources, "org.Hs.eg.sqlite")
connection <- DBI::dbConnect(RSQLite::SQLite(), sqlite, flags = RSQLite::SQLITE_RO)
mapping <- DBI::dbGetQuery(connection, paste(
    "SELECT DISTINCT e.ensembl_id, g.gene_id AS entrez_id",
    "FROM ensembl e JOIN genes g ON e._id = g._id"
))
db_metadata <- DBI::dbReadTable(connection, "metadata")
go <- lapply(c(BP = "go_bp", MF = "go_mf", CC = "go_cc"), function(table) {
    DBI::dbGetQuery(connection, sprintf(paste(
        "SELECT DISTINCT g.gene_id FROM %s a JOIN genes g ON a._id = g._id",
        "WHERE a.go_id LIKE 'GO:%%'"
    ), table))$gene_id
})
DBI::dbDisconnect(connection)

read_kegg <- function(name, columns) {
    read.delim(file.path(resources, name), header = FALSE, col.names = columns,
               colClasses = "character")
}
kegg_ids <- unique(read_kegg("conv_ncbi-geneid_hsa", c("kegg_id", "entrez_id")))
stopifnot(all(grepl("^hsa:", kegg_ids$kegg_id)),
          all(grepl("^ncbi-geneid:[0-9]+$", kegg_ids$entrez_id)))
kegg_ids$entrez_id <- sub("^ncbi-geneid:", "", kegg_ids$entrez_id)
kegg_links <- read_kegg("link_pathway_hsa", c("kegg_id", "pathway"))
stopifnot(all(grepl("^hsa:", kegg_links$kegg_id)),
          all(grepl("^path:hsa[0-9]{5}$", kegg_links$pathway)))

# Require one-to-one mappings within the eligible DE universe.
unique_pairs <- function(pairs) {
    pairs <- unique(pairs)
    pairs[!(duplicated(pairs[[1]]) | duplicated(pairs[[1]], fromLast = TRUE)), ]
}
eligible_map <- mapping[mapping$ensembl_id %in% base_id[eligible], ]
single_entrez <- unique_pairs(eligible_map)
entrez_map <- unique_pairs(single_entrez[, c("entrez_id", "ensembl_id")])
entrez <- entrez_map$entrez_id[match(base_id, entrez_map$ensembl_id)]
kegg_present <- kegg_ids[kegg_ids$entrez_id %in% entrez_map$entrez_id, ]
kegg_single <- unique_pairs(kegg_present[, c("entrez_id", "kegg_id")])
kegg_map <- unique_pairs(kegg_single[, c("kegg_id", "entrez_id")])
kegg_gene <- kegg_map$kegg_id[match(entrez, kegg_map$entrez_id)]

go_flags <- lapply(go, function(annotated) eligible & !is.na(entrez) & entrez %in% annotated)
kegg_flag <- eligible & !is.na(kegg_gene) & kegg_gene %in% kegg_links$kegg_id
backgrounds <- c(go_flags, list(KEGG = kegg_flag))
coverage <- do.call(rbind, lapply(names(backgrounds), function(name) {
    members <- backgrounds[[name]]
    data.frame(database = name, background = sum(members),
               up = sum(members & up), down = sum(members & down),
               eligible_not_in_background = sum(eligible & !members))
}))
coverage$up_not_in_background <- sum(up) - coverage$up
coverage$down_not_in_background <- sum(down) - coverage$down

stats <- c(input_genes = nrow(de), plotted_genes = sum(eligible),
           padj_NA = sum(!eligible), padj_NA_independent_filter = sum(!eligible),
           significant = sum(significant), not_significant = sum(eligible & !significant),
           up = sum(up), down = sum(down), significant_abs_lfc_lt_1 = sum(significant & small),
           up_abs_lfc_lt_1 = sum(up & small), down_abs_lfc_lt_1 = sum(down & small),
           significant_abs_lfc_ge_1 = sum(significant & !small),
           up_abs_lfc_ge_1 = sum(up & !small), down_abs_lfc_ge_1 = sum(down & !small),
           valid_ensembl_format = sum(valid_id), versioned_ids = sum(base_id != de$gene_id),
           unversioned_ids = sum(base_id == de$gene_id),
           duplicate_gene_ids = anyDuplicated(de$gene_id),
           duplicate_base_ids = anyDuplicated(base_id),
           eligible_without_entrez_mapping = sum(eligible & !base_id %in% eligible_map$ensembl_id),
           eligible_with_multiple_entrez = length(unique(eligible_map$ensembl_id)) - nrow(single_entrez),
           eligible_with_shared_entrez = nrow(single_entrez) - nrow(entrez_map),
           eligible_one_to_one_entrez = nrow(entrez_map),
           eligible_one_to_one_kegg_gene = nrow(kegg_map))

group_levels <- c("Not significant", "Significant down", "Significant up")
category <- factor(ifelse(up, group_levels[3], ifelse(down, group_levels[2], group_levels[1])),
                   levels = group_levels)
points <- data.frame(lfc = lfc[eligible], score = -log10(padj[eligible]),
                     category = category[eligible])
points <- points[order(points$category), ]
legend <- sprintf("%s (%s)", group_levels,
                  format(as.vector(table(points$category)), big.mark = ",", trim = TRUE))
volcano <- ggplot2::ggplot(points, ggplot2::aes(lfc, score, colour = category)) +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = "dashed",
                        colour = "#526177", linewidth = 0.5) +
    ggplot2::geom_point(size = 1.35, alpha = 0.68) +
    ggplot2::scale_colour_manual(values = c("#9CA7B7", "#116A9C", "#BD432D"),
                                 labels = legend) +
    ggplot2::labs(title = "Dexamethasone response in airway smooth muscle",
                  subtitle = "Paired DESeq2 Wald test  |  4 cell lines, 8 samples",
                  x = expression("Unshrunken " * log[2] * " fold change (dex / control)"),
                  y = expression(-log[10] * "(BH-adjusted P value)"), colour = NULL,
                  caption = sprintf("%s genes without adjusted P values are omitted. Dashed line: padj = %.2f.",
                                    sum(!eligible), alpha)) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(alpha = 1, size = 3))) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
                   plot.title = ggplot2::element_text(face = "bold", size = 18),
                   plot.caption = ggplot2::element_text(hjust = 0, colour = "#526177"),
                   plot.margin = ggplot2::margin(14, 18, 12, 18))

for (directory in c(out, audit)) stopifnot(dir.create(directory, recursive = TRUE))
write_tsv <- function(x, path) {
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_tsv(de[up, fields], file.path(out, "deg_up.tsv"))
write_tsv(de[down, fields], file.path(out, "deg_down.tsv"))
write_tsv(data.frame(metric = names(stats), count = unname(stats)),
          file.path(out, "screening_summary.tsv"))
write_tsv(coverage, file.path(out, "enrichment_background_summary.tsv"))
write_tsv(data.frame(gene_id = de$gene_id[eligible], entrez_id = entrez[eligible],
                     kegg_id = kegg_gene[eligible], go_bp = go_flags$BP[eligible],
                     go_mf = go_flags$MF[eligible], go_cc = go_flags$CC[eligible],
                     kegg_pathway = kegg_flag[eligible], selection = as.character(category[eligible])),
          file.path(audit, "background_membership.tsv"))
writeLines(c(
    "# GO and KEGG background rules",
    "",
    "1. Start with genes from the paired DESeq2 contrast that have finite adjusted P values.",
    "   These genes were eligible for the same DEG rule used for the foreground. Keep both",
    "   significant and nonsignificant genes in this candidate universe.",
    "2. Keep the original Ensembl ID in all outputs. For lookup, remove only a terminal",
    "   numeric version suffix and check for ID collisions. Map human Ensembl genes to",
    "   NCBI Gene IDs using org.Hs.eg.db 3.18.0. Exclude unmapped IDs, Ensembl genes",
    "   with several targets, and shared targets among the remaining eligible IDs.",
    "3. For GO, require at least one direct annotation in the chosen ontology",
    "   (BP, MF, or CC). This audit includes all evidence codes in the snapshot.",
    "4. For KEGG, require an unambiguous conversion to a human KEGG gene (hsa)",
    "   with at least one human pathway link. Exclude shared or multiple KEGG targets.",
    "5. Intersect each directional foreground with its database-specific background.",
    "   Reconcile the background with the exact gene-to-term mapping used by the",
    "   enrichment method, then report losses, tested term counts, and term-level BH.",
    "",
    "These are mapping and annotation eligibility checks. No enrichment was run.",
    "The OrgDb Ensembl lookup is a later annotation snapshot than the aligner annotation",
    "used for airway. Unmapped and ambiguous genes remain in the DE results.",
    "See the run log for source dates and checksums.",
    "",
    "## Reproduction inputs",
    "",
    "Run `Rscript --vanilla scripts/airway_volcano_deg.R RESOURCE_DIR` from the project root.",
    "To preserve existing results, append two new output directories when rerunning.",
    "",
    "- `org.Hs.eg.sqlite`: extract `org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite`",
    "  from https://bioconductor.uib.no/packages/3.18/data/annotation/src/contrib/org.Hs.eg.db_3.18.0.tar.gz",
    "- `conv_ncbi-geneid_hsa`: https://rest.kegg.jp/conv/ncbi-geneid/hsa",
    "- `link_pathway_hsa`: https://rest.kegg.jp/link/pathway/hsa",
    "- `info_pathway`: https://rest.kegg.jp/info/pathway"
), file.path(out, "enrichment_background_rules.md"))

ggplot2::ggsave(file.path(out, "volcano.png"), volcano, width = 9, height = 6.25,
                dpi = 220, device = "png", type = "cairo", bg = "white")
ggplot2::ggsave(file.path(out, "volcano.pdf"), volcano, width = 9, height = 6.25,
                device = grDevices::cairo_pdf, bg = "white")
print(stats)
print(coverage, row.names = FALSE)
print(db_metadata[db_metadata$name %in% c("EGSOURCEDATE", "ENSOURCEDATE", "GOSOURCEDATE", "GOEGSOURCEDATE"), ],
      row.names = FALSE)
cat(readLines(file.path(resources, "info_pathway")), sep = "\n")
print(sessionInfo())
cat("Completed UTC", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
