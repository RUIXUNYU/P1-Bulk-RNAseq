# Run from the project root: Rscript --vanilla scripts/airway_enrichment.R RESOURCE_DIR
# See analysis_parameters.md in the output directory for the required snapshots.
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(1L, 3L))
resource <- args[1]
out <- if (length(args) == 3L) args[2] else "results/enrichment_airway"
full <- if (length(args) == 3L) args[3] else "results/large/enrichment_airway"
stopifnot(out != full, !any(file.exists(c(out, full))))

read_tsv <- function(path) {
    read.delim(path, colClasses = "character", na.strings = "NA", quote = "")
}
write_tsv <- function(x, path) {
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
membership <- read_tsv("results/large/volcano_deg/background_membership.tsv")
coverage <- read_tsv("results/volcano_deg/enrichment_background_summary.tsv")
deg_ids <- list(up = read_tsv("results/volcano_deg/deg_up.tsv")$gene_id,
                down = read_tsv("results/volcano_deg/deg_down.tsv")$gene_id)
stopifnot(!anyDuplicated(membership$gene_id), !anyDuplicated(na.omit(membership$entrez_id)),
          !anyDuplicated(na.omit(membership$kegg_id)),
          setequal(deg_ids$up, membership$gene_id[membership$selection == "Significant up"]),
          setequal(deg_ids$down, membership$gene_id[membership$selection == "Significant down"]))

org <- DBI::dbConnect(RSQLite::SQLite(), file.path(resource, "org.Hs.eg.sqlite"),
                      flags = RSQLite::SQLITE_RO)
go_labels_db <- DBI::dbConnect(RSQLite::SQLite(), file.path(resource, "GO.sqlite"),
                               flags = RSQLite::SQLITE_RO)
go_annot <- lapply(c(BP = "go_bp", MF = "go_mf", CC = "go_cc"), function(table) {
    DBI::dbGetQuery(org, sprintf(paste(
        "SELECT DISTINCT a.go_id AS ID, g.gene_id AS key",
        "FROM %s a JOIN genes g ON a._id = g._id WHERE a.go_id LIKE 'GO:%%'"
    ), table))
})
org_info <- DBI::dbReadTable(org, "metadata")
go_info <- DBI::dbReadTable(go_labels_db, "metadata")
go_labels <- DBI::dbGetQuery(go_labels_db, "SELECT go_id, term, ontology FROM go_term")
DBI::dbDisconnect(org)
DBI::dbDisconnect(go_labels_db)
go_date <- go_info$value[go_info$name == "GOSOURCEDATE"]
stopifnot(identical(go_date, org_info$value[org_info$name == "GOSOURCEDATE"]))

read_kegg <- function(name, columns) {
    read.delim(file.path(resource, name), header = FALSE, col.names = columns,
               colClasses = "character", quote = "")
}
kegg_pairs <- read_kegg("link_pathway_hsa", c("key", "ID"))
kegg_pairs$ID <- sub("^path:", "", kegg_pairs$ID)
kegg_labels <- read_kegg("list_pathway_hsa", c("ID", "Description"))
kegg_labels$ID <- sub("^path:", "", kegg_labels$ID)
kegg_labels$Description <- sub(" - Homo sapiens \\(human\\)$", "", kegg_labels$Description)
kegg_info <- readLines(file.path(resource, "info_pathway"))
stopifnot(!anyDuplicated(kegg_labels$ID), all(grepl("^hsa[0-9]{5}$", kegg_pairs$ID)),
          all(grepl("^hsa:", kegg_pairs$key)))

catalog <- c(go_annot, list(KEGG = kegg_pairs))
membership_flags <- c(BP = "go_bp", MF = "go_mf", CC = "go_cc", KEGG = "kegg_pathway")
alpha <- 0.05
min_size <- 10L
max_size <- 500L
display_limit <- 12L
tables <- list()
summaries <- list()

for (database in names(catalog)) {
    key <- if (database == "KEGG") "kegg_id" else "entrez_id"
    background <- membership[membership[[membership_flags[[database]]]] == "TRUE", ]
    annotation <- catalog[[database]]
    observed_background <- membership$gene_id[membership[[key]] %in% annotation$key]
    stopifnot(setequal(background$gene_id, observed_background),
              !anyNA(background[[key]]), !anyDuplicated(background[[key]]))
    annotation$gene_id <- background$gene_id[match(annotation$key, background[[key]])]
    gene_sets <- split(annotation$gene_id[!is.na(annotation$gene_id)],
                       annotation$ID[!is.na(annotation$gene_id)])
    gene_sets <- lapply(gene_sets, unique)
    sizes <- lengths(gene_sets)
    qualified <- sizes >= min_size & sizes <= max_size
    tested <- gene_sets[qualified]
    set_size <- sizes[qualified]
    total_bg <- nrow(background)
    current_coverage <- coverage[coverage$database == database, ]
    stopifnot(total_bg == as.integer(current_coverage$background))

    if (database == "KEGG") {
        descriptions <- kegg_labels$Description[match(names(tested), kegg_labels$ID)]
    } else {
        labels <- go_labels[go_labels$ontology == database, ]
        descriptions <- labels$term[match(names(tested), labels$go_id)]
    }
    no_label <- is.na(descriptions) | !nzchar(descriptions)
    descriptions[no_label] <- names(tested)[no_label]

    for (direction in names(deg_ids)) {
        foreground <- intersect(deg_ids[[direction]], background$gene_id)
        total_fg <- length(foreground)
        stopifnot(total_fg == as.integer(current_coverage[[direction]]), total_fg > 0)
        hits <- lapply(tested, function(set) sort(intersect(set, foreground)))
        counts <- lengths(hits)
        p <- phyper(counts - 1L, set_size, total_bg - set_size, total_fg, lower.tail = FALSE)
        adjusted <- p.adjust(p, method = "BH")
        result <- data.frame(
            ID = names(tested), Description = descriptions, database = database,
            direction = direction, GeneRatio = paste0(counts, "/", total_fg),
            BgRatio = paste0(set_size, "/", total_bg), FoldEnrichment = (counts / total_fg) / (set_size / total_bg),
            pvalue = unname(p), p.adjust = unname(adjusted),
            geneID = vapply(hits, paste, collapse = "/", FUN.VALUE = character(1)),
            Count = unname(counts), term_size = unname(set_size),
            foreground_size = total_fg, background_size = total_bg,
            row.names = NULL
        )
        result <- result[order(result$p.adjust, result$pvalue, result$ID), ]
        name <- paste(database, direction, sep = "_")
        tables[[name]] <- result
        summaries[[name]] <- data.frame(
            database = database, direction = direction, background = total_bg,
            foreground = total_fg, foreground_excluded = length(deg_ids[[direction]]) - total_fg,
            tested_terms = nrow(result), significant_terms = sum(result$p.adjust < alpha),
            zero_overlap_tests = sum(result$Count == 0), missing_term_names = sum(no_label),
            terms_below_min_size = sum(sizes < min_size), terms_above_max_size = sum(sizes > max_size)
        )
    }
}

for (path in c(out, full)) stopifnot(dir.create(path, recursive = TRUE))
for (name in names(tables)) write_tsv(tables[[name]], file.path(full, paste0(name, ".tsv")))
summary_table <- do.call(rbind, summaries)
write_tsv(summary_table, file.path(out, "enrichment_summary.tsv"))
print(summary_table, row.names = FALSE)
print(org_info[org_info$name %in% c("EGSOURCEDATE", "ENSOURCEDATE", "GOEGSOURCEDATE"), ],
      row.names = FALSE)
cat(kegg_info, sep = "\n")

plot_result <- function(result, type) {
    top <- head(result[result$p.adjust < alpha, ], display_limit)
    database <- result$database[1]
    label <- if (database == "KEGG") database else paste("GO", database)
    title <- paste(label, if (result$direction[1] == "up") "upregulated" else "downregulated")
    subtitle <- sprintf("%s significant terms | %s tested | Foreground n = %s | Background N = %s",
                        sum(result$p.adjust < alpha), nrow(result), result$foreground_size[1],
                        result$background_size[1])
    if (nrow(top) == 0L) {
        return(ggplot2::ggplot() +
            ggplot2::annotate("text", x = 0, y = 0, label = "No terms with BH-adjusted P < 0.05") +
            ggplot2::labs(title = title, subtitle = subtitle) + ggplot2::theme_void(base_size = 13))
    }
    wrapped <- vapply(paste0(top$Description, " [", top$ID, "]"), function(label) {
        paste(strwrap(label, width = 48), collapse = "\n")
    }, character(1))
    top$term_label <- factor(wrapped, levels = rev(wrapped))
    top$gene_fraction <- top$Count / top$foreground_size
    top$score <- -log10(top$p.adjust)
    plot <- ggplot2::ggplot(top, ggplot2::aes(y = term_label)) +
        ggplot2::labs(title = title, subtitle = subtitle, y = NULL,
                      caption = paste("Up to 12 significant terms, ordered by BH-adjusted P value.",
                                      "Colour scales are panel-specific.")) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                       panel.grid.major.y = ggplot2::element_blank(),
                       plot.title = ggplot2::element_text(face = "bold", size = 18),
                       plot.margin = ggplot2::margin(16, 18, 16, 18))
    if (type == "dotplot") {
        return(plot + ggplot2::geom_point(ggplot2::aes(x = gene_fraction, size = Count, colour = score)) +
                   ggplot2::scale_colour_gradient(low = "#16768B", high = "#7B2268") +
                   ggplot2::scale_size_continuous(range = c(3, 9)) +
                   ggplot2::labs(x = "Fraction of mapped directional DEG", colour = "-log10(BH P)", size = "Genes"))
    }
    plot + ggplot2::geom_col(ggplot2::aes(x = Count, fill = score), width = 0.65) +
        ggplot2::scale_fill_gradient(low = "#16768B", high = "#7B2268") +
        ggplot2::labs(x = "Overlapping genes", fill = "-log10(BH P)")
}
for (type in c("dotplot", "barplot")) {
    grDevices::cairo_pdf(file.path(out, paste0(type, ".pdf")), width = 11, height = 8.5,
                         onefile = TRUE)
    for (table in tables) print(plot_result(table, type))
    grDevices::dev.off()
}

writeLines(c(
    "# Airway GO and KEGG over-representation analysis",
    "",
    "- Foregrounds: dex-up and dex-down DEG at DESeq2 BH-adjusted P < 0.05, restricted to",
    "  the corresponding audited background. No fold-change cutoff.",
    "- Backgrounds and Ensembl-to-NCBI/KEGG mappings: the audited volcano/DEG TSVs.",
    "- GO membership: direct human BP, MF, and CC annotations, all snapshot evidence codes.",
    "  No additional propagation to parent terms was applied.",
    "- KEGG membership: human hsa pathway links from the same input used for the background audit.",
    "- Test: one-sided hypergeometric upper tail. Only terms with 10–500 unique genes",
    "  in their audited background were tested. Apply BH separately within each of eight",
    "  database-by-direction families, including zero-overlap tests with P = 1.",
    "- Report: all tested terms. A blank geneID means Count = 0. Nonblank geneID values",
    "  are slash-separated original Ensembl IDs. Plots show up to 12 terms at BH P < 0.05.",
    "",
    "## Annotation snapshots",
    "",
    paste0("- GO: org.Hs.eg.db 3.18.0 for membership and GO.db 3.18.0 for names. GO source date: ", go_date, "."),
    "- KEGG REST human links and pathway names. See the run log for update date and checksums.",
    "- Local copies of KEGG inputs are under the ignored full-results directory.",
    "- Resource directory needs org.Hs.eg.sqlite, GO.sqlite, link_pathway_hsa, list_pathway_hsa,",
    "  and info_pathway. The first two files are available in the Bioconductor 3.18 source packages.",
    "- GO: https://bioconductor.uib.no/packages/3.18/data/annotation/",
    "- KEGG: https://rest.kegg.jp/link/pathway/hsa and https://rest.kegg.jp/list/pathway/hsa",
    "",
    "These exploratory results are conditional on the DEG rule, mapping, and annotation snapshot.",
    "Gene-set overlap and detectability can influence the number and interpretation of significant terms."
), file.path(out, "analysis_parameters.md"))
print(sessionInfo())
cat("Completed UTC", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
