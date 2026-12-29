# P1 scientific report validation

## Render and presentation

- **PASS — Isolated render.** Quarto 1.11.10 rendered the source with bundled Pandoc 3.10. No R code executed. The final [render log](render-log.txt) records successful HTML generation with no warnings or errors. The official Linux amd64 release archive matched the published SHA-256 digest `23e95cb200c729f2b3b73269da21cc6e01e8c267c072bb5a19c1977b87bf591c`. [Quarto release](https://github.com/quarto-dev/quarto-cli/releases/tag/v1.11.10)
- **PASS — Eight figures.** Each embedded PNG matches the SHA-256 of its approved source. Chrome Headless Shell loaded all eight with nonzero dimensions and alternative text at desktop and narrow viewport widths.
- **PASS — Four tables.** The rendered sample QC, differential expression, enrichment and G2 overlap tables contain 8, 8, 8 and 2 data rows. All headers and data cells match the saved summaries after formatting. The tables are accessible on both tested widths (1,409 and 344 pixels for the report viewport). Wide tables can scroll horizontally.
- **PASS — Relative links and anchors.** All 20 relative repository links resolve to files in the frozen public scope. All 12 same-document links resolve. Repository links expect `analysis.html` to stay in `report/` inside the project layout. Images are embedded. The five external links are citations.
- **PASS — Public scope.** The render used the [29 pinned project files](inputs-sha256.tsv). No developer-local absolute paths, restricted historical KEGG source files, detailed KEGG mapping/results, GO SQLite files, or mixed GO/KEGG PDFs were packaged in the HTML. The report uses the aggregate GO/KEGG table.

## Consistency with saved scientific results

| Check | Evidence |
| --- | --- |
| Formal model and QC | Four donor pairs, eight samples, `~ cell + dex`, `trt` vs `untrt`, and a minimum of 10 raw counts in at least four samples. PCA PC1 43.0% and PC2 25.4% match the [formal summary](../results/deseq2_airway/analysis_summary.tsv), rounded to one decimal, and refer to the 500 highest-variance genes after VST. |
| Formal differential expression | 63,677 input genes, 16,139 prefiltered genes, and 15,826 valid adjusted P values. The formal result has 313 independent-filtered rows and no missing raw P values. Read-only validation of the frozen full DE attachment confirmed 4,081 significant genes, including 3,130 with absolute log₂ fold change below 1. The two [up](../results/volcano_deg/deg_up.tsv) and [down](../results/volcano_deg/deg_down.tsv) lists exactly match the significant formal gene IDs by sign, with 2,190 and 1,891 genes. |
| GO and KEGG | The [saved enrichment summary](../results/enrichment_airway/enrichment_summary.tsv) matches all eight database-by-direction combinations, including background, foreground, tested terms and significant terms. |
| G1 donor pairing | 16,139 jointly estimable genes and Spearman 0.9946. Among 15,798 genes with eligible adjusted P values in both fits, 2,674 were significant in both (Jaccard 0.6414). These match the [saved comparison](../results/sensitivity/pairing/comparison_summary.tsv) and [overlap table](../results/sensitivity/pairing/deg_overlap.tsv). |
| G2 low-count filtering | The 5- and 20-count comparisons with the 10-count reference have Jaccard values of 0.9873 and 0.9848 on their respective shared valid-`padj` sets. The [saved overlap table](../results/sensitivity/low_count/deg_overlap.tsv) matches all displayed values. |
| G3 descriptive heatmap | The [QC table](../results/heatmap/qc_summary.tsv) records 20 displayed rows in each direction. The [display matrix](../results/heatmap/display_matrix.tsv) has 40 rows, and the rendered plot matches the saved PNG. The report describes design-aware VST and the figure's descriptive scope. |

## Rebuild and verification boundaries

From the project root, with Quarto 1.11.10 on PATH and the approved source files present, run:

```sh
quarto render report/analysis.qmd --to html --no-execute
```

The [versions](software-versions.tsv) distinguish rendering tools from the analysis environment. Verify the delivered files from the report directory with `sha256sum -c SHA256SUMS`.

Public GitHub clean-clone acceptance for Quick Start, paired DESeq2, G1–G3, and the report passed at candidate commit `d111bcf42ac7c0abeb17ba79c70a95e3bddec48f`. Public download and byte-level verification of the eight separate TSV files remain **NOT VERIFIED**. Exact historical enrichment reproduction requires the verified GO inputs and authorized copies of the original KEGG inputs with matching hashes. KEGG redistribution authorization remains **NOT VERIFIED**.
