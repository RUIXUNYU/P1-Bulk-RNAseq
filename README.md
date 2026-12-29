# P1 - Bulk RNA-seq Differential Expression Analysis

- **Research goal.** Measure the transcriptional response to dexamethasone in donor-matched human airway smooth muscle cells.
- **My contribution.** I independently prepared the packaged gene counts and sample metadata, ran the statistical analyses, created the figures, and documented the workflow.
- **Main finding.** The paired analysis identified 4,081 significant genes at `padj < 0.05`. Genes with higher expression after dexamethasone treatment were enriched for actin cytoskeleton terms.
- **Tools and repository.** R, Bioconductor (`airway` and DESeq2), and ggplot2. [P1-Bulk-RNAseq on GitHub](https://github.com/RUIXUNYU/P1-Bulk-RNAseq)

**Project status.** The primary analysis is complete and was independently reproduced on Ubuntu 24.04 under WSL2 with R 4.3.3 and Bioconductor 3.18, using the packaged `airway` counts and archived, checksum-verified annotations. Public GitHub clean-clone verification passed for Quick Start, the paired DESeq2 analysis, G1–G3, and the Quarto report at candidate commit `d111bcf42ac7c0abeb17ba79c70a95e3bddec48f`. The statistical downloads and formal release are pending.

## Quick start

Run a standalone demonstration of the paired DESeq2 workflow with the packaged `airway` counts. Use a Cairo-enabled R installation with `airway`, `DESeq2`, `ggplot2`, and `pheatmap`. The tested versions are listed in the [R dependency manifest](reproducibility/r-package-versions.tsv).

```sh
bash quick_start.sh
```

The [quick-start script](quick_start.sh) runs the DESeq2 stage in a new temporary directory and prints the directory path. It generates a differential expression table, QC summaries, and diagnostic plots including PCA and MA. The example needs neither FASTQ files nor GO/KEGG resources. See the [public workflow](#public-workflow-de-and-g1g3) and the separate [historical enrichment workflow](#historical-enrichment-with-authorized-inputs).

## Research question

How does dexamethasone change gene expression in primary human airway smooth muscle cells after accounting for baseline differences between donor cell lines? Airway smooth muscle contributes to airway narrowing in asthma and is exposed to glucocorticoid treatment. This paired reanalysis identifies transcriptomic responses to dexamethasone and explores functions over-represented among genes with higher or lower expression.

## Data and experimental design

The source study profiled four primary human airway smooth muscle cell lines. The [GEO series GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778&targ=self&form=text&view=brief) contains 16 samples across vehicle control, dexamethasone, albuterol, and the combined treatment. The corresponding reads are archived under [SRA study SRP033351](https://www.ncbi.nlm.nih.gov/sra?term=SRP033351). The primary publication is [Himes et al. (2014), PLOS ONE 9(6), e99625](https://doi.org/10.1371/journal.pone.0099625), PMID 24926665.

This project uses the eight-sample subset in [Bioconductor airway 1.22.0](https://bioconductor.uib.no/packages/3.18/data/experiment/html/airway.html). Each donor cell line contributes one vehicle control (`untrt`) and one sample treated with 1 µM dexamethasone for 18 hours (`trt`). Neither group received albuterol. All four pairs were retained. The input is the packaged 63,677 × 8 integer count matrix. The package documents STAR alignment to GRCh37 with Ensembl release 75 annotation, followed by gene-level counting with `summarizeOverlaps()`. The historical BioMart snapshot used for the exact counting features remains to be confirmed. This workflow begins with the packaged counts.

## Analysis workflow

1. Match the sample metadata to the count columns. Keep genes with at least 10 raw counts in at least 4 samples. Use variance-stabilized counts for PCA and the Euclidean sample-distance heatmap.
2. Fit DESeq2 to the raw counts with the paired design `~ cell + dex`. Compare `trt` with `untrt` using a two-sided Wald test and Benjamini–Hochberg (BH) correction. Inspect the dispersion fit, MA plot, and Cook’s distance. [DESeq2 and sample QC script](scripts/airway_deseq2.R)
3. Define differential expression at `padj < 0.05`. Use the sign of the unshrunken log₂ fold change to split upregulated and downregulated genes. Retain all significant genes, including those with an absolute log₂ fold change below 1, and count this subset separately. The volcano plot omits the 313 genes with unavailable adjusted P values and reports that omission. [Volcano, DEG, and background-audit script](scripts/airway_volcano_deg.R)
4. Test GO BP, MF, CC, and human KEGG enrichment separately for each direction. Use the audited, database-specific background and a one-sided hypergeometric test for terms with 10–500 background genes. Apply BH separately within each of the eight database-by-direction families, including zero-overlap tests. [GO and KEGG enrichment script](scripts/airway_enrichment.R)

The [analysis decision log](docs/decision-log.md) records the rationale and limitations of the choices used in the formal workflow.

## Results

Of the 63,677 input features, 16,139 passed prefiltering and 15,826 had an adjusted P value. At `padj < 0.05`, 4,081 genes were significant, with 2,190 higher and 1,891 lower in the dexamethasone condition. Of those, 3,130 had an absolute log₂ fold change below 1. In the PCA of the 500 most variable genes in the variance-stabilized counts, PC1 and PC2 explained 43.0% and 25.4% of the variance, respectively.

The upregulated and downregulated sets yielded 34 and 20 significant GO Biological Process terms and 81 and 14 significant KEGG pathways, respectively, at `p.adjust < 0.05` within each test family. Actin cytoskeleton organization and regulation of the actin cytoskeleton were among the enriched terms for upregulated genes. Cell adhesion and collagen-containing extracellular matrix were among the enriched terms for downregulated genes. [Enrichment summary](results/enrichment_airway/enrichment_summary.tsv)

| Output | Files |
|---|---|
| Sample and model diagnostics | [PCA](results/deseq2_airway/pca.png), [sample-distance heatmap](results/deseq2_airway/sample_distances.png), [MA plot](results/deseq2_airway/ma_plot.png), [dispersion fit](results/deseq2_airway/dispersion_plot.png), [Cook’s distance](results/deseq2_airway/cooks_distance.png), [QC table](results/deseq2_airway/sample_qc.tsv), [DESeq2 summary](results/deseq2_airway/analysis_summary.tsv) |
| Differential expression | [Volcano PNG](results/volcano_deg/volcano.png), [volcano PDF](results/volcano_deg/volcano.pdf), [upregulated genes](results/volcano_deg/deg_up.tsv), [downregulated genes](results/volcano_deg/deg_down.tsv), [screening summary](results/volcano_deg/screening_summary.tsv) |
| Functional enrichment | [Aggregate summary](results/enrichment_airway/enrichment_summary.tsv), [background and mapping rules](results/volcano_deg/enrichment_background_rules.md), [background coverage](results/volcano_deg/enrichment_background_summary.tsv), [analysis parameters](results/enrichment_airway/analysis_parameters.md) |

The workflow generates the complete DESeq2 table at `results/large/deseq2_airway/differential_expression.tsv`. The eight full enrichment tables and per-gene background audit remain local reference outputs. The v1.0 download scope includes one authoritative copy of the full DESeq2 table and seven G1/G2 tables. The eight frozen local files matched their recorded SHA-256 hashes. The planned delivery is eight separate GitHub Release assets. Public download links and download-side SHA-256 verification remain pending.

## Sensitivity analyses and expression heatmap

The paired `~ cell + dex` model and the 10-count prefilter remain the primary analysis. The summaries below describe the completed local analyses.

- [G1: Donor pairing](#g1-donor-pairing)
- [G2: Low-count filtering](#g2-low-count-filtering)
- [G3: Descriptive expression heatmap](#g3-descriptive-expression-heatmap)

### G1 donor pairing

To assess the effect of accounting for donors, we compared `~ cell + dex` with `~ dex` on the same samples and prefiltered genes. Across 16,139 jointly estimable genes, the Spearman correlation of log₂ fold changes was 0.9946. Among 15,798 genes with valid adjusted P values in both fits, 2,674 passed `padj < 0.05` in both (Jaccard 0.6414). The unpaired fit is a sensitivity comparison.

### G2 low-count filtering

To assess prefilter sensitivity, we refit the paired model at 5, 10, and 20 raw counts in at least four samples, applying BH separately to each fit. The 10-count fit matched the formal results. Compared with that baseline, the 5- and 20-count fits had DEG Jaccard similarities of 0.9873 and 0.9848, respectively, among genes with valid adjusted P values in both fits.

### G3 descriptive expression heatmap

The heatmap displays 20 upregulated and 20 downregulated genes from the formal results using design-aware VST (`blind = FALSE`) and row-wise z-scores. Gene rows were clustered separately by direction, and sample columns were kept in donor pairs. This display describes relative expression patterns in the same eight samples and provides no independent statistical validation.

## v1.0 release scope

The [scientific report (HTML)](report/analysis.html) presents the completed formal and supplementary analyses using saved results and figures. Open it from the project checkout to follow its relative links to supporting files. The [Quarto source](report/analysis.qmd) and [report validation record](report/verification.md) accompany the HTML. Independent local rendering with Quarto 1.11.10 and Pandoc 3.10 reproduced the accepted HTML byte for byte.

The v1.0 scope includes the 56 frozen repository files, the separate Quarto report deliverables, and eight statistical downloads. The standalone metadata CSV, literature evidence matrix, and English research talk are deferred for this release.

The two mixed GO/KEGG PDFs, `results/enrichment_airway/dotplot.pdf` and `results/enrichment_airway/barplot.pdf`, were already present on the public default branch at baseline commit `3da3a89c6909a6ef09408ae294f050b22130c1d6`. They are historical outputs excluded from the v1.0 file list, download assets, and report. The repository history and existing files retain their current state.

The [project MIT license](LICENSE) covers the project software and documentation. The [renv bootstrap license notice](reproducibility/renv-validation.md#third-party-license-renv-bootstrap) covers the upstream activation script. The upstream [airway 1.22.0 package](https://bioconductor.uib.no/packages/3.18/data/experiment/html/airway.html) lists LGPL and cites the Himes et al. study. See the [KEGG terms of use](https://www.kegg.jp/kegg/legal.html) for the external resource. The public scope includes aggregate enrichment results and input checksums. Historical KEGG snapshots and authorization-pending materials remain outside the v1.0 distribution.

## Reproduce the analysis

### Verification scope

- **Verified environment.** Ubuntu 24.04 WSL2, R 4.3.3, Bioconductor 3.18, and Cairo graphics. The run used a fresh project directory and an empty R package library isolated from the existing user and site libraries. All 58 source packages, including the seven direct dependencies, installed at their recorded versions.
- **Verified outputs.** The three-stage run reproduced 17 statistical and audit tables and six PNGs byte for byte. The pages of all three PDFs rendered identically to the original exports.
- **Verified inputs.** `airway` 1.22.0 supplied the gene counts. Enrichment used the Bioconductor 3.18 annotation databases `org.Hs.eg.db` and `GO.db` 3.18.0 and the archived KEGG human pathway files from the original run. All six annotation files matched their recorded SHA-256 hashes.
- **Verified locked environment.** An isolated `renv` restore matched all 58 recorded versions, and Quick Start matched its eight reference outputs. See the [lockfile](renv.lock) and [restore evidence](reproducibility/renv-validation.md).
- **Independent validation from a local candidate clone.** On Ubuntu 24.04.5 LTS under WSL2 with R 4.3.3 and Bioconductor 3.18, an isolated restore matched all 58 baseline package versions. Quick Start, the paired DESeq2 results, and G1–G3 passed comparisons against archived references. The G3 PDF matched at the page-pixel level. The Volcano PNG and PDF were checked as archived figures. An independent clone from public GitHub at the candidate SHA above confirmed the same public analysis outputs and reproduced the Quarto HTML byte for byte. Clean-clone regeneration of the combined Volcano/background and historical enrichment stages remains unverified.
- **Outside the verification scope.** Other operating systems, R versions, and compiler toolchains, the use of newer or live GO or KEGG data, and rebuilding the original gene-count matrix from FASTQ. Exact reproduction from a fresh checkout requires the archived annotation files in addition to the repository contents.

[Direct package versions](reproducibility/r-package-versions.tsv) and [annotation checksums](reproducibility/annotation-sha256.txt) are recorded. The full independent-run logs and resolved package installation plan are archived locally under `outputs/logs/independent_reproduction/`. The project version manifest covers direct dependencies. For the specific transitive versions used in the verification, consult the archived installation plan.

In the earlier full run, the analysis scripts completed without R warnings or errors. Source installation emitted two DESeq2 warnings for a deprecated Armadillo API and 49 RSQLite warnings. Of the RSQLite warnings, 48 came from bundled Boost concept checks. One flagged a potentially unsafe `fclose()` call in an import error path. This workflow opens the annotation databases read-only and queries existing tables. The file-import path was outside the scope of verification. The archived logs contain the full compiler output. The later Quick Start import warning is documented in the [restore evidence](reproducibility/renv-validation.md).

### Public workflow: DE and G1–G3

The public workflow was verified at the candidate SHA above. Restore the isolated R library using the [restore instructions](reproducibility/renv-validation.md), then run `bash quick_start.sh`. The intended public checks cover the formal paired DESeq2 stage and G1–G3. G3 uses the checked-in formal upregulated and downregulated DEG tables with the regenerated DESeq2 and sample QC outputs. These checks use no KEGG snapshots.

From the candidate repository root, set and export `P1_RESTORE_LIB` to the absolute restored-library path, then run in a fresh directory:

```sh
set -e
export R_LIBS_USER="$P1_RESTORE_LIB" R_LIBS_SITE=NULL
unset R_LIBS
run_dir=$(mktemp -d)
mkdir -p "$run_dir/scripts" "$run_dir/results/volcano_deg" "$run_dir/outputs/logs"
cp scripts/airway_deseq2.R scripts/sensitivity_pairing.R scripts/sensitivity_low_count.R \
   scripts/airway_gene_heatmap.R "$run_dir/scripts/"
cp results/volcano_deg/deg_up.tsv results/volcano_deg/deg_down.tsv "$run_dir/results/volcano_deg/"
cd "$run_dir"
Rscript --vanilla scripts/airway_deseq2.R > outputs/logs/deseq2_airway.log 2>&1
Rscript --vanilla scripts/sensitivity_pairing.R > outputs/logs/sensitivity_pairing.log 2>&1
Rscript --vanilla scripts/sensitivity_low_count.R > outputs/logs/sensitivity_low_count.log 2>&1
Rscript --vanilla scripts/airway_gene_heatmap.R > outputs/logs/airway_gene_heatmap.log 2>&1
```

Compare the regenerated DE table, QC and G1–G3 outputs with the formal references and the published artifacts when available. Use the archived Volcano figure and DEG tables for public reporting. In a separate plot-only test, the plotting expressions in the Volcano script rebuilt the PNG byte for byte from the frozen DESeq2 table and reproduced the single-page PDF pixels at 144 DPI. The archived PDF retains its original export metadata. Running the combined Volcano/background script still requires the historical KEGG inputs described below.

### Historical enrichment with authorized inputs

1. Use the same isolated R 4.3.3 and Bioconductor 3.18 library as in the public route. Verify the prerequisites from the project root:

   ```sh
   Rscript --vanilla -e '
     stopifnot(getRversion() == "4.3.3", capabilities("cairo"))
     pkg <- read.delim("reproducibility/r-package-versions.tsv")
     found <- vapply(pkg$package, function(p) as.character(packageVersion(p)), character(1))
     print(cbind(pkg, found))
     stopifnot(all(found == pkg$version))
   '
   ```

2. Prepare a local annotation directory. Extract `org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite` and `GO.db/inst/extdata/GO.sqlite` from the official [org.Hs.eg.db 3.18.0](https://bioconductor.uib.no/packages/3.18/data/annotation/html/org.Hs.eg.db.html) and [GO.db 3.18.0](https://bioconductor.uib.no/packages/3.18/data/annotation/html/GO.db.html) source archives. The extracted SQLite files passed integrity and SHA-256 checks. Obtain authorized copies of `conv_ncbi-geneid_hsa`, `link_pathway_hsa`, `list_pathway_hsa`, and `info_pathway` from the historical snapshot. Verify all six files:

   ```sh
   project_dir=$(pwd)
   annotation_dir=/absolute/path/to/annotation-snapshots
   (cd "$annotation_dir" && sha256sum -c "$project_dir/reproducibility/annotation-sha256.txt")
   ```

   Historical KEGG redistribution remains unverified. Use the recorded snapshots for exact reproduction. Current KEGG API responses are outside that scope. If the four authorized inputs are unavailable, record the combined Volcano/background stage and historical enrichment clean-clone test as unverified.

3. Once all six annotation checks pass, run the three stages in order from the project root in the same shell. Use a fresh run directory because the scripts protect their default output directories from overwrite and stages two and three read the default paths from the preceding stages.

   ```sh
   set -e
   run_dir=$(mktemp -d)
   mkdir -p "$run_dir/scripts" "$run_dir/outputs/logs"
   cp scripts/airway_deseq2.R scripts/airway_volcano_deg.R scripts/airway_enrichment.R "$run_dir/scripts/"
   cd "$run_dir"
   Rscript --vanilla scripts/airway_deseq2.R > outputs/logs/deseq2_airway.log 2>&1
   Rscript --vanilla scripts/airway_volcano_deg.R "$annotation_dir" > outputs/logs/volcano_deg.log 2>&1
   Rscript --vanilla scripts/airway_enrichment.R "$annotation_dir" > outputs/logs/enrichment_airway.log 2>&1
   ```

   Compare the new summaries with the formal results, including the 4,081 DEG and the separate GO and KEGG counts. End-to-end historical reproduction from a clean clone has not been completed for this release candidate.

## Limitations

- The four donor pairs support an estimate of the average response in this in-vitro experiment at one dose and time point. Generalization to patients or donor-specific responses is limited.
- Library-preparation batch and sequencing lane were unavailable in the audited metadata. The meaning of the differing GEO ERCC flags remains to be confirmed.
- Statistical significance and biological relevance require separate interpretation. The model uses unshrunken effect estimates, and the enrichment results reflect the selected DEG, detectable and annotated genes, and the recorded database snapshots.
- KEGG covered about 47% of the upregulated and 41% of the downregulated DEG. GO used direct annotations from the recorded snapshot. Overlapping gene sets and annotation coverage limit pathway interpretation. Enrichment provides evidence of over-representation and does not directly measure pathway activity.
