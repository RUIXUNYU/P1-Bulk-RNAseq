# Airway GO and KEGG over-representation analysis

- Foregrounds: dex-up and dex-down DEG at DESeq2 BH-adjusted P < 0.05, restricted to
  the corresponding audited background. No fold-change cutoff.
- Backgrounds and Ensembl-to-NCBI/KEGG mappings: the audited volcano/DEG TSVs.
- GO membership: direct human BP, MF, and CC annotations, all snapshot evidence codes.
  No additional propagation to parent terms was applied.
- KEGG membership: human hsa pathway links from the same input used for the background audit.
- Test: one-sided hypergeometric upper tail. Only terms with 10–500 unique genes
  in their audited background were tested. Apply BH separately within each of eight
  database-by-direction families, including zero-overlap tests with P = 1.
- Report: all tested terms. A blank geneID means Count = 0. Nonblank geneID values
  are slash-separated original Ensembl IDs. Plots show up to 12 terms at BH P < 0.05.

## Annotation snapshots

- GO: org.Hs.eg.db 3.18.0 for membership and GO.db 3.18.0 for names. GO source date: 2023-07-27.
- KEGG REST human links and pathway names. See the run log for update date and checksums.
- Local copies of KEGG inputs are under the ignored full-results directory.
- Resource directory needs org.Hs.eg.sqlite, GO.sqlite, link_pathway_hsa, list_pathway_hsa,
  and info_pathway. The first two files are available in the Bioconductor 3.18 source packages.
- GO: https://bioconductor.uib.no/packages/3.18/data/annotation/
- KEGG: https://rest.kegg.jp/link/pathway/hsa and https://rest.kegg.jp/list/pathway/hsa

These exploratory results are conditional on the DEG rule, mapping, and annotation snapshot.
Gene-set overlap and detectability can influence the number and interpretation of significant terms.
