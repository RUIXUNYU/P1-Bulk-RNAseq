# GO and KEGG background rules

1. Start with genes from the paired DESeq2 contrast that have finite adjusted P values.
   These genes were eligible for the same DEG rule used for the foreground. Keep both
   significant and nonsignificant genes in this candidate universe.
2. Keep the original Ensembl ID in all outputs. For lookup, remove only a terminal
   numeric version suffix and check for ID collisions. Map human Ensembl genes to
   NCBI Gene IDs using org.Hs.eg.db 3.18.0. Exclude unmapped IDs, Ensembl genes
   with several targets, and shared targets among the remaining eligible IDs.
3. For GO, require at least one direct annotation in the chosen ontology
   (BP, MF, or CC). This audit includes all evidence codes in the snapshot.
4. For KEGG, require an unambiguous conversion to a human KEGG gene (hsa)
   with at least one human pathway link. Exclude shared or multiple KEGG targets.
5. Intersect each directional foreground with its database-specific background.
   Reconcile the background with the exact gene-to-term mapping used by the
   enrichment method, then report losses, tested term counts, and term-level BH.

These are mapping and annotation eligibility checks. No enrichment was run.
The OrgDb Ensembl lookup is a later annotation snapshot than the aligner annotation
used for airway. Unmapped and ambiguous genes remain in the DE results.
See the run log for source dates and checksums.

## Reproduction inputs

Run `Rscript --vanilla scripts/airway_volcano_deg.R RESOURCE_DIR` from the project root.
To preserve existing results, append two new output directories when rerunning.

- `org.Hs.eg.sqlite`: extract `org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite`
  from https://bioconductor.uib.no/packages/3.18/data/annotation/src/contrib/org.Hs.eg.db_3.18.0.tar.gz
- `conv_ncbi-geneid_hsa`: https://rest.kegg.jp/conv/ncbi-geneid/hsa
- `link_pathway_hsa`: https://rest.kegg.jp/link/pathway/hsa
- `info_pathway`: https://rest.kegg.jp/info/pathway
