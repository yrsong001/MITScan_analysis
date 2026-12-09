# KEGG enrichment of the genes in significant rectum pairs, with the tested genes as the background.
# clusterProfiler::enrichKEGG queries the live KEGG REST service (https://rest.kegg.jp), so results can
# change slightly with the KEGG release; the paper used clusterProfiler 4.20.0 / org.Hs.eg.db 3.23.1
# (Bioconductor 3.23), accessed September 2026.
# Output: results/KEGG_{tissue}.csv
# Usage : Rscript 03_kegg.R
suppressMessages({library(data.table); library(dplyr); library(clusterProfiler); library(org.Hs.eg.db)})
for (tis in c("Rectum", "Ileum")) {
  sig = fread(sprintf("results/IBD_%s_significant.csv", tis))
  tested = rownames(read.csv(sprintf("data/processed/tx_%s_norm.csv", tis), row.names=1, check.names=FALSE))
  map = suppressWarnings(bitr(tested, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db))
  hits = unique(map$ENTREZID[map$SYMBOL %in% sig$X]); uni = unique(map$ENTREZID)
  ek = enrichKEGG(gene=hits, universe=uni, organism="hsa", keyType="ncbi-geneid",
                  pAdjustMethod="BH", pvalueCutoff=1, qvalueCutoff=1)
  res = as.data.frame(setReadable(ek, OrgDb=org.Hs.eg.db, keyType="ENTREZID")@result) %>% arrange(p.adjust)
  fwrite(res, sprintf("results/KEGG_%s.csv", tis))
  cat(sprintf("\n== %s: %d genes (%d with Entrez IDs), background %d Entrez IDs; %d pathways with BH < 0.05\n",
              tis, n_distinct(sig$X), length(hits), length(uni), sum(res$p.adjust < 0.05)))
  print(head(res[res$p.adjust < 0.05, c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust")], 15), row.names=FALSE)
}
writeLines(c(paste("KEGG accessed:", format(Sys.time(), "%Y-%m-%d")), capture.output(sessionInfo())), "results/sessionInfo_03_kegg.txt")
