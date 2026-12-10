# MITScan scan of all OTU-host gene pairs in the rectum and ileum (paper settings: zero-inflated negative
# binomial null model with covariates age at consent, sex and diagnosis in the count component;
# 20 permutations for genomic control; pairs with r >= 0.95 excluded).
# Input : data/processed/ (01_preprocess.R), data/raw/taxonomic_profiles.tsv (taxonomy)
# Output: results/IBD_{tissue}_scores.csv.gz  full score matrix (genes x OTUs, last row .GC = mean permuted statistic)
#         results/IBD_{tissue}_significant.csv  significant pairs (BH-adjusted p < 0.05)
#         results/Supplementary_Table_S1.xlsx   both tissues
# Usage : Rscript 02_scan.R [no_cores]     (under 75 seconds per tissue on 64 cores)
suppressMessages({library(MITScan); library(data.table); library(dplyr); library(writexl)})
args = commandArgs(trailingOnly=TRUE)
no_cores = if (length(args) >= 1) as.integer(args[1]) else max(1, parallel::detectCores() - 2)
dir.create("results", showWarnings=FALSE)
tax = fread("data/raw/taxonomic_profiles.tsv", header=TRUE, select=c("#OTU ID", "taxonomy"))
genus = function(taxonomy) {                               # last taxonomic level, e.g. "Escherichia Shigella"
  last = sapply(strsplit(taxonomy, "; "), function(v) v[length(v)])
  trimws(gsub("[_-]", " ", sub("^__", "", last)))
}

S1 = list()
for (tis in c("Rectum", "Ileum")) {
  micro = read.csv(sprintf("data/processed/micro_%s_norm.csv", tis), row.names=1, check.names=FALSE)
  tx    = read.csv(sprintf("data/processed/tx_%s_norm.csv", tis), row.names=1, check.names=FALSE)
  cvrt  = read.csv(sprintf("data/processed/meta_%s.csv", tis), check.names=FALSE)[, c("consent_age", "sex", "diagnosis")]
  t0 = Sys.time()
  res = MITScan_ZINB(Ymat=micro, X=cvrt, Z=NULL, A=tx, perm=20, no_cores=no_cores, seed=1, r0=0.95)
  # last row: genomic control (labelled ".GC" so it is not confused with the host gene GC)
  fwrite(data.table(gene=c(rownames(res)[-nrow(res)], ".GC"), res), sprintf("results/IBD_%s_scores.csv.gz", tis))

  # OTUs analyzed: zeros in more than 0% and less than 80% of samples (counts rounded as in MITScan_ZINB)
  p0 = rowMeans(round(as.matrix(micro)) == 0); keep = p0 > 0 & p0 < 0.8
  failed = names(which(keep & colSums(!is.na(res[-nrow(res), , drop=FALSE])) == 0))
  pv = MITScan_pvalue(res[, keep], padj_method="BH")
  sig = pv %>% filter(padj < 0.05) %>%
    mutate(score_gc = score / pmax(GC, 1), taxonomy = tax$taxonomy[match(Y, tax$`#OTU ID`)]) %>% arrange(desc(score_gc))
  fwrite(sig, sprintf("results/IBD_%s_significant.csv", tis))
  S1[[tis]] = data.frame(Gene=sig$X, OTU=sig$Y, Genus=genus(sig$taxonomy), Taxonomy=sig$taxonomy,
                         Score=sig$score_gc, `P value`=sig$pvalue, FDR=sig$padj, check.names=FALSE)

  # numbers quoted in the paper
  ng = table(sig$X)
  top = sig %>% count(Y, taxonomy, sort=TRUE) %>% head(3) %>% mutate(g=genus(taxonomy))
  cat(sprintf(paste0("\n== %s (%.1f min)\n%d samples, %d OTUs x %s genes = %s pairs\n",
                     "OTUs excluded: %d with >= 80%% zeros, %d with no zeros; null model failed for %d (%s)\n",
                     "pairs tested after the r >= 0.95 filter: %s | significant (BH < 0.05): %s | genes %d | OTUs %d\n",
                     "genes with a single OTU: %.0f%% | max OTUs per gene: %d | top OTUs: %s\n"),
      tis, as.numeric(Sys.time() - t0, units="mins"), ncol(micro), nrow(micro), format(nrow(tx), big.mark=","),
      format(nrow(micro) * nrow(tx), big.mark=","), sum(p0 >= 0.8), sum(p0 == 0), length(failed),
      paste(genus(tax$taxonomy[match(failed, tax$`#OTU ID`)]), collapse=", "),
      format(sum(!is.na(pv$pvalue)), big.mark=","), format(nrow(sig), big.mark=","), length(ng), n_distinct(sig$Y),
      100 * mean(ng == 1), max(ng), paste(sprintf("%s (%d)", top$g, top$n), collapse=", ")))
}
write_xlsx(S1, "results/Supplementary_Table_S1.xlsx")
writeLines(capture.output(sessionInfo()), "results/sessionInfo_02_scan.txt")
