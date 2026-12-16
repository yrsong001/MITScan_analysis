# Paired biopsy 16S and host RNA-seq data for the rectum and ileum (IBDMDB / HMP2).
# Input : data/raw/{taxonomic_profiles.tsv, host_tx_counts.tsv, hmp2_metadata_2018-08-20.csv}
# Output: data/processed/meta_{tissue}.csv, micro_{tissue}_norm.csv (OTU x sample), tx_{tissue}_norm.csv (gene x sample)
# Usage : Rscript 01_preprocess.R
suppressMessages({library(data.table); library(dplyr); library(edgeR); library(DESeq2)})
raw = "data/raw"; out = "data/processed"; dir.create(out, recursive=TRUE, showWarnings=FALSE)

## 16S OTU counts (last column = taxonomy) and host RNA-seq counts; library-size QC
micro = as.data.frame(fread(file.path(raw, "taxonomic_profiles.tsv"), header=TRUE))
stopifnot(names(micro)[1] == "#OTU ID", names(micro)[ncol(micro)] == "taxonomy")
s16 = names(micro)[2:(ncol(micro) - 1)]
micro = micro[, c("#OTU ID", s16[colSums(micro[, s16]) > 1000])]            # > 1,000 reads
tx = as.data.frame(fread(file.path(raw, "host_tx_counts.tsv"), header=TRUE))
stx = names(tx)[-1]
tx = tx[, c("Transcript", stx[colSums(tx[, stx]) > 1e7])]                   # > 10^7 reads

## Pair the two assays by participant, biopsy site, week and inflammation status
meta = fread(file.path(raw, "hmp2_metadata_2018-08-20.csv"))
vars = c("External ID", "Participant ID", "biopsy_location", "week_num", "is_inflamed", "consent_age", "sex", "diagnosis")
m16 = meta %>% filter(`External ID` %in% names(micro) & data_type == "biopsy_16S") %>% select(all_of(vars))
mtx = meta %>% filter(`External ID` %in% names(tx) & data_type == "host_transcriptomics") %>% select(all_of(vars))
pairs = inner_join(m16, mtx, by=vars[-1])     # External ID.x = 16S sample, External ID.y = RNA-seq sample
# Earliest week per participant; rectum restricted to inflamed biopsies (all but one paired rectal biopsy).
# Participant M2008 has two rectal RNA-seq samples in the same week; MSM5LWKD is dropped.
meta_tis = list(
  Rectum = pairs %>% filter(biopsy_location == "Rectum" & is_inflamed == "Yes" & `External ID.y` != "MSM5LWKD") %>%
    arrange(`Participant ID`, week_num) %>% filter(!duplicated(`Participant ID`)),
  Ileum  = pairs %>% filter(biopsy_location == "Ileum") %>%
    arrange(`Participant ID`, week_num) %>% filter(!duplicated(`Participant ID`)))
meta_tis = lapply(meta_tis, function(m) select(m, `External ID.x`, all_of(vars[-1]), `External ID.y`))
# Participant C3031 (rectum) has no age at consent in the public metadata; the published analysis used 18.
meta_tis$Rectum$consent_age[meta_tis$Rectum$`Participant ID` == "C3031"] = 18
stopifnot(!anyNA(do.call(rbind, meta_tis)[, c("consent_age", "sex", "diagnosis")]))

## Gene symbols: the counts file uses pre-2020 HGNC symbols, which spreadsheet software turns into dates.
## They are updated to the current symbols (SEP15 is SELENOF, not a septin).
rename = c(DEC1="DELEC1", MARC1="MTARC1", MARC2="MTARC2", SEP15="SELENOF",
           setNames(paste0("MARCHF", 1:9), paste0("MARCH", 1:9)),
           setNames(paste0("SEPTIN", c(1:11)), paste0("SEPT", c(1:11))))

for (tis in names(meta_tis)) {
  m = meta_tis[[tis]]
  mi = micro[, as.character(m$`External ID.x`)]; rownames(mi) = micro$`#OTU ID`
  mi = mi[rowSums(mi > 5) > 3, ]                     # OTUs with counts > 5 in more than 3 samples
  ct = tx[, m$`External ID.y`]; rownames(ct) = tx$Transcript
  ct = ct[rowSums(ct > 10) > 3, ]                    # genes with counts > 10 in more than 3 samples
  hit = rownames(ct) %in% names(rename); rownames(ct)[hit] = rename[rownames(ct)[hit]]
  # OTUs: TMMwsp normalization (edgeR), counts per 10,000. Genes: DESeq2 size factors, log(count + 1).
  cpm1 = cpm(calcNormFactors(DGEList(mi), method="TMMwsp"), log=FALSE) / 100
  dds = estimateSizeFactors(DESeqDataSetFromMatrix(as.matrix(ct), data.frame(row.names=colnames(ct), i=rep(1, ncol(ct))), design=~1))
  ln = log(counts(dds, normalized=TRUE) + 1)
  fwrite(m, file.path(out, sprintf("meta_%s.csv", tis)))
  write.csv(cpm1, file.path(out, sprintf("micro_%s_norm.csv", tis)))
  write.csv(ln, file.path(out, sprintf("tx_%s_norm.csv", tis)))
  cat(sprintf("%s: %d samples | %d OTUs | %d genes | %s OTU-gene pairs\n", tis, nrow(m), nrow(cpm1), nrow(ln),
              format(nrow(cpm1) * nrow(ln), big.mark=",")))
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_01_preprocess.txt"))
