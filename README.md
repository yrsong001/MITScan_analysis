# MITScan analysis code

Code to reproduce the inflammatory bowel disease analyses in

> Hao Y\*, Song Y\*, Kafri T, Zou F. *MITScan*: Score-Based Genome-Wide Association Analysis of the Microbiome and Host Transcriptome. *GENETICS* (in press). [Link to be added on publication.]
>
> \*Co-first authors.

The method is implemented in the R package [MITScan](https://github.com/yrsong001/MITScan).
All results are regenerated from the public data of the Inflammatory Bowel Disease Multi'omics Database (IBDMDB, <https://ibdmdb.org/results>); no data or results are stored here.

## Requirements

R (≥ 4.6) and the packages below (versions used for the paper in parentheses).

```r
install.packages(c("data.table", "dplyr", "ggplot2", "ggpubr", "patchwork", "reshape2", "writexl", "pscl", "MASS", "remotes", "BiocManager"))
BiocManager::install(c("edgeR", "DESeq2", "clusterProfiler", "org.Hs.eg.db"))
remotes::install_github("yrsong001/MITScan@v1.0.0")
```

R 4.6.1, MITScan 1.0.0, pscl 1.5.9, edgeR 4.10.3, DESeq2 1.52.0, clusterProfiler 4.20.0, org.Hs.eg.db 3.23.1 (Bioconductor 3.23).
Each script writes its `sessionInfo()` next to its output.

## Steps

Run from the repository root.

| Step | Command | Output | Paper item |
|---|---|---|---|
| 0 | `sh 00_download.sh` | `data/raw/` (checked by md5) | |
| 1 | `Rscript 01_preprocess.R` | `data/processed/` | sample and gene numbers |
| 2 | `Rscript 02_scan.R [cores]` | `results/IBD_{Rectum,Ileum}_scores.csv.gz`, `results/IBD_*_significant.csv`, `results/Supplementary_Table_S1.xlsx` | pair counts, Tables 1–2, Supplementary Table S1 |
| 3 | `Rscript 03_kegg.R` | `results/KEGG_*.csv` | KEGG enrichment |
| 4 | `Rscript 04_gene_positions.R` | `data/processed/gene_pos_gencode_v19_hg19.csv` | input to step 7 |
| 5 | `Rscript 05_figure3.R` | `figures/Figure3_micro_rectum.pdf` | Figure 3 |
| 6 | `Rscript 06_supp_fig_S3_fit_check.R` | `figures/Supplementary_Figure_S3.pdf` | Supplementary Figure S3 |
| 7 | `Rscript 07_supp_fig_S4_genome.R` | `figures/Supplementary_Figure_S4.pdf` | Supplementary Figure S4 |
| S1 | `sh simulations/run_fig12.sh [cores]` | `figures/Figure1_type1_time.pdf`, `figures/Figure2_power.pdf` | Figures 1–2 |
| S2 | `sh simulations/run_nb_vs_zinb.sh [cores]` | `figures/nb_compare_{type1,power}.pdf` | Supplementary Figures S1–S2 |

Step 2 takes under 75 seconds per tissue on 64 cores. The permutations are seeded, so the results do not depend on the number of cores.

## Data processing (step 1)

- Files: biopsy 16S OTU counts (`products/HMP2/16S/2018-01-07/taxonomic_profiles.tsv.gz`), host RNA-seq counts (`products/HMP2/HTX/host_tx_counts.tsv.gz`) and metadata (`metadata/hmp2_metadata_2018-08-20.csv`).
- Samples: 16S libraries with more than 1,000 reads and RNA-seq libraries with more than 10<sup>7</sup> reads; 16S and RNA-seq samples paired by participant, biopsy site and week; the earliest week per participant (64 participants per tissue). A duplicate rectal RNA-seq sample (MSM5LWKD) is dropped. Participant C3031 has no age at consent in the metadata; the published analysis used 18.
- Features: OTUs with counts above 5 in more than 3 samples; genes with counts above 10 in more than 3 samples. Twenty-four pre-2020 gene symbols are updated to current HGNC symbols (for example, MARCH1 to MARCHF1 and SEP15 to SELENOF).
- Normalization: OTUs by TMMwsp (edgeR), counts per 10,000; genes by DESeq2 size factors, log(count + 1).

## Association scan (step 2)

`MITScan_ZINB()` with age at consent, sex and diagnosis as count-component covariates, 20 permutations and `r0 = 0.95`; `MITScan_pvalue()` for genomic control and Benjamini–Hochberg adjustment over all tested pairs. OTUs with no zeros, or with zeros in 80% or more of samples, are not analyzed.

## Simulations (steps S1–S2)

- Figure 1: 100 OTUs and 100,000 null genes per setting. MITScan is run with 0, 5, 10 and 20 permutations. Wald and likelihood ratio tests are fitted on the first 1,000 genes of every OTU (100,000 pairs per setting), and their time is scaled to 100,000 genes. Times are single-core minutes.
- Figure 2: 500 signal pairs and 1,000 genes per setting; MITScan uses 20 permutations.
- Step S1 takes about 7 hours on 6 cores, step S2 about 1–2 hours on 4 cores.

## License

GPL-3
