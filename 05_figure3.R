# Figure 3: scatter plots of four significant rectum OTU-gene pairs.
# x = log-normalized host gene expression, y = log(round(normalized OTU count) + 1); color = diagnosis, shape = sex.
# Usage: Rscript 05_figure3.R   (after 02_scan.R)
suppressMessages({library(ggplot2); library(ggpubr)})
micro = round(as.matrix(read.csv("data/processed/micro_Rectum_norm.csv", row.names=1))); micro = log(micro + 1)
tx = as.matrix(read.csv("data/processed/tx_Rectum_norm.csv", row.names=1))
cvrt = read.csv("data/processed/meta_Rectum.csv")[, 6:8]
cvrt$diagnosis = factor(cvrt$diagnosis, levels=c("nonIBD","CD","UC"), labels=c("non-IBD","CD","UC"))
panels = list(c("NOD2","Unc71175","Ruminococcaceae UCG 013"), c("IL10RB","Unc48286","Fusicatenibacter"),
              c("CCL5","Unc0163x","Lachnospiraceae, unclassified genus"), c("CXCL16","I97Lenta","Eggerthella"))
sig = read.csv("results/IBD_Rectum_significant.csv")
gs = lapply(panels, function(p) {
  stopifnot(any(sig$X == p[1] & sig$Y == p[2]))                    # pair is significant
  d = data.frame(x0 = tx[p[1], ], y0 = micro[p[2], ], c0 = cvrt$diagnosis, s0 = cvrt$sex)
  ggplot(d) + geom_point(aes(x=x0, y=y0, color=c0, shape=s0)) + labs(color="Diagnosis", shape="Sex") +
    xlab(p[1]) + ylab(p[3]) + theme_light() +
    theme(plot.margin=margin(18, 6, 6, 6)) })   # top margin keeps the panel letter clear of the axis title
g = ggarrange(plotlist=gs, ncol=2, nrow=2, common.legend=TRUE, legend="bottom",
              labels=c("a","b","c","d"), font.label=list(size=14, face="bold"))   # lower-case panel letters (GENETICS)
dir.create("figures", showWarnings=FALSE)
for (ext in c("png", "pdf")) ggsave(paste0("figures/Figure3_micro_rectum.", ext), g, width=8, height=7, dpi=300)
cat("written figures/Figure3_micro_rectum.pdf\n")
