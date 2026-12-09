# Supplementary Figure S4: genome-wide distribution of significant rectum OTU-gene pairs.
# x = host gene start (GENCODE v19, hg19), y = OTU ordered by taxonomy, color = BH-adjusted p-value;
# side panel = number of genes per OTU; bottom track = significant pairs per 5-Mb window.
# Usage: Rscript 07_supp_fig_S4_genome.R   (after 02_scan.R and 04_gene_positions.R)
suppressMessages({library(ggplot2); library(dplyr); library(patchwork)})
sig = read.csv("results/IBD_Rectum_significant.csv"); sig$tx = sig$X; sig$variable = sig$Y

# gene -> chromosome start position: GENCODE v19 (GRCh37/hg19), the annotation the IBDMDB gene names come from
pos = read.csv("data/processed/gene_pos_gencode_v19_hg19.csv")      # built from gencode.v19.annotation.gtf
pos = pos[pos$chr %in% c(1:22, "X", "Y") & pos$gene %in% sig$tx, ]
names(pos) = c("SYMBOL", "Chromosome", "start")
chr_levels = c(1:22, "X", "Y")
pos$chr = factor(pos$Chromosome, levels=chr_levels)
chr_len = pos %>% group_by(chr) %>% summarise(len=max(start)) %>% arrange(chr) %>%
  mutate(offset = cumsum(as.numeric(lag(len, default=0))), mid = offset + len/2)
pos = merge(pos, chr_len[, c("chr", "offset")], by="chr")
pos$x = pos$start + pos$offset

# OTU labels ordered by taxonomy
tax = strsplit(gsub("__", "", sig$taxonomy), "; ")
sig$family = sapply(tax, function(v) v[5]); sig$genus = sapply(tax, function(v) v[6])
sig$label = ifelse(sig$genus %in% c("uncultured", "", NA), paste0(sig$family, ", unclassified genus"), sig$genus)
sig$label = gsub("_", " ", sig$label)
otu = sig %>% distinct(variable, taxonomy, label) %>% arrange(taxonomy)
otu$label = make.unique(otu$label, sep=" #")
sig$otu = factor(otu$label[match(sig$variable, otu$variable)], levels=rev(otu$label))

d = merge(sig, pos[, c("SYMBOL", "x")], by.x="tx", by.y="SYMBOL")
cat(sprintf("pairs %d | mapped to a position %d | genes unmapped %d | OTUs %d\n",
            nrow(sig), nrow(d), length(setdiff(unique(sig$tx), pos$SYMBOL)), nlevels(sig$otu)))
d$tier = cut(d$padj, c(-Inf, 0.001, 0.01, 0.05), labels=c("< 0.001", "< 0.01", "< 0.05"))
d$tier = factor(d$tier, levels=c("< 0.05", "< 0.01", "< 0.001"))
d = d[order(-d$padj), ]                                     # most significant drawn last (on top)

bands = chr_len[seq(1, nrow(chr_len), 2), ]
xscale = scale_x_continuous(breaks=chr_len$mid, labels=chr_len$chr, expand=c(0.005, 0),
                            limits=c(0, max(chr_len$offset + chr_len$len)), guide=guide_axis(n.dodge=2))
g1 = ggplot(d) +
  geom_rect(data=bands, aes(xmin=offset, xmax=offset+len, ymin=-Inf, ymax=Inf), fill="#f0efec", inherit.aes=FALSE) +
  geom_point(aes(x=x, y=otu, color=tier), size=0.7, shape=16) +
  scale_color_manual(values=c("< 0.05"="#86b6ef", "< 0.01"="#2a78d6", "< 0.001"="#104281"), name="BH-adjusted p") +
  xscale + labs(x=NULL, y=NULL) +
  theme_classic(base_size=9) +
  theme(axis.text.y=element_text(size=4.2), axis.text.x=element_blank(), axis.ticks.x=element_blank(),
        axis.ticks.y=element_line(linewidth=0.2), legend.position="top",
        panel.grid.major.y=element_line(color="#ebeae6", linewidth=0.15)) +
  guides(color=guide_legend(override.aes=list(size=2.5)))

# side panel: number of associated host genes per OTU
cnt = d %>% group_by(otu) %>% summarise(n_gene=n_distinct(tx), .groups="drop")
cat("top hub OTUs:", paste0(head(cnt$otu[order(-cnt$n_gene)], 5), " (", head(sort(cnt$n_gene, TRUE), 5), ")", collapse=", "), "\n")
g2 = ggplot(cnt, aes(y=otu, x=n_gene)) +
  geom_col(fill="#2a78d6", width=0.7) +
  scale_x_continuous(expand=expansion(mult=c(0, 0.05))) +
  labs(x="No. of genes", y=NULL) +
  theme_classic(base_size=9) +
  theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(), axis.text.x=element_text(size=6.5),
        panel.grid.major.x=element_line(color="#ebeae6", linewidth=0.2))
# bottom track: significant pairs per 5-Mb window (windows restart at each chromosome)
win = 5e6
bt = merge(d[, c("tx", "x")], pos[, c("SYMBOL", "chr", "start", "offset")], by.x="tx", by.y="SYMBOL") %>%
  mutate(bin = floor(start / win)) %>% group_by(chr, bin, offset) %>% summarise(n=n(), .groups="drop") %>%
  mutate(xmin = offset + bin * win, xmax = offset + (bin + 1) * win)
cat("pairs per 5-Mb window: median", median(bt$n), "max", max(bt$n), "\n")
g3 = ggplot(bt) +
  geom_rect(data=bands, aes(xmin=offset, xmax=offset+len, ymin=-Inf, ymax=Inf), fill="#f0efec", inherit.aes=FALSE) +
  geom_rect(aes(xmin=xmin, xmax=xmax, ymin=0, ymax=n), fill="#2a78d6") +
  xscale + scale_y_continuous(expand=expansion(mult=c(0, 0.05))) +
  labs(x="Chromosome (host gene position)", y="Pairs per 5 Mb") +
  theme_classic(base_size=9) + theme(axis.text.x=element_text(size=6.5), axis.title.y=element_text(size=7))
g = (g1 + g2 + plot_layout(widths=c(6, 1))) / (g3 + plot_spacer() + plot_layout(widths=c(6, 1))) +
  plot_layout(heights=c(6, 1))
dir.create("figures", showWarnings=FALSE)
for (ext in c("png", "pdf")) ggsave(paste0("figures/Supplementary_Figure_S4.", ext), g, width=8.5, height=11, dpi=300)
cat("written figures/Supplementary_Figure_S4.pdf\n")
