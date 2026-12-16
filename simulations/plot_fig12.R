# Figures 1-2 of the paper from fig1_all.csv and fig2_all.csv (run_fig12.sh), in the style of the original figures.
# Figure 1: (a) type I error at 0.05 and (b) single-core computing time by sample size, one row per zero-inflation
#           parameter gamma0; MITScan with L = 0, 5, 10, 20 permutations, Wald and LRT.
# Figure 2: power at 0.05 by sample size, gamma0 (columns) and effect size beta2 (rows); MITScan with L = 20.
# Usage: Rscript plot_fig12.R <results dir> <output dir>
suppressMessages({library(ggplot2); library(dplyr); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE); res <- args[1]; out <- args[2]

lv  <- c("MITScan, L = 0", "MITScan, L = 5", "MITScan, L = 10", "MITScan, L = 20", "Wald", "LRT")
pts <- geom_point(position = position_dodge(width = 0.3), alpha = 0.7)

d1 <- read.csv(file.path(res, "fig1_all.csv")) %>%
  mutate(Test = factor(ifelse(method == "MITScan", sprintf("MITScan, L = %d", L), method), levels = lv),
         Nf = factor(N))
row1 <- facet_wrap(~ gamma0, ncol = 1, labeller = label_bquote(gamma[0] == .(gamma0)))
ga <- ggplot(d1, aes(Nf, type1, color = Test)) + pts + row1 + theme_bw() +
  labs(x = "Sample Size", y = "Type I Error")
gb <- ggplot(d1, aes(Nf, time_min, color = Test)) + pts + row1 + scale_y_log10(labels = function(v) format(v, scientific = TRUE)) + theme_bw() +
  labs(x = "Sample Size", y = "Time (min)")
g1 <- (ga | gb) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold"))
ggsave(file.path(out, "Figure1_type1_time.pdf"), g1, width = 8, height = 10)
ggsave(file.path(out, "Figure1_type1_time.png"), g1, width = 8, height = 10, dpi = 300)

d2 <- read.csv(file.path(res, "fig2_all.csv")) %>%
  mutate(Test = factor(method, levels = c("MITScan", "Wald", "LRT")), Nf = factor(N))
g2 <- ggplot(d2, aes(Nf, power, color = Test)) + pts +
  facet_grid(beta2 ~ gamma0, labeller = label_bquote(rows = beta[2] == .(beta2), cols = gamma[0] == .(gamma0))) +
  theme_bw() + labs(x = "Sample Size", y = "Power")
ggsave(file.path(out, "Figure2_power.pdf"), g2, width = 8, height = 7)
ggsave(file.path(out, "Figure2_power.png"), g2, width = 8, height = 7, dpi = 300)
cat("written Figure1_type1_time and Figure2_power (pdf, png) in", out, "\n")
