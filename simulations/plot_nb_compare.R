# Figures for the ZINB (MITScan) vs NB score-test comparison, laid out like paper Figs 1-2.
# Color = model (MITScan blue, NB orange); solid line/filled point = with genomic control,
# dashed line/open point = without. Columns = zero-inflation probability; x = sample size.
# Usage: Rscript plot_nb_compare.R <nbcmp_all.csv> <output prefix>
suppressMessages({library(ggplot2); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
d <- read.csv(args[1]); out <- args[2]

d <- d %>% mutate(
  model  = factor(ifelse(test == "zinb", "MITScan (ZINB)", "NB"), levels = c("MITScan (ZINB)", "NB")),
  gc     = factor(ifelse(adj == "gc", "With genomic control", "Without genomic control"),
                  levels = c("Without genomic control", "With genomic control")),
  zip    = factor(sprintf("%d%% zero-inflation", round(100 * plogis(gamma0))),
                  levels = sprintf("%d%% zero-inflation", round(100 * plogis(sort(unique(gamma0)))))),
  Nf     = factor(N), series = interaction(model, gc, sep = ", "))

cols <- c("MITScan (ZINB)" = "#2a78d6", "NB" = "#eb6834")
base <- list(
  scale_color_manual(values = cols, name = NULL),
  scale_linetype_manual(values = c("Without genomic control" = "dashed", "With genomic control" = "solid"), name = NULL),
  scale_shape_manual(values = c("Without genomic control" = 1, "With genomic control" = 16), name = NULL),
  labs(x = "Sample size"),
  theme_bw(base_size = 9),
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "#ebeae6", linewidth = 0.3),
        strip.background = element_rect(fill = "#f0efec", color = NA), legend.position = "top",
        legend.key.width = unit(1.6, "lines")))

# Type I error: averaged over the beta2 runs (null pairs are the same design in every run)
t1 <- d %>% group_by(model, gc, zip, Nf, series) %>% summarise(type1 = mean(type1), .groups = "drop")
g1 <- ggplot(t1, aes(Nf, type1, color = model, linetype = gc, shape = gc, group = series)) +
  geom_hline(yintercept = 0.05, color = "#8a8a85", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.8, stroke = 0.7) +
  facet_grid(. ~ zip) + base + labs(y = "Empirical type I error (alpha = 0.05)")
for (ext in c("png", "pdf")) ggsave(paste0(out, "_type1.", ext), g1, width = 8, height = 3.4, dpi = 300)

# Power: rows = effect size, columns = zero-inflation
pw <- d %>% mutate(beta = factor(sprintf("beta[2] == %s", beta2), levels = sprintf("beta[2] == %s", sort(unique(beta2)))))
g2 <- ggplot(pw, aes(Nf, power, color = model, linetype = gc, shape = gc, group = series)) +
  geom_hline(yintercept = 0.05, color = "#8a8a85", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.6, stroke = 0.7) +
  facet_grid(beta ~ zip, labeller = labeller(beta = label_parsed)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + base + labs(y = "Empirical power (alpha = 0.05)")
for (ext in c("png", "pdf")) ggsave(paste0(out, "_power.", ext), g2, width = 8, height = 7.5, dpi = 300)
cat("written", paste0(out, c("_type1.png", "_power.png")), "\n")
