# Supplementary Figure S3: fit of the ZINB, NB and Poisson null models to the OTU counts (same null model as the
# scan: Y = round(normalized count), log(mu) ~ age + sex + diagnosis, logit(pi) ~ 1, OTUs with 0 < zero fraction < 0.8).
# Per OTU: observed vs model-implied variance and proportion of zeros; pooled randomized quantile residuals.
# Usage: Rscript 06_supp_fig_S3_fit_check.R   (after 01_preprocess.R)
suppressMessages({library(pscl); library(MASS); library(ggplot2); library(patchwork); library(data.table)})

fit_otu = function(y, X) {
  m = list(); v = list(); p0 = list(); cdf = list()
  z = tryCatch(zeroinfl(y ~ 0 + X | 1, dist="negbin", link="logit"), error=function(e) NULL)
  if (!is.null(z)) {
    mu = predict(z, type="count"); pz = predict(z, type="zero"); th = z$theta
    m$ZINB = (1-pz)*mu; v$ZINB = (1-pz)*mu*(1 + mu*(pz + 1/th)); p0$ZINB = pz + (1-pz)*dnbinom(0, size=th, mu=mu)
    cdf$ZINB = local({mu = mu; th = th; function(k) ifelse(k < 0, 0, pz + (1-pz)*pnbinom(k, size=th, mu=mu))})
  }
  nb = tryCatch(suppressWarnings(glm.nb(y ~ 0 + X)), error=function(e) NULL)
  if (!is.null(nb)) {
    mu = fitted(nb); th = nb$theta
    m$NB = mu; v$NB = mu + mu^2/th; p0$NB = dnbinom(0, size=th, mu=mu)
    cdf$NB = local({mu = mu; th = th; function(k) pnbinom(k, size=th, mu=mu)})
  }
  po = glm(y ~ 0 + X, family=poisson); mu = fitted(po)
  m$Poisson = mu; v$Poisson = mu; p0$Poisson = dpois(0, mu); cdf$Poisson = function(k) ppois(k, mu)
  lapply(names(m), function(md) {
    u = runif(length(y), cdf[[md]](y - 1), cdf[[md]](y))           # randomized quantile residual
    list(sum = data.frame(model=md, mean_obs=mean(y), var_obs=var(y), zero_obs=mean(y == 0),
                          var_fit=mean(v[[md]]) + var(m[[md]]),     # marginal variance over samples
                          zero_fit=mean(p0[[md]])),
         rq = data.frame(model=md, r=qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))))
  })
}

all_sm = list(); all_qq = list()
for (tis in c("Rectum", "Ileum")) {
  Y = round(as.matrix(read.csv(sprintf("data/processed/micro_%s_norm.csv", tis), row.names=1)))
  X = model.matrix(~., read.csv(sprintf("data/processed/meta_%s.csv", tis))[, 6:8])
  pz = rowMeans(Y == 0); Y = Y[pz > 0 & pz < 0.8, ]
  set.seed(1)
  res = lapply(rownames(Y), function(o) lapply(fit_otu(Y[o, ], X), function(r) {r$sum$otu = o; r}))
  sm = do.call(rbind, lapply(res, function(r) do.call(rbind, lapply(r, `[[`, "sum"))))
  rq = do.call(rbind, lapply(res, function(r) do.call(rbind, lapply(r, `[[`, "rq"))))
  sm$model = factor(sm$model, c("ZINB", "NB", "Poisson")); rq$model = factor(rq$model, levels(sm$model))
  fwrite(sm, sprintf("results/fit_check_null_%s.csv", tis))

  # overall summaries printed for the report
  agg = do.call(rbind, lapply(split(sm, sm$model), function(d) data.frame(
    model=d$model[1], n_otu=nrow(d),
    median_var_ratio=median(d$var_fit/d$var_obs), within_2fold=mean(abs(log2(d$var_fit/d$var_obs)) < 1),
    median_zero_diff=median(d$zero_fit - d$zero_obs), within_0.05=mean(abs(d$zero_fit - d$zero_obs) < 0.05))))
  ks = sapply(split(rq$r, rq$model), function(r) c(sd=sd(r, na.rm=TRUE), tail_2.5=mean(abs(r) > qnorm(0.975), na.rm=TRUE)))
  cat(sprintf("\n== %s: %d OTUs, %d samples\n", tis, nrow(Y), ncol(Y))); print(agg, row.names=FALSE, digits=3)
  cat("pooled quantile residuals (N(0,1): sd 1, |r|>1.96 in 5%)\n"); print(round(ks, 3))

  all_sm[[tis]] = cbind(tissue=tis, sm); all_qq[[tis]] = cbind(tissue=tis, do.call(rbind, lapply(split(rq, rq$model), function(d)
    data.frame(model=d$model[1], theo=qnorm(ppoints(500)), samp=quantile(d$r, ppoints(500), na.rm=TRUE)))))
}

# One figure, rows = tissue, columns = A variance, B zeros, C residual QQ. ZINB drawn last (on top).
lv = c("Poisson", "NB", "ZINB"); cols = c(ZINB="#D62728", NB="#2CA02C", Poisson="#1F77B4")
prep = function(d) {d$tissue = factor(d$tissue, c("Rectum", "Ileum")); d$model = factor(d$model, lv); d[order(d$model), ]}
sm = prep(do.call(rbind, all_sm)); qq = prep(do.call(rbind, all_qq))
th = theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(), strip.background=element_blank(),
  strip.text=element_text(size=11, face="bold"), legend.position="bottom", legend.title=element_blank())
noy = theme(strip.text.y=element_blank())
pA = ggplot(sm, aes(var_obs, var_fit, color=model)) + geom_abline(lty=2, color="grey40") + geom_point(size=1, alpha=0.7) +
  scale_x_log10(labels=scales::label_log()) + scale_y_log10(labels=scales::label_log()) + facet_grid(tissue ~ .) + th + noy + labs(x="Observed variance", y="Fitted variance")
pB = ggplot(sm, aes(zero_obs, zero_fit, color=model)) + geom_abline(lty=2, color="grey40") + geom_point(size=1, alpha=0.7) +
  coord_cartesian(xlim=c(0, 0.8), ylim=c(0, 0.8)) + facet_grid(tissue ~ .) + th + noy +
  labs(x="Observed proportion of zeros", y="Fitted proportion of zeros")
pC = ggplot(qq, aes(theo, samp, color=model)) + geom_abline(lty=2, color="grey40") + geom_point(size=1, alpha=0.7) +
  coord_cartesian(ylim=c(-4, 6)) + facet_grid(tissue ~ .) + th +
  labs(x="Standard normal quantile", y="Randomized quantile residual")
g = (pA | pB | pC) + plot_layout(guides="collect") + plot_annotation(tag_levels="a") &
  scale_color_manual(values=cols, breaks=c("ZINB", "NB", "Poisson"), guide=guide_legend(override.aes=list(size=3, alpha=1))) & theme(legend.position="bottom", plot.tag=element_text(size=14, face="bold"))   # lower-case panel letters (GENETICS)
dir.create("figures", showWarnings=FALSE)
for (ext in c("png", "pdf")) ggsave(paste0("figures/Supplementary_Figure_S3.", ext), g, width=11, height=7, dpi=300)
cat("written figures/Supplementary_Figure_S3.pdf\n")
