# Figure 2: power at 0.05 of MITScan (L = 20 permutations), the Wald test and the likelihood ratio test (LRT),
# for one (N, gamma0, beta2) setting.
# Design and seeds as in nb_vs_zinb_sim.R (Supplementary Figures S1-S2), so the MITScan power matches S2:
# OTU t is associated with gene t, log(mu_ti) = x_i + beta2 * w_ti, logit(pi_i) = gamma0 + 0.2 z_i, phi = 5;
# 500 signal pairs and 1,000 genes. MITScan's genomic control uses all 1,000 genes with 20 permutations,
# lambda = max(1, mean of the permuted statistics).
# Wald and LRT: zeroinfl() fit of y ~ x + w | z for each signal pair.
#
# Usage:  Rscript fig2_power_sim.R N gamma0 beta2 [no_cores] [n_gene] [n_otu] [L]
suppressMessages({library(pscl); library(parallel)})
args     <- commandArgs(trailingOnly = TRUE)
N        <- as.integer(args[1])
gamma0   <- as.numeric(args[2])
beta2    <- as.numeric(args[3])
no_cores <- if (length(args) >= 4) as.integer(args[4]) else 4
n_gene   <- if (length(args) >= 5) as.integer(args[5]) else 1000
n_otu    <- if (length(args) >= 6) as.integer(args[6]) else 500
L        <- if (length(args) >= 7) as.integer(args[7]) else 20
phi <- 5; alpha <- 0.05

seed_data <- as.integer(2026 + 7 * N + 1000 * (gamma0 + 2) + 1e6 * beta2)
set.seed(seed_data)
x <- rnorm(N, 1, 1); z <- rnorm(N)
w_mat <- matrix(rnorm(n_gene * N, 2, 1), nrow = n_gene)
mu_mat   <- exp(rep(x, each = n_otu) + beta2 * w_mat[seq_len(n_otu), , drop = FALSE])
zero_mat <- matrix(rbinom(n_otu * N, 1, rep(plogis(gamma0 + 0.2 * z), each = n_otu)), nrow = n_otu)
y_mat    <- ifelse(zero_mat == 1, 0L, matrix(rnbinom(n_otu * N, size = phi, mu = mu_mat), nrow = n_otu))

X <- model.matrix(~., data.frame(x)); Z <- model.matrix(~., data.frame(z))
A <- scale(t(w_mat), center = TRUE, scale = FALSE)
set.seed(seed_data + L)
Ap <- do.call(cbind, replicate(L, A[sample(nrow(A)), ], simplify = FALSE))

score_stats <- function(M, Sb, Db, i6fun, i1) {
  S <- colSums(Sb * M); i2 <- colSums(Db * M * M); i6 <- i6fun(M)
  I <- i2 - colSums(i6 * (i1 %*% i6)); ifelse(I > 0, S^2 / I, NA)
}
one_otu <- function(t) {
  Y <- y_mat[t, ]; w <- w_mat[t, ]
  p_mitscan <- tryCatch({                              # score formulas of MITScan's scorep.zinb()
    fit <- zeroinfl(Y ~ 0 + X | 0 + Z, dist = "negbin", link = "logit")
    xp <- ncol(X); zp <- ncol(Z)
    mui <- as.numeric(exp(X %*% coef(fit)[1:xp])); lambdai <- as.numeric(exp(Z %*% coef(fit)[(xp+1):(xp+zp)]))
    th <- fit$theta; t1 <- th / (th + mui); t2 <- t1^th
    Sb <- (Y == 0) * (-mui * t1 * t2 / (lambdai + t2)) + (Y > 0) * (Y - mui) * t1
    Db <- ifelse(Y == 0, -((mui - 1) * lambdai * t1^2 * t2 - t1^2 * t2^2) * mui / (lambdai + t2)^2,
                 th * (th + Y) * mui / (th + mui)^2)
    Dg <- ifelse(Y == 0, -t1 * t2 * mui * lambdai / (lambdai + t2)^2, 0)
    Dt <- ifelse(Y == 0, -(lambdai * t1 * t2 * log(1/t1) - mui/th * t1 * t2 *
                 (lambdai * (th + 1)/(th + mui) + t1 * t2/th)) * mui / (lambdai + t2)^2,
                 -(Y - mui) * mui / (th + mui)^2)
    Db[is.na(Db)] <- 0; Dg[is.na(Dg)] <- 0; Dt[is.na(Dt)] <- 0
    i1 <- -solve(fit$optim$hessian)
    i6fun <- function(M) rbind(crossprod(X, Db * M), crossprod(Z, Dg * M), colSums(th * Dt * M))
    m1 <- score_stats(A[, t, drop = FALSE], Sb, Db, i6fun, i1)
    m2 <- score_stats(Ap, Sb, Db, i6fun, i1); m2 <- m2[!is.na(m2)]
    pchisq(m1 / max(mean(m2), 1), 1, lower.tail = FALSE)
  }, error = function(e) NA)
  wl <- tryCatch({
    f0 <- zeroinfl(Y ~ x | z, dist = "negbin", link = "logit")
    f1 <- suppressWarnings(zeroinfl(Y ~ x + w | z, dist = "negbin", link = "logit"))
    se <- sqrt(vcov(f1)["count_w", "count_w"])
    c(if (is.finite(se) && se > 0) 2 * pnorm(-abs(coef(f1)["count_w"] / se)) else NA,
      pchisq(max(2 * (f1$loglik - f0$loglik), 0), 1, lower.tail = FALSE))
  }, error = function(e) c(NA, NA))
  c(p_mitscan, wl)
}
p <- do.call(rbind, mclapply(seq_len(n_otu), one_otu, mc.cores = no_cores))
out <- data.frame(N = N, gamma0 = gamma0, beta2 = beta2, method = c("MITScan", "Wald", "LRT"),
                  n_gene = n_gene, n_otu = n_otu, L = L, n_ok = colSums(!is.na(p)),
                  power = colMeans(p < alpha, na.rm = TRUE))
print(out, row.names = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(out, sprintf("results/fig2_N%d_g%s_b%s.csv", N, gamma0, beta2), row.names = FALSE)
