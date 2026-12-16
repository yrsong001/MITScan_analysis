# Figure 1: type I error at 0.05 and computing time of MITScan (L = 0, 5, 10, 20 permutations), the Wald test
# and the likelihood ratio test (LRT) under the null, for one (N, gamma0) setting.
# Design (paper): 100 OTUs, y_ti ~ ZINB with log(mu_i) = x_i, logit(pi_i) = gamma0 + 0.2 z_i, phi = 5,
# x_i ~ N(1,1), z_i ~ N(0,1); 100,000 host genes w_gi ~ N(2,1) independent of y.
# MITScan: the package's score formulas, computed as matrix products over blocks of genes; genomic control
#   lambda = max(1, mean of the permuted statistics); L = 0 uses the chi-square p-value without it. L = 5 and
#   10 use the first 5 and 10 of the 20 permutations.
# Wald and LRT: zeroinfl() fit of y ~ x + w | z for each pair, on the first 1,000 genes for every OTU
#   (100,000 pairs per setting). Their computing time is measured on these pairs and scaled to 100,000 genes.
# All times are single-core minutes.
#
# Usage:  Rscript fig1_null_sim.R <N> <gamma0> [n_gene] [n_gene_wald]
suppressMessages(library(pscl))
args        <- commandArgs(trailingOnly = TRUE)
N           <- as.integer(args[1])
gamma0      <- as.numeric(args[2])
n_gene      <- if (length(args) >= 3) as.integer(args[3]) else 100000
n_gene_wald <- if (length(args) >= 4) as.integer(args[4]) else 1000
n_otu <- 100; phi <- 5; L_max <- 20; L_vec <- c(5, 10, 20); alpha <- 0.05; blk <- 10000
mins <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "mins"))

# 1. Simulated data
seed_data <- as.integer(2026 + 7 * N + 1000 * (gamma0 + 2))
set.seed(seed_data)
x <- rnorm(N, 1, 1); z <- rnorm(N, 0, 1)
zero_mat  <- matrix(rbinom(n_otu * N, 1, rep(plogis(gamma0 + 0.2 * z), each = n_otu)), n_otu)
count_mat <- matrix(rnbinom(n_otu * N, size = phi, mu = rep(exp(x), each = n_otu)), n_otu)
y_mat <- ifelse(zero_mat == 1, 0L, count_mat)
A <- matrix(rnorm(n_gene * N, 2, 1), nrow = N, byrow = TRUE)      # N x genes
W <- A[, seq_len(n_gene_wald), drop = FALSE]                        # uncentred genes for Wald/LRT
cols <- split(seq_len(n_gene), ceiling(seq_len(n_gene) / blk))
for (j in cols) A[, j] <- A[, j] - rep(colMeans(A[, j, drop = FALSE]), each = N)
X <- model.matrix(~., data.frame(x)); Z <- model.matrix(~., data.frame(z))
set.seed(seed_data + L_max)
perm <- replicate(L_max, sample(1:N, replace = FALSE), simplify = FALSE)

# 2. MITScan: null model per OTU, then score statistics for the observed and permuted genes
t0 <- Sys.time()
fit_otu <- function(Y) tryCatch({
  fit <- zeroinfl(Y ~ 0 + X | 0 + Z, dist = "negbin", link = "logit")
  xp <- ncol(X); zp <- ncol(Z)
  mui <- as.numeric(exp(X %*% coef(fit)[1:xp])); lambdai <- as.numeric(exp(Z %*% coef(fit)[(xp + 1):(xp + zp)]))
  th <- fit$theta; t1 <- th / (th + mui); t2 <- t1^th
  Sb <- (Y == 0) * (-mui * t1 * t2 / (lambdai + t2)) + (Y > 0) * (Y - mui) * t1
  Db <- ifelse(Y == 0, -((mui - 1) * lambdai * t1^2 * t2 - t1^2 * t2^2) * mui / (lambdai + t2)^2,
               th * (th + Y) * mui / (th + mui)^2)
  Dg <- ifelse(Y == 0, -t1 * t2 * mui * lambdai / (lambdai + t2)^2, 0)
  Dt <- ifelse(Y == 0, -(lambdai * t1 * t2 * log(1/t1) - mui/th * t1 * t2 *
               (lambdai * (th + 1)/(th + mui) + t1 * t2/th)) * mui / (lambdai + t2)^2,
               -(Y - mui) * mui / (th + mui)^2)
  Db[is.na(Db)] <- 0; Dg[is.na(Dg)] <- 0; Dt[is.na(Dt)] <- 0
  list(W = cbind(Sb, X * Db, Z * Dg, th * Dt), Db = Db, i1 = -solve(fit$optim$hessian), ll0 = fit$loglik)
}, error = function(e) NULL)
fits <- lapply(seq_len(n_otu), function(t) fit_otu(y_mat[t, ]))
ok <- which(!vapply(fits, is.null, logical(1))); K <- length(ok)
W_all <- do.call(cbind, lapply(fits[ok], `[[`, "W")); D_all <- sapply(fits[ok], `[[`, "Db")
stats <- function(M) {
  P <- crossprod(W_all, M); Q <- crossprod(D_all, M * M); sc <- matrix(NA_real_, K, ncol(M))
  for (k in seq_len(K)) {
    ro <- 6 * (k - 1); i6 <- P[ro + 2:6, , drop = FALSE]
    I <- Q[k, ] - colSums(i6 * (fits[[ok[k]]]$i1 %*% i6))
    sc[k, ] <- ifelse(I > 0, P[ro + 1, ]^2 / I, NA)
  }
  sc
}
obs <- matrix(NA_real_, K, n_gene)
for (j in cols) obs[, j] <- stats(A[, j, drop = FALSE])
t_base <- mins(t0)                                   # time for L = 0
pool_sum <- pool_n <- matrix(0, K, L_max); t_perm <- numeric(L_max)
for (l in seq_len(L_max)) {
  t1 <- Sys.time()
  for (j in cols) { s <- stats(A[perm[[l]], j, drop = FALSE])
    pool_sum[, l] <- pool_sum[, l] + rowSums(s, na.rm = TRUE); pool_n[, l] <- pool_n[, l] + rowSums(!is.na(s)) }
  t_perm[l] <- mins(t1)
}
okp <- !is.na(obs)
res <- data.frame(method = "MITScan", L = 0, type1 = mean(pchisq(obs[okp], 1, lower.tail = FALSE) < alpha),
                  n_pair = sum(okp), time_min = t_base)
for (L in L_vec) {
  lambda <- pmax(rowSums(pool_sum[, 1:L, drop = FALSE]) / rowSums(pool_n[, 1:L, drop = FALSE]), 1)
  res <- rbind(res, data.frame(method = "MITScan", L = L,
    type1 = mean(pchisq((obs / lambda)[okp], 1, lower.tail = FALSE) < alpha),
    n_pair = sum(okp), time_min = t_base + sum(t_perm[1:L])))
}

# 3. Wald and LRT on the first n_gene_wald genes of every OTU
t0 <- Sys.time(); pw <- pl <- matrix(NA_real_, n_otu, n_gene_wald)
for (t in seq_len(n_otu)) {
  Y <- y_mat[t, ]
  f0 <- tryCatch(zeroinfl(Y ~ x | z, dist = "negbin", link = "logit"), error = function(e) NULL)
  if (is.null(f0)) next
  for (g in seq_len(n_gene_wald)) {
    w <- W[, g]
    f1 <- tryCatch(suppressWarnings(zeroinfl(Y ~ x + w | z, dist = "negbin", link = "logit")), error = function(e) NULL)
    if (is.null(f1)) next
    se <- sqrt(vcov(f1)["count_w", "count_w"]); b <- coef(f1)["count_w"]
    if (is.finite(se) && se > 0) pw[t, g] <- 2 * pnorm(-abs(b / se))
    lr <- 2 * (f1$loglik - f0$loglik); if (is.finite(lr)) pl[t, g] <- pchisq(max(lr, 0), 1, lower.tail = FALSE)
  }
}
t_wald <- mins(t0) * n_gene / n_gene_wald            # scaled to n_gene; Wald and LRT share the fits
res <- rbind(res,
  data.frame(method = "Wald", L = NA, type1 = mean(pw < alpha, na.rm = TRUE), n_pair = sum(!is.na(pw)), time_min = t_wald),
  data.frame(method = "LRT",  L = NA, type1 = mean(pl < alpha, na.rm = TRUE), n_pair = sum(!is.na(pl)), time_min = t_wald))
res <- cbind(N = N, gamma0 = gamma0, n_gene = n_gene, n_gene_wald = n_gene_wald, n_fail_mitscan = n_otu - K, res)
print(res, row.names = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(res, sprintf("results/fig1_N%d_g%s%s.csv", N, gamma0, if (n_gene != 100000) paste0("_G", n_gene) else ""),
          row.names = FALSE)
