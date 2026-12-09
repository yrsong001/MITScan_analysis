# ZINB (MITScan) vs NB score test on the same simulated data (Supplementary Figures S1 and S2).
# Design: OTU t is truly associated with
# gene t, log(mu_ti) = x_i + beta2 * w_ti, logit(pi_i) = gamma0 + 0.2 z_i, phi = 5; every other
# (gene, OTU) pair is null. Both tests use mean genomic control, lambda = max(1, mean of the
# per-OTU permutation pool), as in the paper; "raw" is the chi-square p-value without it.
#
# Output: one row per (test, adjustment):
#   type1 = rejection rate at alpha over null pairs, power = rejection rate over the n_otu signal pairs
#
# Usage:  Rscript nb_vs_zinb_sim.R N gamma0 beta2 [no_cores] [n_gene] [n_otu] [L]
suppressMessages({library(pscl); library(MASS); library(parallel)})

args     <- commandArgs(trailingOnly = TRUE)
N        <- as.integer(args[1])
gamma0   <- as.numeric(args[2])
beta2    <- as.numeric(args[3])
no_cores <- if (length(args) >= 4) as.integer(args[4]) else 4
n_gene   <- if (length(args) >= 5) as.integer(args[5]) else 100000
n_otu    <- if (length(args) >= 6) as.integer(args[6]) else 100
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
A <- scale(t(w_mat), center = TRUE, scale = FALSE); rm(w_mat)
set.seed(seed_data + L)
Ap <- do.call(cbind, replicate(L, A[sample(nrow(A)), ], simplify = FALSE))
blk <- ceiling(5e6 / N)

# S^2/I for all columns of M, given per-sample score/information pieces and nuisance block
stat_blocks <- function(M, Sb, Db, i6fun, i1) {
  out <- numeric(ncol(M))
  for (j0 in seq(1, ncol(M), by = blk)) {
    j <- j0:min(j0 + blk - 1, ncol(M)); Mj <- M[, j, drop = FALSE]
    S <- colSums(Sb * Mj); i2 <- colSums(Db * Mj * Mj); i6 <- i6fun(Mj)
    I <- i2 - colSums(i6 * (i1 %*% i6))
    out[j] <- ifelse(I > 0, S^2 / I, NA)
  }
  out
}
pvals <- function(m1, m2) {
  m2 <- m2[!is.na(m2)]
  list(raw = pchisq(m1, 1, lower.tail = FALSE),
       gc  = pchisq(m1 / max(mean(m2), 1), 1, lower.tail = FALSE))
}

# ZINB score test: package formulas (MITScan_ZINB / scorep.zinb)
zinb_stats <- function(Y) tryCatch({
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
  pvals(stat_blocks(A, Sb, Db, i6fun, i1), stat_blocks(Ap, Sb, Db, i6fun, i1))
}, error = function(e) NULL)

# NB score test: same construction without the zero component; nuisance = (beta*, log theta)
nb_stats <- function(Y) tryCatch({
  fit <- suppressWarnings(glm.nb(Y ~ 0 + X))
  b <- coef(fit); th <- fit$theta
  ll <- function(p) sum(dnbinom(Y, size = exp(p[length(p)]), mu = exp(X %*% p[-length(p)]), log = TRUE))
  H <- optimHess(c(b, log(th)), ll)                       # Hessian of the log-likelihood
  i1 <- -solve(H)
  mui <- as.numeric(exp(X %*% b))
  Sb <- (Y - mui) * th / (th + mui)
  Db <- th * (th + Y) * mui / (th + mui)^2
  Dt <- -(Y - mui) * mui / (th + mui)^2
  i6fun <- function(M) rbind(crossprod(X, Db * M), colSums(th * Dt * M))
  pvals(stat_blocks(A, Sb, Db, i6fun, i1), stat_blocks(Ap, Sb, Db, i6fun, i1))
}, error = function(e) NULL)

time1 <- Sys.time()
res <- mclapply(seq_len(n_otu), function(t) list(zinb = zinb_stats(y_mat[t, ]), nb = nb_stats(y_mat[t, ])),
                mc.cores = no_cores)
run_min <- round(as.numeric(difftime(Sys.time(), time1, units = "mins")), 2)

out <- list()
for (test in c("zinb", "nb")) for (adj in c("raw", "gc")) {
  ok <- which(!vapply(res, function(r) is.null(r[[test]]), logical(1)))
  null_rej <- unlist(lapply(ok, function(t) { p <- res[[t]][[test]][[adj]][-t]; p[!is.na(p)] < alpha }))
  sig_p    <- vapply(ok, function(t) res[[t]][[test]][[adj]][t], numeric(1))
  out[[paste(test, adj)]] <- data.frame(N = N, gamma0 = gamma0, beta2 = beta2, test = test, adj = adj,
    n_gene = n_gene, n_otu = n_otu, L = L, fit_ok = length(ok) / n_otu,
    type1 = mean(null_rej), power = mean(sig_p < alpha, na.rm = TRUE), run_min = run_min)
}
out <- do.call(rbind, out); rownames(out) <- NULL
print(out)
dir.create("results", showWarnings = FALSE)
write.csv(out, sprintf("results/nbcmp_N%d_g%s_b%s.csv", N, gamma0, beta2), row.names = FALSE)
