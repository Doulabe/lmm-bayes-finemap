# ==============================================================================
# validate_lmm_bayes.R
# Numerical checks of the conditional Bayes factor and of the stepwise
# procedure (validation table of the appendix).
#
# V1: Bayes factor at delta = 0 against an independent coding of the closed form
# V2: REML plug-in against the marginalised evaluation at n = 1000
# V3: global null, number of candidates with log BF > 3
# V4: convergence of the quadrature in the number of nodes
# V5: recovery of three causal variants by CBF_LMM_stepwise_nbhd()
#
# Usage:  Rscript sim/validate_lmm_bayes.R   (from the repository root, about 7 minutes)
# ==============================================================================

# Resolve LMM_core.R location: try same dir, then R/, then ../R/
.try_source <- function(paths) {
  for (p in paths) if (file.exists(p)) { source(p); return(invisible(p)) }
  stop("LMM_core.R not found. Run from project root with R/LMM_core.R available.")
}
.try_source(c("R/LMM_core.R", "../R/LMM_core.R", "LMM_core.R"))

# Independent coding of the closed-form Bayes factor at delta = 0, on raw y and X_j
wakefield_abf_raw <- function(y, X_j, a_n, tau2) {
  n   <- length(y)
  ata <- as.numeric(crossprod(a_n))
  beta0 <- as.numeric(crossprod(a_n, y)) / ata
  res <- y - a_n * beta0
  rss0 <- as.numeric(crossprod(res))
  Xj_y <- as.numeric(crossprod(X_j, res))
  XjtXj <- as.numeric(crossprod(X_j))
  v <- tau2 * XjtXj
  rss1 <- rss0 - v * Xj_y^2 / (XjtXj * (1 + v))
  -0.5 * log1p(v) + 0.5 * (n - 1) * (log(rss0) - log(rss1))
}

# Generate a single dataset under the LMM at k=1
gen_data <- function(n, m, sigma_g2, beta_1 = 0, intercept = 0,
                      seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  X <- matrix(rnorm(n * m), n, m)
  X <- scale(X)
  # Polygenic random effect: u = (1/sqrt(m)) X[,-j] beta_others, beta ~ N(0, sigma_g2)
  # Approximate by drawing u ~ N(0, sigma_g2 * R) directly
  R <- tcrossprod(X[, -1L]) / (m - 1L)
  ee <- eigen(R, symmetric = TRUE)
  half <- ee$vectors %*% diag(sqrt(pmax(sigma_g2 * ee$values, 0))) %*% t(ee$vectors)
  u <- as.numeric(half %*% rnorm(n))
  eps <- rnorm(n)
  y <- intercept + X[, 1L] * beta_1 + u + eps
  list(y = y, X = X, R = R, R_eig = list(U = ee$vectors,
                                          s = pmax(ee$values, 1e-10)))
}


# ==============================================================================
# V1 — Closed-form check at delta = 0
# ==============================================================================
v1_test <- function(seed = 42L) {
  cat("\n=== V1: Bayes factor at delta=0 against an independent coding of the closed form ===\n")
  d <- gen_data(n = 200L, m = 50L, sigma_g2 = 0, beta_1 = 0, seed = seed)
  X_j <- d$X[, 1L]; X_others <- d$X[, -1L]
  R_eig <- list(U = d$R_eig$U, s = d$R_eig$s)
  a_n <- rep(1, length(d$y))

  # Bayes factor of R/LMM_core.R at delta = 0
  bf_lmm <- lmm_bf_at_delta(d$y, X_j, a_n, delta = 0, R_eig, tau2 = 0.04)$log_BF
  # Independent coding on raw y
  bf_wake <- wakefield_abf_raw(d$y, X_j, a_n, tau2 = 0.04)
  cat(sprintf("  log-BF (LMM at delta=0) = %.6f\n",  bf_lmm))
  cat(sprintf("  log-BF (independent)    = %.6f\n",  bf_wake))
  cat(sprintf("  Difference              = %.2e  (target: < 1e-10)\n",
              abs(bf_lmm - bf_wake)))
  invisible(abs(bf_lmm - bf_wake))
}


# ==============================================================================
# V2 — REML plug-in vs marginalised evaluation at large n
# ==============================================================================
v2_test <- function(B = 100L, n = 1000L, m = 200L, sigma_g2 = 1.0,
                     tau2 = 0.04, seed = 123L) {
  cat(sprintf("\n=== V2: REML plug-in vs marginalised evaluation at n=%d (B=%d replicates) ===\n", n, B))
  diffs <- numeric(B); plug <- numeric(B); bayes <- numeric(B); deltahat <- numeric(B)
  for (b in seq_len(B)) {
    d <- gen_data(n, m, sigma_g2, beta_1 = 0, seed = seed + b)
    X_j <- d$X[, 1L]; a_n <- rep(1, n)
    R_eig <- list(U = d$R_eig$U, s = d$R_eig$s)

    delta_hat <- lmm_reml_delta(d$y, X_j, a_n, R_eig)
    bf_plug <- lmm_bf_at_delta(d$y, X_j, a_n, delta_hat, R_eig, tau2)$log_BF
    bf_bay  <- lmm_bf_marginalised(d$y, X_j, a_n, R_eig, tau2,
                                     n_nodes = 30L)$log_BF
    plug[b]  <- bf_plug
    bayes[b] <- bf_bay
    diffs[b] <- bf_bay - bf_plug
    deltahat[b] <- delta_hat
  }
  cat(sprintf("  Mean |log-BF_Bayes - log-BF_Plug| = %.4f\n", mean(abs(diffs))))
  cat(sprintf("  Median diff                       = %.4f\n", median(diffs)))
  cat(sprintf("  REML delta_hat:  mean=%.3f  sd=%.3f  (true=%.2f)\n",
              mean(deltahat), sd(deltahat), sigma_g2))
  cat(sprintf("  Plug-in  log-BF  mean=%.3f  sd=%.3f\n", mean(plug), sd(plug)))
  cat(sprintf("  Marginal log-BF  mean=%.3f  sd=%.3f\n", mean(bayes), sd(bayes)))
  invisible(list(diffs = diffs, plug = plug, bayes = bayes,
                 delta_hat = deltahat))
}


# ==============================================================================
# V3 — Global null: candidates with log BF > 3 at n = 100 under a strong background
# ==============================================================================
v3_test <- function(B = 100L, n = 100L, m = 200L, sigma_g2 = 1.5,
                     tau2 = 0.04, seed = 456L) {
  cat(sprintf("\n=== V3: Global null at n=%d (B=%d replicates) ===\n",
              n, B))
  fp_plug <- 0L; fp_bay <- 0L
  threshold <- 3                              # log-BF cutoff (Kass-Raftery)
  for (b in seq_len(B)) {
    d <- gen_data(n, m, sigma_g2, beta_1 = 0, seed = seed + b)
    X_j <- d$X[, 1L]; a_n <- rep(1, n)
    R_eig <- list(U = d$R_eig$U, s = d$R_eig$s)
    delta_hat <- lmm_reml_delta(d$y, X_j, a_n, R_eig)
    bf_plug <- lmm_bf_at_delta(d$y, X_j, a_n, delta_hat, R_eig, tau2)$log_BF
    bf_bay  <- lmm_bf_marginalised(d$y, X_j, a_n, R_eig, tau2,
                                     n_nodes = 30L)$log_BF
    if (bf_plug > threshold) fp_plug <- fp_plug + 1L
    if (bf_bay  > threshold) fp_bay  <- fp_bay  + 1L
  }
  cat(sprintf("  REML plug-in   log-BF > %.0f: %d / %d = %.2f\n",
              threshold, fp_plug, B, fp_plug / B))
  cat(sprintf("  Marginalised   log-BF > %.0f: %d / %d = %.2f\n",
              threshold, fp_bay, B, fp_bay / B))
  invisible(list(fp_plug = fp_plug, fp_bay = fp_bay))
}


# ==============================================================================
# V4 — Quadrature convergence
# ==============================================================================
v4_test <- function(seed = 789L) {
  cat("\n=== V4: Quadrature convergence in N_delta ===\n")
  d <- gen_data(n = 500L, m = 200L, sigma_g2 = 0.5, beta_1 = 0.3,
                seed = seed)
  X_j <- d$X[, 1L]; a_n <- rep(1, length(d$y))
  R_eig <- list(U = d$R_eig$U, s = d$R_eig$s)
  ref <- lmm_bf_marginalised(d$y, X_j, a_n, R_eig, tau2 = 0.04,
                              n_nodes = 100L)$log_BF
  for (N in c(5L, 10L, 20L, 30L, 50L)) {
    bf <- lmm_bf_marginalised(d$y, X_j, a_n, R_eig, tau2 = 0.04,
                                n_nodes = N)$log_BF
    cat(sprintf("  N=%3d   log-BF = %.6f   |diff| from N=100 = %.2e\n",
                N, bf, abs(bf - ref)))
  }
  invisible(NULL)
}


# ==============================================================================
# V5 — Stepwise recovery with the primary procedure
# Three causal variants among independent markers, regional background built
# on the other markers. CBF_LMM_stepwise_nbhd() at its default settings
# (t = 0.25, c_max = 30, marginalised variance ratio, common-kernel eBIC).
# ==============================================================================
v5_test <- function(B = 20L, n = 300L, m = 100L, sigma_g2 = 0.3,
                     beta_true = c(0.6, 0.5, 0.4), seed = 1234L) {
  K_true <- length(beta_true)
  cat(sprintf("\n=== V5: Stepwise recovery, primary procedure (B=%d, K_true=%d) ===\n",
              B, K_true))
  if (!exists("CBF_LMM_stepwise_nbhd")) .try_source(c("R/CBF_LMM_nbhd.R", "../R/CBF_LMM_nbhd.R"))
  truth <- seq_len(K_true)
  recall <- numeric(B); K_hat <- integer(B); exact <- logical(B)
  for (b in seq_len(B)) {
    set.seed(seed + b)
    X <- matrix(rnorm(n*m), n, m); X <- scale(X)
    R <- tcrossprod(X[, -truth]) / (m - K_true)
    ee <- eigen(R, symmetric = TRUE)
    half <- ee$vectors %*% diag(sqrt(pmax(sigma_g2 * ee$values, 0))) %*% t(ee$vectors)
    u <- as.numeric(half %*% rnorm(n))
    y <- as.numeric(X[, truth] %*% beta_true) + u + rnorm(n)
    sel <- CBF_LMM_stepwise_nbhd(y, X)$indices
    recall[b] <- length(intersect(sel, truth)) / K_true
    K_hat[b]  <- length(sel)
    exact[b]  <- setequal(sel, truth)
  }
  cat(sprintf("  exact recovery %d/%d (%.0f%%), mean recall=%.3f, mean K_hat=%.2f\n",
              sum(exact), B, 100 * mean(exact), mean(recall), mean(K_hat)))
  invisible(list(exact = exact, recall = recall, K_hat = K_hat))
}


# ==============================================================================
# Main entry point
# ==============================================================================
if (sys.nframe() == 0L) {
  message("=== Validation of the conditional Bayes factor and of the stepwise procedure ===")
  v1 <- v1_test()
  v2 <- v2_test(B = 50L)
  v3 <- v3_test(B = 50L)
  v4 <- v4_test()

  v5 <- v5_test(B = 20L)
  message("\nValidation complete.")
}
