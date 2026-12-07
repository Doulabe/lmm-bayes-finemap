# 88_nbhd_validation.R -- checks of R/CBF_LMM_nbhd.R
# (a) t > 1, no screening, path stopping  == R/CBF_LMM_exact.R (selections, log BF, eBIC)
# (b) rank-p Woodbury update == direct eigendecomposition of each kernel (t = 0.25, 0.5)
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
source("sim/bench_full/00_config.R"); source("R/CBF_LMM_exact.R"); source("R/CBF_LMM_nbhd.R")
res <- list()
for (cfg in list(c(300, 400, 0.95, 0), c(300, 400, 0.95, 0.5), c(400, 600, 0.8, 0.5), c(250, 500, 0.98, 0))) for (rep in 1:3) {
  d <- gen_dataset(n = cfg[1], m = cfg[2], rho = cfg[3], K_true = 5L, beta_true = ANCHOR$beta_true, sigma_g2 = cfg[4], block_size = 10L, seed = 100L * rep + cfg[1])
  a <- CBF_LMM_stepwise_exact(d$y, d$X, tau2 = 0.04, K_max = 10L, delta_eval = "marginal", n_nodes = 15L)
  b <- CBF_LMM_stepwise_nbhd(d$y, d$X, thr = 2, top_c = Inf, stop = "path")
  dbf <- if (length(a$indices) && identical(a$indices, b$indices)) max(abs(a$log_BF_at_step - b$log_BF_at_step) / pmax(1, abs(a$log_BF_at_step))) else NA
  w <- list(); for (th in c(0.25, 0.5)) for (dl in c("marginal", "reml")) {
    f1 <- CBF_LMM_stepwise_nbhd(d$y, d$X, thr = th, top_c = 20L, delta_eval = dl)
    f2 <- CBF_LMM_stepwise_nbhd(d$y, d$X, thr = th, top_c = 20L, delta_eval = dl, force_direct = TRUE)
    w[[length(w) + 1]] <- c(identical(f1$indices, f2$indices), if (!is.null(f1$path) && nrow(f1$path) == nrow(f2$path)) max(abs(f1$path$log_BF - f2$path$log_BF) / pmax(1, abs(f1$path$log_BF)), abs(f1$path$e_new - f2$path$e_new) / abs(f1$path$e_new)) else NA) }
  w <- do.call(rbind, w)
  res[[length(res) + 1]] <- data.frame(n = cfg[1], m = cfg[2], rho = cfg[3], sg = cfg[4], rep = rep, exact_same = identical(a$indices, b$indices), K = length(a$indices),
    rel_dBF = dbf, wood_same = all(w[, 1] == 1), wood_rel = max(w[, 2], na.rm = TRUE)) }
R <- do.call(rbind, res); print(R, digits = 3); cat("exact identical:", sum(R$exact_same), "/", nrow(R), " woodbury identical:", sum(R$wood_same), "/", nrow(R), " max rel:", max(R$rel_dBF, na.rm = TRUE), max(R$wood_rel), "\n")
