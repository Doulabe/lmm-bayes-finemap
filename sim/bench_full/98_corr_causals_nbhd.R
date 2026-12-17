# ==============================================================================
# 98_corr_causals_nbhd.R
# Same-block correlated-causal stress test of 45_correlated_causals.R, rerun
# with the leave-neighbourhood-out procedure (thr = 0.25, top_c = 30), its REML
# plug-in / score variant and the two SuSiE decision rules. Each dataset is
# regenerated with the seed formula of 45_ and the stored selections of the
# candidate-only procedure and of the other comparators are carried over.
# Output: results/bench_full_exact/64_corr_causals_nbhd/ + corr_nbhd_raw.csv
# Usage:  Rscript sim/bench_full/98_corr_causals_nbhd.R [--cores 3] [--B 50]
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R"); source("R/CBF_LMM_nbhd.R"); loadNamespace("susieR")
IN_DIR <- "results/bench_full_exact/45_correlated_causals"; OUT_DIR <- "results/bench_full_exact/64_corr_causals_nbhd"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) { i <- match(flag, args); if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 3L); B <- arg_val("--B", 100L)
N <- 1000L; M <- 5000L; TRUTH <- c(1L, 3L, 5L); BETA <- c(0.8, 0.4, 0.4)
gen_correlated <- function(n, m, rho, truth, beta, sigma_g2, seed, block_size = 10L) {   # identical to 45_correlated_causals.R
  set.seed(seed)
  Z <- matrix(rnorm(n * m), n, m)
  ar1 <- function(p, r) outer(seq_len(p), seq_len(p), function(a, b) r^abs(a - b))
  L <- chol(ar1(block_size, rho) + 1e-8 * diag(block_size))
  for (bk in seq_len(m %/% block_size)) {
    cols <- ((bk - 1) * block_size + 1):(bk * block_size)
    Z[, cols] <- Z[, cols] %*% L
  }
  X <- scale(Z)
  u <- if (sigma_g2 > 0) {
    nc <- setdiff(seq_len(m), truth)
    as.numeric(X[, nc] %*% rnorm(length(nc), 0, sqrt(sigma_g2 / length(nc))))
  } else rep(0, n)
  y <- as.numeric(X[, truth] %*% beta) + u + rnorm(n)
  list(X = X, y = y, truth = truth, sigma_g2 = sigma_g2)
}
metr <- function(sel, truth) { K <- length(sel); tp <- length(intersect(sel, truth)); rc <- tp / length(truth); pr <- if (K > 0) tp / K else 0
  data.frame(K_hat = K, tp = tp, precision = pr, recall = rc, f1 = if (pr + rc > 0) 2 * pr * rc / (pr + rc) else 0) }
jobs <- expand.grid(rho = c(0.95, 0.98), sg = c(0, 0.5), b = seq_len(B))
one_job <- function(i) {
  rho <- jobs$rho[i]; sg <- jobs$sg[i]; b <- jobs$b[i]
  fn <- sprintf("rho%.2f_sg%.1f_b%03d.rds", rho, sg, b); ckpt <- file.path(OUT_DIR, fn)
  if (file.exists(ckpt) && file.size(ckpt) > 0) return("cached")
  seed <- 20260907L + 10000L * b + as.integer(round(100 * rho)) + as.integer(round(10 * sg))
  d <- gen_correlated(N, M, rho, TRUTH, BETA, sg, seed)
  old <- readRDS(file.path(IN_DIR, fn))
  X <- d$X; eg <- eigen(tcrossprod(X), symmetric = TRUE)
  sels <- old$indices
  sels$NB_BF <- CBF_LMM_stepwise_nbhd(d$y, X, thr = 0.25, top_c = 30L, K_max = ANCHOR$K_max, eig = eg)$indices
  sels$NB_SC <- CBF_LMM_stepwise_nbhd(d$y, X, thr = 0.25, top_c = 30L, delta_eval = "reml", rank_by = "score", K_max = ANCHOR$K_max, eig = eg)$indices
  fit <- susieR::susie(X, d$y, L = ANCHOR$K_max, verbose = FALSE); pip <- as.numeric(fit$pip)
  cs <- susieR::susie_get_cs(fit, X = X, coverage = 0.95)$cs
  sels$SuSiE_cs_top <- as.integer(unique(vapply(cs, function(s) s[which.max(pip[s])], integer(1))))
  sels$SuSiE_pip99 <- which(pip > 0.99)
  rows <- do.call(rbind, lapply(names(sels), function(mn) { r <- metr(sels[[mn]], d$truth); r$method <- mn; r }))
  rows$rho <- rho; rows$sigma_g2 <- sg; rows$rep <- b
  saveRDS(list(rows = rows, indices = sels, susie_replay_ok = setequal(sels$SuSiE_pip99, old$indices$SuSiE)), ckpt)
  "done"
}
message(sprintf("64_corr_causals_nbhd: %d jobs on %d cores", nrow(jobs), N_CORES))
invisible(mclapply(seq_len(nrow(jobs)), function(i) tryCatch(one_job(i), error = function(e) message("FAIL job ", i, ": ", conditionMessage(e))),
                   mc.cores = N_CORES, mc.preschedule = FALSE))
fs <- list.files(OUT_DIR, pattern = "^rho.*rds$", full.names = TRUE)
L <- lapply(fs, readRDS); res <- do.call(rbind, lapply(L, `[[`, "rows"))
cat("SuSiE PIP>0.99 replay identical to stored:", sum(vapply(L, `[[`, logical(1), "susie_replay_ok")), "of", length(L), "\n")
write.csv(res, file.path(OUT_DIR, "corr_nbhd_raw.csv"), row.names = FALSE)
agg <- aggregate(cbind(K_hat, tp, precision, recall, f1) ~ method + rho + sigma_g2, res, mean)
print(agg[order(agg$rho, agg$sigma_g2, -agg$f1), ], digits = 3, row.names = FALSE)
message("done 64.")
