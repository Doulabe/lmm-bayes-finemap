# ==============================================================================
# 88b_quadrature_checks.R
# Number of quadrature nodes at the first step, candidate-only background
# (supplementary Table S1): five datasets with n = 1000, m = 2000, rho = 0.95,
# sigma_g2 = 0.5 and the effects of the reference configuration.
#   marginal Bayes factor   15 nodes against 100 and against 101 nodes
#   REML plug-in            15 nodes against 201 nodes
# For each comparison: same selected candidate, median and maximum |difference| in
# log BF over the candidates, difference at the selected candidate, its log BF with
# 15 nodes, number of candidates common to the two top fives.
# Output: results/bench_full_exact/88b_quadrature_checks.csv
# Usage:  Rscript sim/bench_full/88b_quadrature_checks.R     (a few minutes)
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
source("sim/bench_full/00_config.R"); source("R/CBF_LMM_exact.R")
N <- 1000L; M <- 2000L; SEEDS <- 301:305
cmp <- function(a, b) { top <- function(v) order(-v)[1:5]; j <- which.max(b)
  data.frame(same_selected = which.max(a) == j, median_diff = median(abs(a - b)), max_diff = max(abs(a - b)), diff_selected = abs(a[j] - b[j]), log_BF_selected = a[j], top5_overlap = length(intersect(top(a), top(b)))) }
res <- do.call(rbind, lapply(SEEDS, function(s) {
  d <- gen_dataset(N, M, ANCHOR$rho, ANCHOR$K_true, ANCHOR$beta_true, sigma_g2 = 0.5, seed = s); e <- eigen(tcrossprod(d$X), symmetric = TRUE)
  bf <- function(ev, nn) exact_bf_step(d$y, d$X, matrix(1, N, 1L), e$vectors, pmax(e$values, 0), M - 1L, delta_eval = ev, n_nodes = nn)$log_BF
  m15 <- bf("marginal", 15L)
  cbind(seed = s, comparison = c("marginal 15 vs 100", "marginal 15 vs 101", "REML 15 vs 201"),
        rbind(cmp(m15, bf("marginal", 100L)), cmp(m15, bf("marginal", 101L)), cmp(bf("reml", 15L), bf("reml", 201L)))) }))
dir.create("results/bench_full_exact", recursive = TRUE, showWarnings = FALSE)
write.csv(res, "results/bench_full_exact/88b_quadrature_checks.csv", row.names = FALSE)
options(width = 160); print(res[order(res$comparison, res$seed), ], digits = 3, row.names = FALSE)
