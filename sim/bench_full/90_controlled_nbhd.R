# ==============================================================================
# 90_controlled_nbhd.R
# Leave-neighbourhood-out mixed-model selection (04_utils_lno_kernel.R, thr =
# 0.25, top_c = 30) on the 16 unique cells of the controlled campaign, each
# dataset regenerated with the per-axis seed formula of 40_exact_axes.R (truth
# checked against the stored payload). The stored CBF-LMM selection is carried
# over for paired comparison.
# Output: results/bench_full_exact/59_controlled_nbhd/<axis>/<file> + lno_raw.csv
# Usage:  Rscript sim/bench_full/90_controlled_nbhd.R [--cores 4] [--max_n 1000] [--nrep 100]
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R"); source("R/CBF_LMM_nbhd.R")
ARM <- function(thr = 0.25, top_c = 30L, de = "marginal", rk = "bf", st = "same") list(thr = thr, top_c = top_c, de = de, rk = rk, st = st)
fit_arm <- function(a, y, X, eig, K_max = 10L) CBF_LMM_stepwise_nbhd(y, X, thr = a$thr, top_c = a$top_c, delta_eval = a$de, rank_by = a$rk, stop = a$st, K_max = K_max, eig = eig)
PRIMARY <- list(NB_BF = ARM(), NB_SC = ARM(de = "reml", rk = "score"))
SENSARMS <- list(NB_BF_t0.10 = ARM(thr = 0.10), NB_BF_t0.50 = ARM(thr = 0.50), NB_BF_top100 = ARM(top_c = 100L), NB_BF_path = ARM(st = "path"),
                 NB_SC_t0.10 = ARM(thr = 0.10, de = "reml", rk = "score"), NB_SC_t0.50 = ARM(thr = 0.50, de = "reml", rk = "score"))
SENSARMS <- list(NB_BF_t0.50 = ARM(thr = 0.50), NB_BF_path = ARM(st = "path"), NB_SC_t0.50 = ARM(thr = 0.50, de = "reml", rk = "score"))
IN_ROOT <- "results/bench_full_exact"; OUT_ROOT <- "results/bench_full_exact/59_controlled_nbhd"
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) { i <- match(flag, args); if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 4L); MAX_N <- arg_val("--max_n", 100000L); N_REP <- arg_val("--nrep", 100L)
AXES <- c("01_scaling_n", "02_scaling_rho", "03_arch", "04_scaling_m")
work <- do.call(rbind, lapply(AXES, function(ax) {
  fs <- list.files(file.path(IN_ROOT, ax), pattern = "_b[0-9]+\\.rds$")
  data.frame(axis = ax, file = fs, stringsAsFactors = FALSE) }))
# the reference configuration is counted once (its sample-size-axis instance),
# as in every pooled statistic of the campaign
work <- work[!grepl("^(rho0[.]95|sigmedium|m05000)_", work$file), ]

parse_cell <- function(axis, file) {     # identical to 40_exact_axes.R
  rep_id <- as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", file))
  sg     <- as.numeric(sub(".*_sg([0-9.]+)_b[0-9]+\\.rds$", "\\1", file))
  out <- list(rep = rep_id, sg = sg, n = ANCHOR$n, m = ANCHOR$m, rho = ANCHOR$rho,
              beta = ANCHOR$beta_true, cell = sub("_b[0-9]+\\.rds$", "", file))
  if (axis == "01_scaling_n") {
    out$n <- as.integer(sub("^n([0-9]+)_.*", "\\1", file))
    out$seed <- 20260425L + 1000L * (rep_id - 1L) + out$n + as.integer(round(1000 * sg))
  } else if (axis == "02_scaling_rho") {
    out$rho <- as.numeric(sub("^rho([0-9.]+)_sg.*", "\\1", file))
    out$seed <- 20260425L + 1000L * (rep_id - 1L) + as.integer(round(1000 * out$rho)) +
                as.integer(round(100 * sg))
  } else if (axis == "03_arch") {
    sig <- sub("^sig([a-z]+)_sg.*", "\\1", file)
    out$beta <- switch(sig, weak = c(0.4, 0.2, 0.2, 0.1, 0.1),
                       medium = c(0.8, 0.4, 0.4, 0.2, 0.2), strong = c(1.6, 0.8, 0.8, 0.4, 0.4))
    out$seed <- 20260425L + 1000L * (rep_id - 1L) +
                switch(sig, weak = 1L, medium = 2L, strong = 3L) + as.integer(round(100 * sg))
  } else {
    out$m <- as.integer(sub("^m([0-9]+)_.*", "\\1", file))
    out$seed <- 20260425L + 1000L * (rep_id - 1L) + out$m + as.integer(round(100 * sg))
  }
  out
}
metr <- function(sel, truth) {
  tp <- length(intersect(sel, truth)); K <- length(sel)
  pr <- if (K > 0) tp / K else 0; rc <- tp / length(truth)
  list(K_hat = K, precision = pr, recall = rc,
       f1 = if (pr + rc > 0) 2 * pr * rc / (pr + rc) else 0)
}
one_file <- function(axis, file) {
  out_dir <- file.path(OUT_ROOT, axis); out_fn <- file.path(out_dir, file)
  if (file.exists(out_fn) && file.size(out_fn) > 0) return("cached")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  pc <- parse_cell(axis, file)
  d  <- gen_dataset(n = pc$n, m = pc$m, rho = pc$rho, K_true = length(pc$beta), beta_true = pc$beta,
                    sigma_g2 = pc$sg, block_size = ANCHOR$block_size, seed = pc$seed)
  orig <- readRDS(file.path(IN_ROOT, axis, file)); stopifnot(identical(sort(orig$truth), sort(d$truth)))
  X <- d$X   # as in 40_exact_axes.R (gen_dataset returns standardized columns)
  t0 <- proc.time()[["elapsed"]]; eg <- eigen(tcrossprod(X), symmetric = TRUE); arms <- PRIMARY
  if (grepl("^n1000_", file)) arms <- c(arms, SENSARMS)   # sensitivity on the reference configuration only
  fits <- lapply(arms, function(a) { t1 <- proc.time()[["elapsed"]]; f <- fit_arm(a, d$y, X, eg, ANCHOR$K_max); f$el <- proc.time()[["elapsed"]] - t1; f })
  cbf <- orig$results$MS_L_eBIC$indices
  saveRDS(list(axis = axis, cell = pc$cell, rep = pc$rep, sg = pc$sg, n = pc$n, truth = d$truth, elapsed = proc.time()[["elapsed"]] - t0,
               paths = lapply(fits, `[[`, "path"), el = sapply(fits, `[[`, "el"),
               sel = c(lapply(fits, function(f) c(list(indices = f$indices), metr(f$indices, d$truth))), list(CBF_LMM = c(list(indices = cbf), metr(cbf, d$truth))))), out_fn)
  "done"
}
work$n <- vapply(seq_len(nrow(work)), function(i) parse_cell(work$axis[i], work$file[i])$n, 1L)
work$rep <- as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", work$file))
work <- work[work$n <= MAX_N & work$rep <= N_REP, ]; work <- work[order(work$n, work$rep), ]
message(sprintf("controlled nbhd: %d replicates on %d core(s)", nrow(work), N_CORES))
status <- unlist(mclapply(seq_len(nrow(work)), function(i) { w <- work[i, ]
  tryCatch(one_file(w$axis, w$file), error = function(e) { message(sprintf("FAIL %s/%s: %s", w$axis, w$file, conditionMessage(e))); "fail" })
}, mc.cores = N_CORES, mc.preschedule = FALSE)); print(table(status))
rows <- list()
for (ax in AXES) for (f in list.files(file.path(OUT_ROOT, ax), pattern = "rds$", full.names = TRUE)) { r <- readRDS(f)
  for (a in names(r$sel)) { x <- r$sel[[a]]
    rows[[length(rows) + 1]] <- data.frame(axis = ax, cell = r$cell, sg = r$sg, rep = r$rep, method = a, K_hat = x$K_hat, precision = x$precision, recall = x$recall, f1 = x$f1,
      same_as_BF = setequal(x$indices, r$sel$NB_BF$indices), elapsed = if (a %in% names(r$el)) r$el[[a]] else NA) } }
R <- do.call(rbind, rows); write.csv(R, file.path(OUT_ROOT, "nbhd_raw.csv"), row.names = FALSE)
cellm <- aggregate(cbind(K_hat, precision, recall, f1, same_as_BF) ~ cell + sg + method, R, mean)
options(width = 200); print(cellm[order(cellm$sg, cellm$cell, cellm$method), ], digits = 3, row.names = FALSE)
