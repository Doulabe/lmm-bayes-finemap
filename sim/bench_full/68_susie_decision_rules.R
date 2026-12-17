# ==============================================================================
# 68_susie_decision_rules.R
#
# SuSiE on every cell of the controlled campaign at its usual decision rules,
# regenerating each dataset with the per-axis seed formula of 30_exact_rerun.R
# (seed check against the stored truth). For each replicate the selection is
# recorded under PIP > 0.5, PIP > 0.9, PIP > 0.99 and "top-PIP variant of each
# 95% credible set", together with credible-set coverage of the causal variants.
# Paired with the exact CBF-LMM selection stored in the campaign payload.
#
# Output: results/bench_full_exact/51_susie_rules/<axis>/<same filename>
#         + susie_rules_summary.csv, susie_rules_pooled.csv
# Usage:  Rscript sim/bench_full/68_susie_decision_rules.R [--cores 6] [--summary_only]
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R")
loadNamespace("susieR")

IN_ROOT  <- "results/bench_full_exact"
OUT_ROOT <- "results/bench_full_exact/51_susie_rules"
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) { i <- match(flag, args)
  if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 6L)
SUMMARY_ONLY <- "--summary_only" %in% args

AXES <- c("01_scaling_n", "02_scaling_rho", "03_arch", "04_scaling_m")
work <- do.call(rbind, lapply(AXES, function(ax) {
  fs <- list.files(file.path(IN_ROOT, ax), pattern = "_b[0-9]+\\.rds$")
  data.frame(axis = ax, file = fs, stringsAsFactors = FALSE) }))
# the reference configuration is counted once (its sample-size-axis instance),
# as in every pooled statistic of the campaign
work <- work[!grepl("^(rho0[.]95|sigmedium|m05000)_", work$file), ]

parse_cell <- function(axis, file) {     # identical to 30_exact_rerun.R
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
  d  <- gen_dataset(n = pc$n, m = pc$m, rho = pc$rho, K_true = length(pc$beta),
                    beta_true = pc$beta, sigma_g2 = pc$sg,
                    block_size = ANCHOR$block_size, seed = pc$seed)
  orig <- readRDS(file.path(IN_ROOT, axis, file))
  stopifnot(identical(sort(orig$truth), sort(d$truth)))
  t0 <- proc.time()[["elapsed"]]
  fit <- susieR::susie(d$X, d$y, L = ANCHOR$K_max, verbose = FALSE)
  el <- proc.time()[["elapsed"]] - t0
  pip <- as.numeric(fit$pip)
  cs  <- susieR::susie_get_cs(fit, X = d$X, coverage = 0.95)$cs
  top <- unique(vapply(cs, function(s) s[which.max(pip[s])], integer(1)))
  rules <- list(pip50 = which(pip > 0.5), pip90 = which(pip > 0.9),
                pip99 = which(pip > 0.99), cs_top = as.integer(top))
  cbf <- orig$results$MS_L_eBIC$indices
  saveRDS(list(axis = axis, cell = pc$cell, rep = pc$rep, sg = pc$sg, n = pc$n, m = pc$m,
               rho = pc$rho, truth = d$truth, elapsed = el,
               rules = lapply(rules, function(s) c(list(indices = s), metr(s, d$truth))),
               stored_susie = orig$results$SuSiE$indices,
               n_cs = length(cs), cs_sizes = lengths(cs),
               cs_with_causal = sum(vapply(cs, function(s) any(s %in% d$truth), logical(1))),
               causal_in_cs = sum(d$truth %in% unlist(cs)),
               cbf = c(list(indices = cbf), metr(cbf, d$truth))), out_fn)
  "done"
}
prio <- function(axis, file) {
  n_val <- if (axis == "01_scaling_n") as.integer(sub("^n([0-9]+)_.*", "\\1", file)) else ANCHOR$n
  m_val <- if (axis == "04_scaling_m") as.integer(sub("^m([0-9]+)_.*", "\\1", file)) else ANCHOR$m
  n_val * m_val
}
work <- work[order(mapply(prio, work$axis, work$file)), ]
message(sprintf("susie rules: %d replicates on %d core(s)", nrow(work), N_CORES))
if (!SUMMARY_ONLY) {
  status <- unlist(mclapply(seq_len(nrow(work)), function(i) { w <- work[i, ]
    tryCatch(one_file(w$axis, w$file), error = function(e) {
      message(sprintf("FAIL %s/%s: %s", w$axis, w$file, conditionMessage(e))); "fail" })
  }, mc.cores = N_CORES, mc.preschedule = FALSE))
  print(table(status))
}
rows <- list()
for (ax in AXES) for (f in list.files(file.path(OUT_ROOT, ax), pattern = "rds$", full.names = TRUE)) {
  r <- readRDS(f); arms <- c(r$rules, list(CBF_LMM = r$cbf))
  for (a in names(arms)) { x <- arms[[a]]
    rows[[length(rows) + 1]] <- data.frame(axis = ax, cell = r$cell, sg = r$sg, rep = r$rep,
      rule = a, K_hat = x$K_hat, precision = x$precision, recall = x$recall, f1 = x$f1,
      n_cs = r$n_cs, cs_size = if (length(r$cs_sizes)) mean(r$cs_sizes) else NA_real_,
      cs_purity = if (r$n_cs > 0) r$cs_with_causal / r$n_cs else NA_real_,
      causal_in_cs = r$causal_in_cs / length(r$truth),
      stored_ok = setequal(r$stored_susie, r$rules$pip99$indices), elapsed = r$elapsed) }
}
R <- do.call(rbind, rows)
write.csv(R, file.path(OUT_ROOT, "susie_rules_raw.csv"), row.names = FALSE)
f <- function(v) mean(v, na.rm = TRUE)
agg <- aggregate(cbind(K_hat, precision, recall, f1, n_cs, cs_size, cs_purity, causal_in_cs,
                       stored_ok, elapsed) ~ axis + cell + sg + rule, R, f, na.action = na.pass)
write.csv(agg, file.path(OUT_ROOT, "susie_rules_summary.csv"), row.names = FALSE)
cellm <- aggregate(cbind(K_hat, precision, recall, f1) ~ cell + sg + rule, R, mean)
pooled <- aggregate(cbind(K_hat, precision, recall, f1) ~ sg + rule, cellm, mean)
pooled$n_cells <- aggregate(f1 ~ sg + rule, cellm, length)$f1
write.csv(pooled, file.path(OUT_ROOT, "susie_rules_pooled.csv"), row.names = FALSE)
options(width = 200); print(pooled, digits = 3, row.names = FALSE)
