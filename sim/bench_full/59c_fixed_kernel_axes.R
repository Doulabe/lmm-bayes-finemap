# ==============================================================================
# 59c_fixed_kernel_axes.R
#
# Block 2a of the fixed-kernel comparison: the five baseline arms of
# 03_utils_fixed_kernel.R on EVERY remaining cell of the controlled campaign
# (axes 01_scaling_n, 02_scaling_rho, 03_arch, 04_scaling_m), regenerating each
# dataset with the original per-axis seed formula of 30_exact_rerun.R so that the
# arms are paired with the exact CBF-LMM fit and with all comparators stored in
# the campaign payloads. The two cells already covered by
# 59_fixed_kernel_baselines.R (n = 1000 of axis 01, rho = 0.98 of axis 02) are
# skipped.
#
# Output: results/bench_full_exact/49_fixed_kernel_axes/<axis>/<same filename>
#         + fixed_kernel_axes_summary.csv, fixed_kernel_axes_paired.csv
# Usage:  Rscript sim/bench_full/59c_fixed_kernel_axes.R [--cores 6] [--summary_only]
# ==============================================================================

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R")
source("R/CBF_LMM_exact.R")
for (f in c("sim/bench_full/03_utils_fixed_kernel.R",
            "sim/bench_full/03_utils_fixed_kernel.R"))
  if (file.exists(f)) { source(f); break }
stopifnot(exists("run_baseline_arms"))

IN_ROOT  <- "results/bench_full_exact"
OUT_ROOT <- "results/bench_full_exact/49_fixed_kernel_axes"
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default
}
N_CORES <- arg_val("--cores", 6L)
SUMMARY_ONLY <- "--summary_only" %in% args

AXES <- c("01_scaling_n", "02_scaling_rho", "03_arch", "04_scaling_m")
work <- do.call(rbind, lapply(AXES, function(ax) {
  fs <- list.files(file.path(IN_ROOT, ax), pattern = "_b[0-9]+\\.rds$")
  if (!length(fs)) return(NULL)
  data.frame(axis = ax, file = fs, stringsAsFactors = FALSE)
}))
# cells already covered by block 1
work <- work[!(work$axis == "01_scaling_n" & grepl("^n1000_", work$file)) &
             !(work$axis == "02_scaling_rho" & grepl("^rho0[.]98_", work$file)), ]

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

one_file <- function(axis, file) {
  out_dir <- file.path(OUT_ROOT, axis); out_fn <- file.path(out_dir, file)
  if (file.exists(out_fn) && file.size(out_fn) > 0) return("cached")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  pc <- parse_cell(axis, file)
  d  <- gen_dataset(n = pc$n, m = pc$m, rho = pc$rho, K_true = length(pc$beta),
                    beta_true = pc$beta, sigma_g2 = pc$sg,
                    block_size = ANCHOR$block_size, seed = pc$seed)
  orig <- NULL
  for (att in 1:6) { orig <- tryCatch(readRDS(file.path(IN_ROOT, axis, file)),
                                      error = function(e) NULL)
    if (!is.null(orig)) break; Sys.sleep(2 * att) }
  if (is.null(orig)) stop("unreadable payload: ", file)
  stopifnot(identical(sort(orig$truth), sort(d$truth)))   # seed sanity check
  arms <- run_baseline_arms(d$y, d$X, d$truth, K_max = ANCHOR$K_max)
  cbf  <- orig$results$MS_L_eBIC$indices
  saveRDS(list(axis = axis, cell = pc$cell, rep = pc$rep, sg = pc$sg, n = pc$n,
               m = pc$m, rho = pc$rho, truth = d$truth, arms = arms,
               cbf = c(list(arm = "CBF_LMM", indices = cbf), as.list(metr(cbf, d$truth)))),
          out_fn)
  "done"
}

prio <- function(axis, file) {
  n_val <- if (axis == "01_scaling_n") as.integer(sub("^n([0-9]+)_.*", "\\1", file)) else ANCHOR$n
  m_val <- if (axis == "04_scaling_m") as.integer(sub("^m([0-9]+)_.*", "\\1", file)) else ANCHOR$m
  n_val * 10 + (m_val > 5000)
}
work <- work[order(mapply(prio, work$axis, work$file)), ]
message(sprintf("fixed-kernel axes: %d replicates on %d core(s)%s", nrow(work), N_CORES,
                if (SUMMARY_ONLY) " [summary only]" else ""))
if (!SUMMARY_ONLY) {
  status <- unlist(mclapply(seq_len(nrow(work)), function(i) {
    w <- work[i, ]
    tryCatch(one_file(w$axis, w$file), error = function(e) {
      message(sprintf("FAIL %s/%s: %s", w$axis, w$file, conditionMessage(e))); "fail" })
  }, mc.cores = N_CORES, mc.preschedule = FALSE))
  message("replicates: ", sum(status == "done"), " new, ", sum(status == "cached"),
          " cached, ", sum(status == "fail"), " failed")
}

# ── summary ───────────────────────────────────────────────────────────────────
rows <- list()
for (ax in AXES) for (f in list.files(file.path(OUT_ROOT, ax), pattern = "rds$", full.names = TRUE)) {
  r <- readRDS(f); arms <- c(r$arms, list(CBF_LMM = r$cbf))
  for (a in names(arms)) { x <- arms[[a]]
    rows[[length(rows) + 1]] <- data.frame(axis = ax, cell = r$cell, sg = r$sg, rep = r$rep,
      n = r$n, m = r$m, rho = r$rho, arm = a, K_hat = x$K_hat, precision = x$precision,
      recall = x$recall, f1 = x$f1, same_set_as_CBF = setequal(x$indices, r$cbf$indices),
      elapsed = if (!is.null(x$elapsed)) x$elapsed else NA_real_) }
}
if (length(rows)) {
  R <- do.call(rbind, rows)
  agg <- aggregate(cbind(K_hat, precision, recall, f1, same_set_as_CBF) ~ axis + cell + arm, R,
                   function(v) mean(v, na.rm = TRUE), na.action = na.pass)
  options(width = 220); print(agg, digits = 3, row.names = FALSE)
  write.csv(agg, file.path(OUT_ROOT, "fixed_kernel_axes_summary.csv"), row.names = FALSE)
  cbf <- R[R$arm == "CBF_LMM", c("axis", "cell", "rep", "f1", "K_hat")]
  names(cbf)[4:5] <- c("f1_cbf", "K_cbf")
  P <- merge(R[R$arm != "CBF_LMM", ], cbf, by = c("axis", "cell", "rep"))
  P$d_f1 <- P$f1_cbf - P$f1; P$d_K <- P$K_cbf - P$K_hat
  pd <- do.call(data.frame, aggregate(cbind(d_f1, d_K) ~ axis + cell + arm, P,
                function(v) c(mean = mean(v), se = sd(v) / sqrt(length(v)))))
  print(pd, digits = 3, row.names = FALSE)
  write.csv(pd, file.path(OUT_ROOT, "fixed_kernel_axes_paired.csv"), row.names = FALSE)
}
message("done.")
