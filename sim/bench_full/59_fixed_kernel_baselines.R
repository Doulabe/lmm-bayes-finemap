# ==============================================================================
# 59_fixed_kernel_baselines.R
#
# Stepwise mixed-model baselines that CBF-LMM had not been compared with, on
# the datasets of the score ablation (40_score_ablation_exact.R): the reference
# cell (n = 1000, m = 5000, rho = 0.95) and the rho = 0.98 cell, sigma_g2 in
# {0, 0.5}, 100 replicates each, SAME seeds, so every arm is paired with the
# exact CBF-LMM fit of the campaign and with the Score-LMM arm.
#
# All arms use the SAME stopping rule as CBF-LMM (profile-ML eBIC, gamma = 1,
# first candidate must pass, empty set allowed) so that the comparison isolates
# the kernel and the ranking, not the stopping rule.
#
# Arms
#   FK_refit  fixed regional kernel K = X X'/m built from ALL markers (candidates
#             and selected markers inside), delta re-estimated by REML at every
#             step under F_k = [1, X_S]; candidates ranked by the conditional
#             Q_jk^2; eBIC evaluated with the fixed kernel.
#             = the scheme of the multi-locus mixed model (Segura et al. 2012)
#               and of StepLMM (Li et al. 2017), restricted to the region.
#   FK_once   same kernel, delta estimated once under the intercept-only model
#             and held fixed along the path (EMMAX-type conditional scan).
#   FK_excl   kernel = all markers except the candidate, the selected markers
#             staying inside (MLMe-type exclusion, Listgarten et al. 2012,
#             without the path rebuild); delta re-estimated at every step on the
#             full kernel; Q_jk^2 ranking; eBIC with the fixed full kernel.
#   OLS_eBIC  no random effect; conditional t^2 ranking; OLS eBIC stopping.
#   OLS_Bonf  no random effect; forward selection while the best conditional
#             p-value is below 0.05/m (the significance-threshold logic of
#             conditional cis-eQTL analysis, QTLtools).
#
# Read from disk (not recomputed): CBF-LMM exact (results/bench_full_exact/
# 01_scaling_n and 02_scaling_rho, stored key MS_L_eBIC) and Score-LMM
# (results/bench_full_exact/40_score_ablation).
#
# Output: results/bench_full_exact/47_fixed_kernel_baselines/<cell>_sg<sg>_b<b>.rds
#         + fixed_kernel_baselines_summary.csv, fixed_kernel_baselines_paired.csv,
#         tab_fixed_kernel_baselines.tex
# Usage:  Rscript sim/bench_full/59_fixed_kernel_baselines.R [--cores 1]
#         (single-threaded by default; checkpointed per replicate, resumable)
# ==============================================================================

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R")
source("R/CBF_LMM_exact.R")

OUT_DIR <- "results/bench_full_exact/47_fixed_kernel_baselines"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default
}
N_CORES <- arg_val("--cores", 1L)
GAMMA   <- 1

# baseline engines (fixed-kernel stepwise arms, conditional OLS, metrics)
for (f in c("sim/bench_full/03_utils_fixed_kernel.R",
            "sim/bench_full/03_utils_fixed_kernel.R"))
  if (file.exists(f)) { source(f); break }
stopifnot(exists("stepwise_baseline"), exists("ARMS"), exists("metr"))

one_rep <- function(cell, sg, b) {
  ck <- file.path(OUT_DIR, sprintf("%s_sg%.1f_b%03d.rds", cell, sg, b))
  if (file.exists(ck) && file.size(ck) > 0) return("cached")
  if (cell == "anchor") {
    rho  <- 0.95
    seed <- 20260425L + 1000L * (b - 1L) + 1000L + as.integer(round(1000 * sg))
  } else {
    rho  <- 0.98
    seed <- 20260425L + 1000L * (b - 1L) +
            as.integer(round(1000 * rho)) + as.integer(round(100 * sg))
  }
  d <- gen_dataset(n = 1000L, m = ANCHOR$m, rho = rho,
                   K_true = ANCHOR$K_true, beta_true = ANCHOR$beta_true,
                   sigma_g2 = sg, block_size = ANCHOR$block_size, seed = seed)
  res <- run_baseline_arms(d$y, d$X, d$truth, K_max = ANCHOR$K_max, gamma = GAMMA)
  saveRDS(list(cell = cell, sg = sg, b = b, truth = d$truth, arms = res), ck)
  "done"
}

grid <- expand.grid(cell = c("anchor", "rho098"), sg = c(0, 0.5), b = 1:100,
                    stringsAsFactors = FALSE)
SUMMARY_ONLY <- "--summary_only" %in% args     # summarize the replicates done so far
message(sprintf("fixed-kernel baselines: %d replicates on %d core(s)%s", nrow(grid), N_CORES,
                if (SUMMARY_ONLY) " [summary only]" else ""))
runner <- function(i) tryCatch(one_rep(grid$cell[i], grid$sg[i], grid$b[i]),
  error = function(e) { message(sprintf("FAIL %s sg%.1f b%d: %s", grid$cell[i],
    grid$sg[i], grid$b[i], conditionMessage(e))); "fail" })
status <- if (SUMMARY_ONLY) {
  character(0)
} else if (N_CORES > 1L) {
  unlist(mclapply(seq_len(nrow(grid)), runner, mc.cores = N_CORES, mc.preschedule = FALSE))
} else {
  vapply(seq_len(nrow(grid)), function(i) {
    r <- runner(i); if (i %% 20 == 0) message(sprintf("  %d/%d", i, nrow(grid))); r },
    character(1))
}
message("replicates done: ", sum(status == "done"), " new, ", sum(status == "cached"),
        " cached, ", sum(status == "fail"), " failed")

# ── summary: arms + CBF-LMM (campaign) + Score-LMM (ablation), same datasets ──
read_cbf <- function(cell, sg, b) {
  f <- if (cell == "anchor")
         sprintf("results/bench_full_exact/01_scaling_n/n1000_sg%.1f_b%02d.rds", sg, b)
       else sprintf("results/bench_full_exact/02_scaling_rho/rho0.98_sg%.1f_b%02d.rds", sg, b)
  if (!file.exists(f)) return(NULL)
  x <- readRDS(f); idx <- x$results$MS_L_eBIC$indices
  c(list(arm = "CBF_LMM", indices = idx), as.list(metr(idx, x$truth)))
}
read_score <- function(cell, sg, b) {
  f <- sprintf("results/bench_full_exact/40_score_ablation/%s_sg%.1f_b%03d.rds", cell, sg, b)
  if (!file.exists(f)) return(NULL)
  s <- readRDS(f)
  # the ablation file stores the indices; truth from the paired payload
  f1 <- if (s$precision + s$recall > 0) 2 * s$precision * s$recall / (s$precision + s$recall) else 0
  list(arm = "Score_LMM", indices = s$indices, K_hat = s$K_hat, tp = s$tp,
       precision = s$precision, recall = s$recall, f1 = f1)
}

rows <- list(); pairs <- list()
for (f in list.files(OUT_DIR, pattern = "^(anchor|rho098)_sg.*_b[0-9]+[.]rds$", full.names = TRUE)) {
  r <- readRDS(f); cb <- read_cbf(r$cell, r$sg, r$b); sc <- read_score(r$cell, r$sg, r$b)
  arms <- c(r$arms, list(CBF_LMM = cb, Score_LMM = sc))
  for (a in names(arms)) { x <- arms[[a]]; if (is.null(x)) next
    rows[[length(rows) + 1]] <- data.frame(cell = r$cell, sg = r$sg, b = r$b, arm = a,
      K_hat = x$K_hat, precision = x$precision, recall = x$recall, f1 = x$f1,
      same_set_as_CBF = if (!is.null(cb)) setequal(x$indices, cb$indices) else NA,
      elapsed = if (!is.null(x$elapsed)) x$elapsed else NA_real_) }
}
R <- do.call(rbind, rows)
agg <- aggregate(cbind(K_hat, precision, recall, f1, same_set_as_CBF, elapsed) ~ cell + sg + arm,
                 R, function(v) mean(v, na.rm = TRUE), na.action = na.pass)   # CBF/Score rows have no elapsed
arm_order <- c("CBF_LMM", "Score_LMM", "FK_excl", "FK_refit", "FK_once", "OLS_eBIC", "OLS_Bonf")
agg$arm <- factor(agg$arm, levels = arm_order); agg <- agg[order(agg$cell, agg$sg, agg$arm), ]
options(width = 200); cat("\n════ means per cell and arm ════\n"); print(agg, digits = 3, row.names = FALSE)
write.csv(agg, file.path(OUT_DIR, "fixed_kernel_baselines_summary.csv"), row.names = FALSE)

# paired differences in F1 against CBF-LMM (same replicate), with SE
cbf <- R[R$arm == "CBF_LMM", c("cell", "sg", "b", "f1", "K_hat")]
names(cbf)[4:5] <- c("f1_cbf", "K_cbf")
P <- merge(R[R$arm != "CBF_LMM", ], cbf, by = c("cell", "sg", "b"))
P$d_f1 <- P$f1_cbf - P$f1; P$d_K <- P$K_cbf - P$K_hat
pd <- aggregate(cbind(d_f1, d_K) ~ cell + sg + arm, P, function(v) c(mean = mean(v), se = sd(v) / sqrt(length(v))))
pd <- do.call(data.frame, pd)
pd$arm <- factor(pd$arm, levels = arm_order); pd <- pd[order(pd$cell, pd$sg, pd$arm), ]
cat("\n════ paired differences CBF-LMM minus arm (mean, SE) ════\n"); print(pd, digits = 3, row.names = FALSE)
write.csv(pd, file.path(OUT_DIR, "fixed_kernel_baselines_paired.csv"), row.names = FALSE)

# LaTeX table in the style of tab_score_ablation
lab <- c(CBF_LMM = "\\textsc{CBF-LMM} (candidate-specific kernel, Bayes factor)",
         Score_LMM = "Score arm (candidate-specific kernel, $Q_{jk}^2$)",
         FK_excl = "Fixed kernel, candidate excluded, no path rebuild ($Q_{jk}^2$)",
         FK_refit = "Fixed kernel, $\\delta$ re-estimated each step ($Q_{jk}^2$)",
         FK_once = "Fixed kernel, $\\delta$ estimated once ($Q_{jk}^2$)",
         OLS_eBIC = "Conditional OLS, eBIC stopping",
         OLS_Bonf = "Conditional OLS, Bonferroni stopping")
cells <- list(c("anchor", 0, "reference, $\\sigma_g^2=0$"), c("anchor", 0.5, "reference, $\\sigma_g^2=0.5$"),
              c("rho098", 0, "$\\rho=0.98$, $\\sigma_g^2=0$"), c("rho098", 0.5, "$\\rho=0.98$, $\\sigma_g^2=0.5$"))
tex <- c("% AUTO-GENERATED by 59_fixed_kernel_baselines.R", "\\begin{tabular}{llrrrrr}", "\\toprule",
         "Configuration & Procedure & $\\overline{F_1}$ & Precision & Recall & $\\overline{\\hat K}$ & Same set \\\\", "\\midrule")
for (ce in cells) {
  sub <- agg[agg$cell == ce[1] & abs(agg$sg - as.numeric(ce[2])) < 1e-9, ]
  first <- TRUE
  for (a in arm_order) { s <- sub[sub$arm == a, ]; if (!nrow(s)) next
    same <- if (a == "CBF_LMM") "" else sprintf("$%.2f$", s$same_set_as_CBF)
    tex <- c(tex, sprintf("%s & %s & $%.3f$ & $%.3f$ & $%.3f$ & $%.1f$ & %s \\\\",
      if (first) sprintf("\\multirow{%d}{*}{%s}", nrow(sub), ce[3]) else "", lab[[a]],
      s$f1, s$precision, s$recall, s$K_hat, same)); first <- FALSE }
  tex <- c(tex, "\\midrule")
}
tex[length(tex)] <- "\\bottomrule"; tex <- c(tex, "\\end{tabular}")
writeLines(tex, file.path(OUT_DIR, "tab_fixed_kernel_baselines.tex"))
message("done.")
