#!/usr/bin/env Rscript
# 106_mcmc_stability_table.R
# Chain-length control table for BayesB and BayesR (tab_mcmc_stability.tex),
# built from the per-dataset checkpoints written by 44_mcmc_stability.R.
#
# Usage:  Rscript sim/bench_full/106_mcmc_stability_table.R
# Output: tab_mcmc_stability.tex in results/tables or in $CBF_TABLE_DIR.
RT <- "results/bench_full_exact/44_mcmc_stability"
TD <- Sys.getenv("CBF_TABLE_DIR", "results/tables"); dir.create(TD, recursive = TRUE, showWarnings = FALSE)
fs <- list.files(RT, pattern = "^sg.*rds$", full.names = TRUE)
stopifnot(length(fs) > 0)
res <- do.call(rbind, lapply(fs, readRDS))
cols <- c("pip_cor", "topK_overlap", "K_short", "K_long", "sel_jaccard", "f1_short", "f1_long")
agg <- aggregate(res[, cols], res[, c("method", "sigma_g2")], mean)
agg <- agg[order(agg$method, agg$sigma_g2), ]
fmt <- function(x, d) sprintf(paste0("$%.", d, "f$"), x)
rows <- sprintf("%s & $%s$ & %s & %s & %s & %s & %s & %s & %s \\\\",
                agg$method, as.character(agg$sigma_g2), fmt(agg$pip_cor, 2), fmt(agg$topK_overlap, 2),
                fmt(agg$K_short, 1), fmt(agg$K_long, 1), fmt(agg$sel_jaccard, 2),
                fmt(agg$f1_short, 3), fmt(agg$f1_long, 3))
writeLines(c("\\begin{tabular}{l c rrrrrrr}", "\\toprule",
  "Method & $\\sigma_g^2$ & PIP corr. & Top-$K^\\star$ ov. & $\\widehat K_{2\\mathrm k}$ & $\\widehat K_{10\\mathrm k}$ & Jaccard & $F_1^{(2\\mathrm k)}$ & $F_1^{(10\\mathrm k)}$ \\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}"), file.path(TD, "tab_mcmc_stability.tex"))
message(sprintf("106: %d datasets per method and regime, table written to %s",
                nrow(res) / nrow(agg), file.path(TD, "tab_mcmc_stability.tex")))
