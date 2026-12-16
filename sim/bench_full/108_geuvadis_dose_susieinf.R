# ==============================================================================
# 108_geuvadis_dose_susieinf.R
# SuSiE-inf (Cui et al. 2024) on the replicates of 103_geuvadis_dose.R and on the replicates without
# background of 102_geuvadis_structured.R (regime "none").
#   Rscript sim/bench_full/108_geuvadis_dose_susieinf.R export   # writes genotypes and phenotypes
#   python3 sim/bench_full/108_run_susieinf.py <dir of susieinf.py> # fits SuSiE-inf
#   Rscript sim/bench_full/108_geuvadis_dose_susieinf.R score    # metrics and paired differences
# The phenotypes are regenerated with the seeds of 102 and 103 and the causal sets are checked against the stored ones.
# SuSiE-inf is read as SuSiE, by the lead variant of each 95% credible set (purity 0.5, L = 10).
# Output: results/bench_full_exact/69_geuvadis_dose_susieinf/
# ==============================================================================
source("sim/bench_full/02_utils_matching.R")
mode <- commandArgs(trailingOnly = TRUE)[1]; stopifnot(mode %in% c("export", "score"))
IN_DIR <- "results/bench_full_exact/68_geuvadis_dose"; IN0 <- "results/bench_full_exact/67_geuvadis_structured"; OUT_DIR <- "results/bench_full_exact/69_geuvadis_dose_susieinf"
EXP <- file.path(OUT_DIR, "export"); dir.create(EXP, recursive = TRUE, showWarnings = FALSE)
GEN <- readRDS("results/bench_full_exact/67_geuvadis_structured/pooled_genotypes.rds"); n <- length(attr(GEN, "samples"))
DOSE <- c(sg0.05 = 0.05, sg0.10 = 0.10, sg0.25 = 0.25, sg0.50 = 0.50); K_TRUE <- 3L; TAU <- 0.5; BETA <- c(0.7, 0.5, 0.4) * sqrt(503 / n)
rr <- function(X, a, b) crossprod(X[, a, drop = FALSE], X[, b, drop = FALSE]) / (nrow(X) - 1)
pick_causals <- function(X, K, seed, r_thr = 0.3) { set.seed(seed); m <- ncol(X); sel <- integer(0)
  while (length(sel) < K) { cand <- sample.int(m, 1L); if (!length(sel) || all(abs(rr(X, cand, sel)) < r_thr)) sel <- c(sel, cand) }; sel }
files <- list.files(IN_DIR, pattern = "_b[0-9]+\\.rds$"); B <- max(as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", files)))
B0 <- max(as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", list.files(IN0, pattern = "_none_b[0-9]+\\.rds$"))))
jobs <- rbind(expand.grid(regime = names(DOSE), b = seq_len(B), stringsAsFactors = FALSE), data.frame(regime = "none", b = seq_len(B0), stringsAsFactors = FALSE))
stored <- function(locus, rg, b) file.path(if (rg == "none") IN0 else IN_DIR, sprintf("%s_%s_b%03d.rds", locus, rg, b))

if (mode == "export") {
  for (locus in names(GEN)) { X <- scale(GEN[[locus]]$G); X[!is.finite(X)] <- 0
    Y <- vapply(seq_len(nrow(jobs)), function(i) { rg <- jobs$regime[i]; b <- jobs$b[i]; seed <- if (rg == "none") 20261207L + 1000L * b + 100000L * match(locus, names(GEN)) + 10L else 20261208L + 1000L * b + 100000L * match(locus, names(GEN))
      causal <- pick_causals(X, K_TRUE, seed); set.seed(seed + 7L)
      u <- if (rg == "none") rep(0, n) else { Z <- X[, -causal, drop = FALSE]; sqrt(DOSE[[rg]]) * as.numeric(Z %*% rnorm(ncol(Z), 0, sqrt(1 / ncol(Z)))) }
      st <- readRDS(stored(locus, rg, b)); stopifnot(identical(as.integer(st$causal), as.integer(causal)), abs(var(u) - st$var_u) < 1e-10)
      as.numeric(X[, causal] %*% BETA) + u + rnorm(n) }, numeric(n))
    writeBin(as.numeric(X), file.path(EXP, paste0(locus, "_X.bin")), size = 8L); writeBin(as.numeric(Y), file.path(EXP, paste0(locus, "_Y.bin")), size = 8L)
    write.csv(data.frame(locus = locus, n = n, m = ncol(X), jobs), file.path(EXP, paste0(locus, "_jobs.csv")), row.names = FALSE); cat("[exported]", locus, ncol(X), "\n") }
}

if (mode == "score") {
  S <- do.call(rbind, lapply(names(GEN), function(l) read.csv(file.path(OUT_DIR, paste0(l, "_susieinf.csv")), stringsAsFactors = FALSE)))
  XL <- lapply(GEN, function(g) { X <- scale(g$G); X[!is.finite(X)] <- 0; X })
  rows <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) { X <- XL[[S$locus[i]]]
    st <- readRDS(stored(S$locus[i], S$regime[i], S$b[i])); causal <- st$causal
    s <- if (is.na(S$cs_top[i]) || !nzchar(S$cs_top[i])) integer(0) else as.integer(strsplit(as.character(S$cs_top[i]), ";", fixed = TRUE)[[1]])
    mm <- if (length(s)) matching_metrics(seq_along(s), seq_along(causal), matrix(rr(X, s, causal), length(s)), TAU) else matching_metrics(integer(0), causal, NULL, TAU)
    old <- st$rows; g <- function(m) old$f1[old$method == m]
    data.frame(locus = S$locus[i], regime = S$regime[i], rep = S$b[i], K_hat = mm$K_hat, precision = mm$precision, recall = mm$recall, f1 = mm$f1,
               f1_cbf = g("NB_BF"), f1_susie = g("SuSiE_cs_top"), tausq = S$tausq[i], sigmasq = S$sigmasq[i], converged = S$converged[i]) }))
  write.csv(rows, file.path(OUT_DIR, "geuvadis_dose_susieinf_raw.csv"), row.names = FALSE); se <- function(v) sd(v) / sqrt(length(v))
  agg <- do.call(rbind, lapply(split(rows, rows$regime), function(d) data.frame(regime = d$regime[1], n = nrow(d), K_hat = mean(d$K_hat), precision = mean(d$precision),
    recall = mean(d$recall), f1 = mean(d$f1), f1_se = se(d$f1), cbf_minus_inf = mean(d$f1_cbf - d$f1), se_cbf = se(d$f1_cbf - d$f1),
    inf_minus_susie = mean(d$f1 - d$f1_susie), se_susie = se(d$f1 - d$f1_susie), converged = mean(d$converged == "True" | d$converged == TRUE))))
  write.csv(agg, file.path(OUT_DIR, "geuvadis_dose_susieinf_summary.csv"), row.names = FALSE); options(width = 200); print(agg, digits = 3, row.names = FALSE)
  d <- rows[rows$regime == "sg0.50", ]; cat("per-window paired difference CBF-LMM minus SuSiE-inf at 0.50:\n"); print(round(tapply(d$f1_cbf - d$f1, d$locus, mean), 3))
}
