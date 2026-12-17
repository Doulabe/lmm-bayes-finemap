# ==============================================================================
# 100_semisynth_t1_same.R  (derived from 89_semisynth_nbhd.R)
# Ablation: candidate-only background (t > 1) with the common-kernel stopping rule ("same") and with path stopping,
# both with c_max = 30, on the 50 first replicates per panel and regime -> 65_semisynth_t1_same/
# CBF-LMM with leave-neighbourhood-out kernel (R/CBF_LMM_nbhd.R) on the
# semi-synthetic 1000G datasets of 80_semisynth_design_choices.R, whose stored
# selections (CBF-LMM, fixed-kernel arms, least squares, SuSiE rules) are
# carried over for paired comparison.
# Primary: NB_BF (Bayes factor, marginalised ratio) and NB_SC (REML ratio, score), t = 0.25, c_max = 30
# --sens : thresholds 0.10 / 0.50 for both, c_max = 100 and path stopping for NB_BF,
#          first 50 replicates per panel and regime -> 58_semisynth_nbhd_sens/
# Usage:  Rscript sim/bench_full/100_semisynth_t1_same.R [--cores 4]
# Panels: LOCUS_CHR1 / LOCUS_CHR6 environment variables, else data/1000g/.
# ==============================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R"); source("sim/bench_full/02_utils_matching.R")
source("R/CBF_LMM_nbhd.R")
ARM <- function(thr = 0.25, top_c = 30L, de = "marginal", rk = "bf", st = "same") list(thr = thr, top_c = top_c, de = de, rk = rk, st = st)
fit_arm <- function(a, y, X, eig, K_max = 10L) CBF_LMM_stepwise_nbhd(y, X, thr = a$thr, top_c = a$top_c, delta_eval = a$de, rank_by = a$rk, stop = a$st, K_max = K_max, eig = eig)
PRIMARY <- list(NB_BF = ARM(), NB_SC = ARM(de = "reml", rk = "score"))
SENSARMS <- list(T1_same = ARM(thr = 2), T1_path = ARM(thr = 2, st = "path"), T0.75_same = ARM(thr = 0.75))
LOCI <- list(chr1 = Sys.getenv("LOCUS_CHR1", "data/1000g/locus_chr1_1000g.rds"), chr6 = Sys.getenv("LOCUS_CHR6", "data/1000g/locus_chr6_1000g.rds")); stopifnot(all(file.exists(unlist(LOCI))))
BETA <- c(0.7, 0.5, 0.4); TAU <- 0.5
args <- commandArgs(trailingOnly = TRUE); SENS <- TRUE
arg_val <- function(flag, default) { i <- match(flag, args); if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 4L)
IN_DIR <- "results/bench_full_exact/53_semisynth_design_choices"
OUT_DIR <- if (SENS) "results/bench_full_exact/65_semisynth_t1_same" else "results/bench_full_exact/58_semisynth_nbhd"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
CFG <- if (SENS) SENSARMS else PRIMARY
make_y <- function(X, causal, beta, sigma_g2, seed) { set.seed(seed + 7L); n <- nrow(X)
  u <- if (sigma_g2 > 0) { nc <- setdiff(seq_len(ncol(X)), causal); Z <- X[, nc, drop = FALSE]
    as.numeric(Z %*% rnorm(ncol(Z), 0, sqrt(sigma_g2 / ncol(Z)))) } else rep(0, n)
  as.numeric(X[, causal] %*% beta) + u + rnorm(n) }
PAN <- lapply(LOCI, function(f) { x <- readRDS(f); X <- scale(x$G); X[!is.finite(X)] <- 0
  list(X = X, R = x$R, eig = eigen(tcrossprod(X), symmetric = TRUE)) })
files <- list.files(IN_DIR, pattern = "^chr[16]_sg[0-9.]+_b[0-9]+\\.rds$")
if (SENS) files <- files[as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", files)) <= 50L]
one_file <- function(f) { out_fn <- file.path(OUT_DIR, f)
  if (file.exists(out_fn) && file.size(out_fn) > 0) return("cached")
  locus <- sub("_sg.*$", "", f); sg <- as.numeric(sub("^chr[16]_sg([0-9.]+)_b.*$", "\\1", f)); b <- as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", f))
  seed <- 20260620L + 1000L * b + as.integer(round(100 * sg)) + (if (locus == "chr6") 500000L else 0L)
  P <- PAN[[locus]]; old <- readRDS(file.path(IN_DIR, f)); causal <- old$causal
  y <- make_y(P$X, causal, BETA, sg, seed); t0 <- proc.time()[3]
  fits <- lapply(CFG, function(a) fit_arm(a, y, P$X, P$eig))
  sec <- as.numeric(proc.time()[3] - t0); sels <- c(lapply(fits, `[[`, "indices"), old$indices)
  rows <- do.call(rbind, lapply(names(sels), function(mn) { mm <- matching_metrics(sels[[mn]], causal, P$R, TAU)
    data.frame(method = mn, K_hat = mm$K_hat, precision = mm$precision, recall = mm$recall, f1 = mm$f1) }))
  rows$locus <- locus; rows$sigma_g2 <- sg; rows$rep <- b
  saveRDS(list(rows = rows, indices = sels, paths = lapply(fits, `[[`, "path"), causal = causal, sec = sec), out_fn); "done" }
st <- unlist(mclapply(files, function(f) tryCatch(one_file(f), error = function(e) { message("FAIL ", f, ": ", conditionMessage(e)); "fail" }),
                      mc.cores = N_CORES, mc.preschedule = FALSE)); print(table(st))
L <- lapply(list.files(OUT_DIR, pattern = "^chr.*rds$", full.names = TRUE), readRDS); res <- do.call(rbind, lapply(L, `[[`, "rows"))
cat("replicates:", length(L), " median seconds:", median(sapply(L, `[[`, "sec")), "\n")
write.csv(res, file.path(OUT_DIR, "nbhd_raw.csv"), row.names = FALSE)
se <- function(v) sd(v) / sqrt(length(v)); ref <- names(CFG)[1]
agg <- do.call(data.frame, aggregate(cbind(K_hat, precision, recall, f1) ~ method + sigma_g2, res, function(v) c(mean = mean(v), se = se(v))))
byl <- aggregate(cbind(K_hat, precision, recall, f1) ~ method + locus + sigma_g2, res, mean)
cb <- res[res$method == ref, c("locus", "sigma_g2", "rep", "f1")]; names(cb)[4] <- "f0"; r <- merge(res, cb); r$d <- r$f1 - r$f0
dd <- do.call(data.frame, aggregate(d ~ method + sigma_g2, r, function(v) c(mean = mean(v), se = se(v))))
agg <- merge(agg, dd); options(width = 220); print(agg[order(agg$sigma_g2, agg$method), ], digits = 3, row.names = FALSE); print(byl, digits = 3, row.names = FALSE)
write.csv(agg, file.path(OUT_DIR, "nbhd_summary.csv"), row.names = FALSE); write.csv(byl, file.path(OUT_DIR, "nbhd_by_locus.csv"), row.names = FALSE)
