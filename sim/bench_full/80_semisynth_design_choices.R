# ==============================================================================
# 80_semisynth_design_choices.R
# Semi-synthetic 1000G benchmark, canonical datasets of 42_semisynth_matching.R
# (same seed formula; the causal set is checked against the stored payload).
# Adds, on each replicate, the fixed-kernel and least-squares stepwise arms of
# 03_utils_fixed_kernel.R and SuSiE under three decision rules (PIP > 0.5,
# PIP > 0.99, top-PIP variant of each 95% credible set), scored with the
# one-to-one LD-aware matching at |r| >= 0.5 (r^2 >= 0.25). CBF-LMM selections
# are read from results/bench_full_exact/42_semisynth_matching.
# Output: results/bench_full_exact/53_semisynth_design_choices/
# Usage:  Rscript sim/bench_full/80_semisynth_design_choices.R [--cores 2]
# Panels: LOCUS_CHR1 / LOCUS_CHR6 environment variables, else data/1000g/.
# ==============================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R")
source("sim/bench_full/02_utils_matching.R")
source("R/CBF_LMM_exact.R")
source("sim/bench_full/03_utils_fixed_kernel.R")
loadNamespace("susieR")
LOCI <- list(chr1 = Sys.getenv("LOCUS_CHR1", "data/1000g/locus_chr1_1000g.rds"),
             chr6 = Sys.getenv("LOCUS_CHR6", "data/1000g/locus_chr6_1000g.rds"))
stopifnot(all(file.exists(unlist(LOCI))))
BETA <- c(0.7, 0.5, 0.4); K_TRUE <- 3L; TAU <- 0.5
IN_DIR  <- "results/bench_full_exact/42_semisynth_matching"
OUT_DIR <- "results/bench_full_exact/53_semisynth_design_choices"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) { i <- match(flag, args)
  if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 2L)
pick_causals <- function(R, K, seed, r_thr = 0.3) {
  set.seed(seed); m <- nrow(R); sel <- integer(0)
  while (length(sel) < K) { cand <- sample.int(m, 1L)
    if (!length(sel) || all(abs(R[cand, sel]) < r_thr)) sel <- c(sel, cand) }
  sel }
make_y <- function(X, causal, beta, sigma_g2, seed) {
  set.seed(seed + 7L); n <- nrow(X)
  u <- if (sigma_g2 > 0) { nc <- setdiff(seq_len(ncol(X)), causal); Z <- X[, nc, drop = FALSE]
    as.numeric(Z %*% rnorm(ncol(Z), 0, sqrt(sigma_g2 / ncol(Z)))) } else rep(0, n)
  as.numeric(X[, causal] %*% beta) + u + rnorm(n) }
PAN <- lapply(names(LOCI), function(nm) { x <- readRDS(LOCI[[nm]]); X <- scale(x$G)
  X[!is.finite(X)] <- 0
  list(name = nm, X = X, R = x$R, eig = eigen(tcrossprod(X), symmetric = TRUE)) })
names(PAN) <- names(LOCI)
files <- list.files(IN_DIR, pattern = "^chr[16]_sg[0-9.]+_b[0-9]+\\.rds$")
one_file <- function(f) {
  out_fn <- file.path(OUT_DIR, f)
  if (file.exists(out_fn) && file.size(out_fn) > 0) return("cached")
  locus <- sub("_sg.*$", "", f)
  sg <- as.numeric(sub("^chr[16]_sg([0-9.]+)_b.*$", "\\1", f))
  b  <- as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", f))
  seed <- 20260620L + 1000L * b + as.integer(round(100 * sg)) +
          (if (locus == "chr6") 500000L else 0L)
  P <- PAN[[locus]]; causal <- pick_causals(P$R, K_TRUE, seed)
  old <- readRDS(file.path(IN_DIR, f)); stopifnot(identical(as.integer(old$causal), as.integer(causal)))
  y <- make_y(P$X, causal, BETA, sg, seed)
  sels <- list(CBF_LMM = old$indices$MS_L_eBIC)
  arms <- run_baseline_arms(y, P$X, causal, K_max = ANCHOR$K_max, eig = P$eig)
  for (a in names(arms)) sels[[a]] <- arms[[a]]$indices
  fit <- susieR::susie(P$X, y, L = ANCHOR$K_max, verbose = FALSE)
  pip <- as.numeric(fit$pip)
  cs  <- susieR::susie_get_cs(fit, X = P$X, coverage = 0.95)$cs
  sels$SuSiE_pip50 <- which(pip > 0.5); sels$SuSiE_pip99 <- which(pip > 0.99)
  sels$SuSiE_cs_top <- as.integer(unique(vapply(cs, function(s) s[which.max(pip[s])], integer(1))))
  stopifnot(setequal(sels$SuSiE_pip99, old$indices$SuSiE))
  rows <- do.call(rbind, lapply(names(sels), function(mn) {
    mm <- matching_metrics(sels[[mn]], causal, P$R, TAU)
    data.frame(method = mn, K_hat = mm$K_hat, precision = mm$precision, recall = mm$recall,
               f1 = mm$f1, same = setequal(sels[[mn]], sels$CBF_LMM)) }))
  rows$locus <- locus; rows$sigma_g2 <- sg; rows$rep <- b
  tagged <- function(s) any(abs(P$R[s, causal, drop = FALSE]) >= TAU)
  saveRDS(list(rows = rows, indices = sels, causal = causal, n_cs = length(cs), cs_sizes = lengths(cs),
               cs_tagging = sum(vapply(cs, tagged, logical(1))),
               causal_in_cs = sum(causal %in% unlist(cs))), out_fn)
  "done"
}
st <- unlist(mclapply(files, function(f) tryCatch(one_file(f), error = function(e) {
  message("FAIL ", f, ": ", conditionMessage(e)); "fail" }), mc.cores = N_CORES, mc.preschedule = FALSE))
print(table(st))
fs <- list.files(OUT_DIR, pattern = "^chr.*rds$", full.names = TRUE)
L <- lapply(fs, readRDS); res <- do.call(rbind, lapply(L, `[[`, "rows"))
cb <- res[res$method == "CBF_LMM", c("locus", "sigma_g2", "rep", "f1")]; names(cb)[4] <- "f1_cbf"
res <- merge(res, cb); res$d_f1 <- res$f1 - res$f1_cbf
agg <- do.call(data.frame, aggregate(cbind(K_hat, precision, recall, f1, same, d_f1) ~ method + sigma_g2, res,
        function(v) c(mean = mean(v), se = sd(v) / sqrt(length(v)))))
options(width = 220); print(agg, digits = 3, row.names = FALSE)
write.csv(agg, file.path(OUT_DIR, "semisynth_design_choices_summary.csv"), row.names = FALSE)
csd <- do.call(rbind, lapply(L, function(r) data.frame(sigma_g2 = r$rows$sigma_g2[1], n_cs = r$n_cs,
  cs_size = if (r$n_cs) median(r$cs_sizes) else NA, cs_tagging = r$cs_tagging, causal_in_cs = r$causal_in_cs)))
cs_agg <- aggregate(cbind(n_cs, cs_tagging, causal_in_cs) ~ sigma_g2, csd, mean)
cs_agg$median_cs_size <- tapply(csd$cs_size, csd$sigma_g2, median, na.rm = TRUE)
print(cs_agg, digits = 3); write.csv(cs_agg, file.path(OUT_DIR, "semisynth_cs_summary.csv"), row.names = FALSE)
