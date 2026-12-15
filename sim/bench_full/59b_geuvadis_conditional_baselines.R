# ==============================================================================
# 59b_geuvadis_conditional_baselines.R
#
# GEUVADIS cis-eQTL illustration: the conditional-analysis baselines that the
# manuscript lacked, on the same eight genes, individuals (n = 358), cis-windows
# and standardized inputs as 45_exact_geuvadis.R.
#   OLS_perm   forward-backward stepwise conditional regression with a per-gene
#              permutation threshold (the logic of the conditional pass of
#              QTLtools, Delaneau et al. 2017): 1000 permutations of the
#              expression vector give the null distribution of the smallest
#              cis p-value, the nominal threshold is its 5th percentile
#              (gene-level alpha = 0.05), the forward pass adds the best
#              conditional variant while its p-value is below the threshold,
#              the backward pass drops variants whose conditional p-value given
#              the others exceeds it.
#   OLS_eBIC   conditional OLS with the profile-ML eBIC of CBF-LMM (gamma = 1).
#   FK_refit   fixed regional kernel XX'/m (candidates inside), REML delta at
#              every step, Q^2 ranking, eBIC stopping (MLMM / StepLMM scheme).
#   FK_excl    candidate excluded from the fixed kernel, no path rebuild
#              (MLMe-type), same ranking and stopping.
# CBF-LMM rows are read from results/bench_full_exact/26_geuvadis/<gene>.rds.
# Each arm reports K_hat and the r^2 between its best selected variant and the
# published lead (same concordance measure as Table geuvadis).
#
# Output: results/bench_full_exact/48_geuvadis_baselines/<gene>.rds,
#         geuvadis_baselines_summary.csv
# Usage:  Rscript sim/bench_full/59b_geuvadis_conditional_baselines.R
# ==============================================================================

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
source("sim/bench_full/00_config.R")
source("R/CBF_LMM_exact.R")
# baseline engines (shared with 59_fixed_kernel_baselines.R)
for (f in c("sim/bench_full/03_utils_fixed_kernel.R",
            "sim/bench_full/03_utils_fixed_kernel.R"))
  if (file.exists(f)) { source(f); break }
stopifnot(exists("stepwise_baseline"))

D       <- "data/geuvadis"
LOC_DIR <- file.path(D, "loci")
## Phenotype: "raw" = standardized PEER-normalized expression; "adjusted" (CBF_GEU_PHENO=adjusted) =
## rank-based inverse normal transform, then residuals on sex and subpopulation. Outputs get the suffix _adj.
PHENO <- Sys.getenv("CBF_GEU_PHENO", "raw"); SFX <- if (PHENO == "adjusted") "_adj" else ""
geu_y <- function(e, ids) { e <- as.numeric(e); if (PHENO != "adjusted") return(as.numeric(scale(e)))
  cv <- read.csv("data/geuvadis/geuvadis_covariates.csv"); cv <- cv[match(ids, cv$sample), ]; stopifnot(!anyNA(cv$sex), !anyNA(cv$ancestry))
  z <- qnorm((rank(e) - 0.375) / (length(e) + 0.25)); as.numeric(scale(resid(lm(z ~ sex + ancestry, data = cv)))) }
IN_DIR  <- paste0("results/bench_full_exact/26_geuvadis", SFX)
OUT_DIR <- paste0("results/bench_full_exact/48_geuvadis_baselines", SFX)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
SAMP    <- file.path(D, "geuvadis_eur_overlap.txt")
EXPR_GZ <- file.path(D, "GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz")
N_PERM  <- 1000L; ALPHA_GENE <- 0.05; SEED <- 20260927L

GENES <- data.frame(
  gene   = c("ENSG00000164308.12", "ENSG00000197728.5", "ENSG00000166750.4",
             "ENSG00000203875.4",  "ENSG00000198468.2", "ENSG00000124587.9",
             "ENSG00000230658.1",  "ENSG00000174652.12"),
  symbol = c("ERAP2", "RPS26", "SLFN5", "SNHG5", "FLVCR1-AS1(1q32)",
             "PEX6-region", "TRA2A-AS(7p15)", "ZNF266"),
  lead_pos = c(96252589L, 56401085L, 33571546L, 86387888L,
               213049214L, 42944850L, 23143113L, 9544276L),
  stringsAsFactors = FALSE)

hdr <- strsplit(readLines(gzfile(EXPR_GZ), n = 1L), "\t")[[1]]
expr_rows <- list()
con <- gzfile(EXPR_GZ); open(con); readLines(con, n = 1L)
while (length(l <- readLines(con, n = 4000L))) {
  for (g in GENES$gene) {
    hit <- grep(paste0("^", g, "\t"), l)
    if (length(hit)) expr_rows[[g]] <- strsplit(l[hit[1]], "\t")[[1]]
  }
  if (length(expr_rows) == nrow(GENES)) break
}
close(con)
stopifnot(length(expr_rows) == nrow(GENES))
gt2d <- function(v) { d <- integer(length(v))
  d[v %in% c("0|1", "1|0", "0/1", "1/0")] <- 1L
  d[v %in% c("1|1", "1/1")] <- 2L; d }
ord <- readLines(SAMP)

# ── QTLtools-like conditional pass (OLS, permutation threshold) ───────────────
marginal_pmin <- function(X, y) {           # smallest cis p-value, all markers
  n <- length(y); yc <- y - mean(y)
  r <- as.numeric(crossprod(X, yc)) / sqrt(colSums(X^2) * sum(yc^2))
  t2 <- (n - 2) * r^2 / pmax(1 - r^2, 1e-300)
  min(pf(t2, 1, n - 2, lower.tail = FALSE))
}
cond_p_all <- function(X, y, F_k) {         # conditional partial-F p-values
  n <- length(y); k <- ncol(F_k)
  Q <- qr(F_k); ry <- qr.resid(Q, y); RX <- qr.resid(Q, X)
  D <- colSums(RX^2); u <- as.numeric(crossprod(RX, ry)); RSS0 <- sum(ry^2)
  RSS1 <- pmax(RSS0 - u^2 / pmax(D, 1e-300), 1e-300)
  Fst <- (RSS0 - RSS1) / (RSS1 / (n - k - 1))
  pf(Fst, 1, n - k - 1, lower.tail = FALSE)
}
ols_perm_stepwise <- function(y, X, K_max = 10L, n_perm = N_PERM, alpha = ALPHA_GENE, seed = SEED) {
  n <- length(y); m <- ncol(X); a_n <- matrix(1, n, 1L); t0 <- Sys.time()
  set.seed(seed)
  pmins <- vapply(seq_len(n_perm), function(b) marginal_pmin(X, y[sample.int(n)]), numeric(1))
  thr <- as.numeric(quantile(pmins, alpha))
  selected <- integer(0); remaining <- seq_len(m)
  for (k_step in seq_len(K_max)) {                                  # forward
    F_k <- if (length(selected)) cbind(a_n, X[, selected, drop = FALSE]) else a_n
    p <- cond_p_all(X[, remaining, drop = FALSE], y, F_k)
    j <- which.min(p); if (p[j] > thr) break
    selected <- c(selected, remaining[j]); remaining <- remaining[-j]
  }
  repeat {                                                          # backward
    if (length(selected) <= 1L) break
    pk <- vapply(seq_along(selected), function(i) {
      F_o <- cbind(a_n, X[, selected[-i], drop = FALSE])
      cond_p_all(X[, selected[i], drop = FALSE], y, F_o) }, numeric(1))
    if (max(pk) <= thr) break
    selected <- selected[-which.max(pk)]
  }
  list(indices = selected, K_hat = length(selected), threshold = thr,
       elapsed = as.numeric(Sys.time() - t0, units = "secs"))
}

rows <- list()
for (i in seq_len(nrow(GENES))) {
  g <- GENES[i, ]; tag <- sub("\\..*$", "", g$gene)
  ck <- file.path(OUT_DIR, paste0(tag, ".rds"))
  if (file.exists(ck)) { cat("[cached]", g$symbol, "\n"); rows[[tag]] <- readRDS(ck)$summary; next }
  sp  <- strsplit(readLines(file.path(LOC_DIR, paste0(tag, ".gt"))), "\t", fixed = TRUE)
  pos <- as.integer(vapply(sp, `[`, "", 1L))
  G   <- vapply(sp, function(r) gt2d(r[-1L]), integer(length(ord)))
  maf <- colMeans(G) / 2; maf <- pmin(maf, 1 - maf)
  keep <- maf >= 0.05 & apply(G, 2, sd) > 0
  G <- G[, keep, drop = FALSE]; pos <- pos[keep]
  j_lead <- match(g$lead_pos, pos)
  y_row <- expr_rows[[g$gene]]
  expr  <- as.numeric(y_row[-(1:4)]); names(expr) <- hdr[-(1:4)]
  y <- geu_y(expr[ord], ord)
  X <- scale(G); X[!is.finite(X)] <- 0
  orig <- readRDS(file.path(IN_DIR, paste0(tag, ".rds")))
  stopifnot(identical(orig$j_lead, j_lead))
  g_lead <- if (!is.na(j_lead)) G[, j_lead] else NULL
  r2best <- function(idx) if (length(idx) && !is.null(g_lead))
    max(vapply(idx, function(s) cor(G[, s], g_lead)^2, numeric(1))) else NA_real_

  eig <- eigen(tcrossprod(X), symmetric = TRUE)
  fits <- list(
    OLS_perm = ols_perm_stepwise(y, X, K_max = ANCHOR$K_max),
    OLS_eBIC = stepwise_baseline(y, X, kernel = "none", stop = "ebic", K_max = ANCHOR$K_max),
    FK_refit = stepwise_baseline(y, X, kernel = "fixed", delta_mode = "refit", stop = "ebic",
                                 K_max = ANCHOR$K_max, eig = eig),
    FK_excl  = stepwise_baseline(y, X, kernel = "excl", delta_mode = "refit", stop = "ebic",
                                 K_max = ANCHOR$K_max, eig = eig))
  cbf_idx <- orig$indices$MS_L_eBIC
  summ <- rbind(
    data.frame(gene = g$symbol, tag = tag, method = "CBF_LMM", K_hat = length(cbf_idx),
               r2_lead = r2best(cbf_idx), threshold = NA_real_, elapsed = NA_real_,
               same_set_as_CBF = TRUE, n = nrow(G), m = ncol(G)),
    do.call(rbind, lapply(names(fits), function(a) { f <- fits[[a]]
      data.frame(gene = g$symbol, tag = tag, method = a, K_hat = f$K_hat,
                 r2_lead = r2best(f$indices),
                 threshold = if (!is.null(f$threshold)) f$threshold else NA_real_,
                 elapsed = f$elapsed, same_set_as_CBF = setequal(f$indices, cbf_idx),
                 n = nrow(G), m = ncol(G)) })))
  idx <- c(list(CBF_LMM = cbf_idx), lapply(fits, `[[`, "indices"))
  saveRDS(list(summary = summ, indices = idx, pos = pos, j_lead = j_lead), ck)
  rows[[tag]] <- summ
  cat(sprintf("[done] %-16s CBF K=%d | OLS_perm K=%d (thr %.1e) | OLS_eBIC K=%d | FK_refit K=%d | FK_excl K=%d\n",
              g$symbol, length(cbf_idx), fits$OLS_perm$K_hat, fits$OLS_perm$threshold,
              fits$OLS_eBIC$K_hat, fits$FK_refit$K_hat, fits$FK_excl$K_hat))
}
S <- do.call(rbind, rows)
write.csv(S, file.path(OUT_DIR, "geuvadis_baselines_summary.csv"), row.names = FALSE)
options(width = 200); print(S[, c("gene", "method", "K_hat", "r2_lead", "same_set_as_CBF")], digits = 3, row.names = FALSE)

# ── LaTeX table: K_hat and r^2 to the published lead, per gene and procedure ──
meth <- c(CBF_LMM = "\\textsc{CBF-LMM}", FK_refit = "Fixed kernel, $\\delta$ refit",
          FK_excl = "Fixed kernel, candidate excluded", OLS_eBIC = "Conditional OLS, eBIC",
          OLS_perm = "Conditional OLS, permutation threshold")
gene_lab <- c("ERAP2" = "\\textit{ERAP2}", "RPS26" = "\\textit{RPS26}", "SLFN5" = "\\textit{SLFN5}",
              "SNHG5" = "\\textit{SNHG5}", "FLVCR1-AS1(1q32)" = "\\textit{FLVCR1-AS1}",
              "PEX6-region" = "\\textit{PEX6} region", "TRA2A-AS(7p15)" = "\\textit{TRA2A} region",
              "ZNF266" = "\\textit{ZNF266}")
cell <- function(g, mth) {
  r <- S[S$gene == g & S$method == mth, ]
  if (!nrow(r)) return("---")
  if (r$K_hat == 0) return("---")
  v <- sprintf("%d (%.2f)", r$K_hat, r$r2_lead)
  if (mth != "CBF_LMM" && isTRUE(r$same_set_as_CBF)) v <- paste0(v, "$^{=}$")
  v
}
tex <- c("% AUTO-GENERATED by 59b_geuvadis_conditional_baselines.R",
         "% cell = K_hat (r^2 between the best selected variant and the published lead);",
         "% = marks a selected set identical to that of CBF-LMM",
         paste0("\\begin{tabular}{l", paste(rep("c", length(meth)), collapse = ""), "}"), "\\toprule",
         paste0("Gene & ", paste(meth, collapse = " & "), " \\\\"), "\\midrule")
for (g in names(gene_lab)) if (g %in% S$gene)
  tex <- c(tex, paste0(gene_lab[[g]], " & ", paste(vapply(names(meth), function(mth) cell(g, mth), ""), collapse = " & "), " \\\\"))
tex <- c(tex, "\\bottomrule", "\\end{tabular}")
writeLines(tex, file.path(OUT_DIR, "tab_geuvadis_baselines.tex"))
cat("\n", paste(tex, collapse = "\n"), "\n")
message("done.")
