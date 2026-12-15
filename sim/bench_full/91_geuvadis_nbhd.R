# ==============================================================================
# 91_geuvadis_nbhd.R
# Leave-neighbourhood-out mixed-model selection (04_utils_lno_kernel.R) on the
# eight GEUVADIS loci, inputs as in 59b_geuvadis_conditional_baselines.R, whose
# stored selections are carried over. Primary thr = 0.25, top_c = 30, with
# thr in {0.1, 0.5} and top_c = 100 as sensitivity.
# Output: results/bench_full_exact/60_geuvadis_nbhd/geuvadis_nbhd_summary.csv
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
source("sim/bench_full/00_config.R"); source("R/CBF_LMM_nbhd.R")
ARM <- function(thr = 0.25, top_c = 30L, de = "marginal", rk = "bf", st = "same") list(thr = thr, top_c = top_c, de = de, rk = rk, st = st)
fit_arm <- function(a, y, X, eig, K_max = 10L) CBF_LMM_stepwise_nbhd(y, X, thr = a$thr, top_c = a$top_c, delta_eval = a$de, rank_by = a$rk, stop = a$st, K_max = K_max, eig = eig)
PRIMARY <- list(NB_BF = ARM(), NB_SC = ARM(de = "reml", rk = "score"))
SENSARMS <- list(NB_BF_t0.10 = ARM(thr = 0.10), NB_BF_t0.50 = ARM(thr = 0.50), NB_BF_top100 = ARM(top_c = 100L), NB_BF_path = ARM(st = "path"),
                 NB_SC_t0.10 = ARM(thr = 0.10, de = "reml", rk = "score"), NB_SC_t0.50 = ARM(thr = 0.50, de = "reml", rk = "score"))
D       <- "data/geuvadis"
LOC_DIR <- file.path(D, "loci")
IN_DIR  <- "results/bench_full_exact/26_geuvadis"
## Phenotype: "raw" = standardized PEER-normalized expression; "adjusted" (CBF_GEU_PHENO=adjusted) =
## rank-based inverse normal transform, then residuals on sex and subpopulation. Outputs get the suffix _adj.
PHENO <- Sys.getenv("CBF_GEU_PHENO", "raw"); SFX <- if (PHENO == "adjusted") "_adj" else ""
geu_y <- function(e, ids) { e <- as.numeric(e); if (PHENO != "adjusted") return(as.numeric(scale(e)))
  cv <- read.csv("data/geuvadis/geuvadis_covariates.csv"); cv <- cv[match(ids, cv$sample), ]; stopifnot(!anyNA(cv$sex), !anyNA(cv$ancestry))
  z <- qnorm((rank(e) - 0.375) / (length(e) + 0.25)); as.numeric(scale(resid(lm(z ~ sex + ancestry, data = cv)))) }
OUT_DIR <- paste0("results/bench_full_exact/60_geuvadis_nbhd", SFX); BASE_DIR <- paste0("results/bench_full_exact/48_geuvadis_baselines", SFX)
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

rows <- list()
for (i in seq_len(nrow(GENES))) {
  g <- GENES[i, ]; tag <- sub("\\..*$", "", g$gene)
  sp  <- strsplit(readLines(file.path(LOC_DIR, paste0(tag, ".gt"))), "\t", fixed = TRUE)
  pos <- as.integer(vapply(sp, `[`, "", 1L)); G <- vapply(sp, function(r) gt2d(r[-1L]), integer(length(ord)))
  maf <- colMeans(G) / 2; maf <- pmin(maf, 1 - maf); keep <- maf >= 0.05 & apply(G, 2, sd) > 0
  G <- G[, keep, drop = FALSE]; pos <- pos[keep]; j_lead <- match(g$lead_pos, pos)
  y_row <- expr_rows[[g$gene]]; expr <- as.numeric(y_row[-(1:4)]); names(expr) <- hdr[-(1:4)]
  y <- geu_y(expr[ord], ord); X <- scale(G); X[!is.finite(X)] <- 0
  base <- readRDS(file.path(BASE_DIR, paste0(tag, ".rds"))); stopifnot(identical(base$j_lead, j_lead))
  eig <- eigen(tcrossprod(X), symmetric = TRUE)
  fits <- lapply(c(PRIMARY, SENSARMS), function(a) fit_arm(a, y, X, eig, ANCHOR$K_max))
  idx <- c(lapply(fits, `[[`, "indices"), base$indices)
  r2m <- function(a, b) if (length(a) && length(b)) cor(G[, a, drop = FALSE], G[, b, drop = FALSE])^2 else matrix(NA, 0, 0)
  summ <- do.call(rbind, lapply(names(idx), function(a) data.frame(gene = g$symbol, method = a, K_hat = length(idx[[a]]),
    r2_lead = if (length(idx[[a]]) && !is.na(j_lead)) max(r2m(idx[[a]], j_lead)) else NA,
    same_as_BF = setequal(idx[[a]], idx$NB_BF),
    # each LNO variant matched (r2 >= 0.8) by a variant of this method, and conversely
    bf_tagged = if (length(idx$NB_BF) && length(idx[[a]])) mean(apply(r2m(idx$NB_BF, idx[[a]]), 1, max) >= 0.8) else NA,
    pos = paste(pos[idx[[a]]], collapse = ","), n = nrow(G), m = ncol(G))))
  saveRDS(list(summary = summ, indices = idx, paths = lapply(fits, `[[`, "path"), pos = pos), file.path(OUT_DIR, paste0(tag, ".rds")))
  rows[[tag]] <- summ; cat("[done]", g$symbol, "\n")
}
S <- do.call(rbind, rows); write.csv(S, file.path(OUT_DIR, "geuvadis_nbhd_summary.csv"), row.names = FALSE)
options(width = 220); print(S[, 1:6], digits = 3, row.names = FALSE)
