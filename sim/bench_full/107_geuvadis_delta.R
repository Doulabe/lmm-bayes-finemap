# ==============================================================================
# 107_geuvadis_delta.R
# REML estimate of the variance ratio delta = sigma_beta^2 / sigma^2 at the eight
# GEUVADIS loci, under the accepted model of the primary procedure (fixed effects
# S selected at thr = 0.25, kernel K(S) of the markers outside N_t(S)) and under
# the model without fixed effects (kernel of all regional markers).
# Reads the selections stored by 91_geuvadis_nbhd.R.
# Output: results/bench_full_exact/60_geuvadis_nbhd<SFX>/geuvadis_delta.csv
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
THR <- 0.25
D       <- "data/geuvadis"
LOC_DIR <- file.path(D, "loci")
PHENO <- Sys.getenv("CBF_GEU_PHENO", "raw"); SFX <- if (PHENO == "adjusted") "_adj" else ""
geu_y <- function(e, ids) { e <- as.numeric(e); if (PHENO != "adjusted") return(as.numeric(scale(e)))
  cv <- read.csv("data/geuvadis/geuvadis_covariates.csv"); cv <- cv[match(ids, cv$sample), ]; stopifnot(!anyNA(cv$sex), !anyNA(cv$ancestry))
  z <- qnorm((rank(e) - 0.375) / (length(e) + 0.25)); as.numeric(scale(resid(lm(z ~ sex + ancestry, data = cv)))) }
OUT_DIR <- paste0("results/bench_full_exact/60_geuvadis_nbhd", SFX)
SAMP    <- file.path(D, "geuvadis_eur_overlap.txt")
EXPR_GZ <- file.path(D, "GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz")

GENES <- data.frame(
  gene   = c("ENSG00000164308.12", "ENSG00000197728.5", "ENSG00000166750.4",
             "ENSG00000203875.4",  "ENSG00000198468.2", "ENSG00000124587.9",
             "ENSG00000230658.1",  "ENSG00000174652.12"),
  symbol = c("ERAP2", "RPS26", "SLFN5", "SNHG5", "FLVCR1-AS1(1q32)",
             "PEX6-region", "TRA2A-AS(7p15)", "ZNF266"),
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

## restricted log-likelihood of delta (constants dropped) for y = F alpha + u + eps, u ~ N(0, sigma_b^2 K)
reml_fit <- function(y, Fm, K) {
  n <- length(y); k <- ncol(Fm); nu <- n - k
  e <- eigen(K, symmetric = TRUE); d <- pmax(e$values, 0); yt <- crossprod(e$vectors, y); Ft <- crossprod(e$vectors, Fm)
  ll <- function(delta) { w <- 1 / (1 + delta * d); A <- crossprod(Ft * w, Ft); b <- crossprod(Ft * w, yt)
    rss <- sum(w * yt^2) - sum(b * solve(A, b))
    -0.5 * (-sum(log(w)) + as.numeric(determinant(A)$modulus) + nu * log(rss / nu)) }
  f <- function(ld) ll(exp(ld))
  op <- optimize(f, c(log(1e-6), log(1e3)), maximum = TRUE); l0 <- ll(0)
  if (l0 >= op$objective) { dh <- 0; lmax <- l0 } else { dh <- exp(op$maximum); lmax <- op$objective }
  lrt <- max(0, 2 * (lmax - l0))
  ## profile-likelihood 95% bounds (drop of 1.92)
  g <- function(ld) f(ld) - (lmax - 1.92)
  lo <- if (dh == 0 || l0 >= lmax - 1.92) 0 else exp(uniroot(g, c(log(1e-8), log(dh)))$root)
  hi <- if (g(log(1e3)) > 0) Inf else exp(uniroot(g, c(log(max(dh, 1e-8)), log(1e3)))$root)
  c(delta = dh, lo = lo, hi = hi, lrt = lrt, p = if (lrt > 0) 0.5 * pchisq(lrt, 1, lower.tail = FALSE) else 1)
}

rows <- list()
for (i in seq_len(nrow(GENES))) {
  g <- GENES[i, ]; tag <- sub("\\..*$", "", g$gene)
  sp  <- strsplit(readLines(file.path(LOC_DIR, paste0(tag, ".gt"))), "\t", fixed = TRUE)
  pos <- as.integer(vapply(sp, `[`, "", 1L)); G <- vapply(sp, function(r) gt2d(r[-1L]), integer(length(ord)))
  maf <- colMeans(G) / 2; maf <- pmin(maf, 1 - maf); keep <- maf >= 0.05 & apply(G, 2, sd) > 0
  G <- G[, keep, drop = FALSE]; pos <- pos[keep]
  y_row <- expr_rows[[g$gene]]; expr <- as.numeric(y_row[-(1:4)]); names(expr) <- hdr[-(1:4)]
  y <- geu_y(expr[ord], ord); X <- scale(G); X[!is.finite(X)] <- 0; n <- nrow(X); m <- ncol(X)
  res <- readRDS(file.path(OUT_DIR, paste0(tag, ".rds"))); stopifnot(identical(res$pos, pos))
  S <- res$indices$NB_BF
  excl <- if (length(S)) which(apply(cor(X, X[, S, drop = FALSE])^2 >= THR, 1, any)) else integer(0)
  B <- setdiff(seq_len(m), excl)
  full <- reml_fit(y, matrix(1, n, 1), tcrossprod(X) / m)
  fin  <- reml_fit(y, cbind(1, X[, S, drop = FALSE]), tcrossprod(X[, B, drop = FALSE]) / length(B))
  rows[[tag]] <- data.frame(gene = g$symbol, n = n, m = m, K_hat = length(S), m_excluded = length(excl), m_background = length(B),
    delta_nofixed = full[["delta"]], delta = fin[["delta"]], lo = fin[["lo"]], hi = fin[["hi"]], lrt = fin[["lrt"]], p = fin[["p"]])
  cat("[done]", g$symbol, "\n")
}
S <- do.call(rbind, rows); write.csv(S, file.path(OUT_DIR, "geuvadis_delta.csv"), row.names = FALSE)
options(width = 200); print(S, digits = 3, row.names = FALSE)
