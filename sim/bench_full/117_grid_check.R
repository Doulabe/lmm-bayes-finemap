# ==============================================================================
# 117_grid_check.R
# Effect of the number of quadrature nodes on complete selection paths of the primary procedure (t = 0.25, c_max = 30).
#   Rscript sim/bench_full/117_grid_check.R geuvadis   [--cores 4]   # 1,040 replicates of the GEUVADIS design, 15 and 101 nodes
#   Rscript sim/bench_full/117_grid_check.R controlled [--cores 4] [--nrep 30]   # reference configuration, new datasets, 15 and 101 nodes
#   CBF_GEU_PHENO=adjusted Rscript sim/bench_full/117_grid_check.R loci          # eight loci, 15, 101 and 201 nodes
# Output: results/bench_full_exact/74_grid_check/
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel)); source("sim/bench_full/00_config.R"); source("R/CBF_LMM_nbhd.R"); source("sim/bench_full/02_utils_matching.R")
args <- commandArgs(trailingOnly = TRUE); PART <- args[1]; stopifnot(PART %in% c("geuvadis", "controlled", "loci"))
arg_val <- function(flag, default) { i <- match(flag, args); if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 4L); N_REP <- arg_val("--nrep", 30L); OUT <- "results/bench_full_exact/74_grid_check"; dir.create(file.path(OUT, PART), recursive = TRUE, showWarnings = FALSE)
fit <- function(y, X, eig, nn) CBF_LMM_stepwise_nbhd(y, X, thr = 0.25, top_c = 30L, K_max = 10L, eig = eig, n_nodes = nn)$indices
key <- function(s) paste(sort(s), collapse = ";"); seqk <- function(s) paste(s, collapse = ";")
f1_exact <- function(s, T) { tp <- length(intersect(s, T)); if (!tp) 0 else 2 * tp / (length(s) + length(T)) }
cmp <- function(a, b) data.frame(K_15 = length(a), K_fine = length(b), same_set = key(a) == key(b), same_order = seqk(a) == seqk(b), sel_15 = seqk(a), sel_fine = seqk(b))
summ <- function(r, by) { print(aggregate(cbind(same_set, same_order, same_K = K_15 == K_fine, f1_15, f1_fine) ~ by, cbind(r, by = by), mean), digits = 4, row.names = FALSE)
  cat(sprintf("replicates %d, different sets %d, different order %d, different size %d, paired F1 difference (fine - 15) %.4f +/- %.4f\n", nrow(r), sum(!r$same_set), sum(!r$same_order),
              sum(r$K_15 != r$K_fine), mean(r$f1_fine - r$f1_15), sd(r$f1_fine - r$f1_15) / sqrt(nrow(r)))) }

if (PART == "geuvadis") { EXP <- "results/bench_full_exact/69_geuvadis_dose_susieinf/export"; TAU <- 0.5
  stored <- function(l, rg, b) file.path(if (rg == "none") "results/bench_full_exact/67_geuvadis_structured" else "results/bench_full_exact/68_geuvadis_dose", sprintf("%s_%s_b%03d.rds", l, rg, b))
  loci <- sub("_jobs\\.csv$", "", list.files(EXP, pattern = "_jobs\\.csv$")); stopifnot(length(loci) == 8L)
  DAT <- lapply(setNames(loci, loci), function(l) { jb <- read.csv(file.path(EXP, paste0(l, "_jobs.csv")), stringsAsFactors = FALSE); n <- jb$n[1]; m <- jb$m[1]
    X <- matrix(readBin(file.path(EXP, paste0(l, "_X.bin")), "double", n * m, size = 8L), n, m)
    list(X = X, Y = matrix(readBin(file.path(EXP, paste0(l, "_Y.bin")), "double", n * nrow(jb), size = 8L), n, nrow(jb)), jobs = jb, eig = eigen(tcrossprod(X), symmetric = TRUE)) })
  W <- do.call(rbind, lapply(loci, function(l) data.frame(locus = l, i = seq_len(nrow(DAT[[l]]$jobs)), stringsAsFactors = FALSE))); W <- W[order(W$i), ]
  one <- function(w) { l <- W$locus[w]; i <- W$i[w]; D <- DAT[[l]]; rg <- D$jobs$regime[i]; b <- D$jobs$b[i]; f <- file.path(OUT, PART, sprintf("%s_%s_b%03d.rds", l, rg, b)); if (file.exists(f)) return(readRDS(f))
    y <- D$Y[, i]; causal <- readRDS(stored(l, rg, b))$causal; a <- fit(y, D$X, D$eig, 15L); bb <- fit(y, D$X, D$eig, 101L)
    f1 <- function(s) if (length(s)) matching_metrics(seq_along(s), seq_along(causal), matrix(crossprod(D$X[, s, drop = FALSE], D$X[, causal, drop = FALSE]) / (nrow(D$X) - 1), length(s)), TAU)$f1 else 0
    r <- cbind(data.frame(locus = l, regime = rg, rep = b), cmp(a, bb), f1_15 = f1(a), f1_fine = f1(bb), M_15 = length(intersect(a, causal)), M_fine = length(intersect(bb, causal))); saveRDS(r, f); r }
  res <- do.call(rbind, mclapply(seq_len(nrow(W)), one, mc.cores = N_CORES, mc.preschedule = FALSE)); stopifnot(is.numeric(res$K_15)); write.csv(res, file.path(OUT, "grid_geuvadis.csv"), row.names = FALSE)
  summ(res, res$regime); cat(sprintf("paired difference in the number of causal variants selected exactly (fine - 15) %.4f\n", mean(res$M_fine - res$M_15))) }

if (PART == "controlled") { W <- expand.grid(sg = c(0, 0.5), b = seq_len(N_REP)); W <- W[order(W$b), ]
  one <- function(w) { sg <- W$sg[w]; b <- W$b[w]; f <- file.path(OUT, PART, sprintf("sg%.1f_b%03d.rds", sg, b)); if (file.exists(f)) return(readRDS(f))
    d <- gen_dataset(ANCHOR$n, ANCHOR$m, ANCHOR$rho, ANCHOR$K_true, ANCHOR$beta_true, sigma_g2 = sg, seed = 20261300L + 1000L * b + as.integer(round(100 * sg))); eig <- eigen(tcrossprod(d$X), symmetric = TRUE)
    a <- fit(d$y, d$X, eig, 15L); bb <- fit(d$y, d$X, eig, 101L); r <- cbind(data.frame(sg = sg, rep = b), cmp(a, bb), f1_15 = f1_exact(a, d$truth), f1_fine = f1_exact(bb, d$truth)); saveRDS(r, f); r }
  res <- do.call(rbind, mclapply(seq_len(nrow(W)), one, mc.cores = N_CORES, mc.preschedule = FALSE)); stopifnot(is.numeric(res$K_15)); write.csv(res, file.path(OUT, "grid_controlled.csv"), row.names = FALSE); summ(res, res$sg) }

if (PART == "loci") {
  D <- "data/geuvadis"; LOC_DIR <- file.path(D, "loci")
  PHENO <- Sys.getenv("CBF_GEU_PHENO", "raw"); SFX <- if (PHENO == "adjusted") "_adj" else ""
  geu_y <- function(e, ids) { e <- as.numeric(e); if (PHENO != "adjusted") return(as.numeric(scale(e)))
    cv <- read.csv("data/geuvadis/geuvadis_covariates.csv"); cv <- cv[match(ids, cv$sample), ]; stopifnot(!anyNA(cv$sex), !anyNA(cv$ancestry))
    z <- qnorm((rank(e) - 0.375) / (length(e) + 0.25)); as.numeric(scale(resid(lm(z ~ sex + ancestry, data = cv)))) }
  OUT_DIR <- paste0("results/bench_full_exact/60_geuvadis_nbhd", SFX)
  SAMP <- file.path(D, "geuvadis_eur_overlap.txt"); EXPR_GZ <- file.path(D, "GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz")
  GENES <- data.frame(
    gene   = c("ENSG00000164308.12", "ENSG00000197728.5", "ENSG00000166750.4", "ENSG00000203875.4",  "ENSG00000198468.2", "ENSG00000124587.9",
               "ENSG00000230658.1",  "ENSG00000174652.12"),
    symbol = c("ERAP2", "RPS26", "SLFN5", "SNHG5", "FLVCR1-AS1(1q32)", "PEX6-region", "TRA2A-AS(7p15)", "ZNF266"),
    lead_pos = c(96252589L, 56401085L, 33571546L, 86387888L, 213049214L, 42944850L, 23143113L, 9544276L), stringsAsFactors = FALSE)
  best <- read.table(gzfile(file.path(D, "EUR373.gene.cis.FDR5.best.rs137.txt.gz")), stringsAsFactors = FALSE)
  GENES$tss <- best$V8[match(GENES$gene, best$V3)]; stopifnot(!anyNA(GENES$tss))
  hdr <- strsplit(readLines(gzfile(EXPR_GZ), n = 1L), "\t")[[1]]; expr_rows <- list()
  con <- gzfile(EXPR_GZ); open(con); invisible(readLines(con, n = 1L))
  while (length(l <- readLines(con, n = 4000L))) { for (g in GENES$gene) { hit <- grep(paste0("^", g, "\t"), l); if (length(hit)) expr_rows[[g]] <- strsplit(l[hit[1]], "\t")[[1]] }
    if (length(expr_rows) == nrow(GENES)) break }
  close(con); stopifnot(length(expr_rows) == nrow(GENES))
  gt2d <- function(v) { d <- integer(length(v)); d[v %in% c("0|1", "1|0", "0/1", "1/0")] <- 1L; d[v %in% c("1|1", "1/1")] <- 2L; d }
  ord <- readLines(SAMP); L <- list()
  for (i in seq_len(nrow(GENES))) { g <- GENES[i, ]; tag <- sub("\\..*$", "", g$gene)
    sp <- strsplit(readLines(file.path(LOC_DIR, paste0(tag, ".gt"))), "\t", fixed = TRUE)
    pos <- as.integer(vapply(sp, `[`, "", 1L)); G <- vapply(sp, function(r) gt2d(r[-1L]), integer(length(ord)))
    maf <- colMeans(G) / 2; maf <- pmin(maf, 1 - maf); keep <- maf >= 0.05 & apply(G, 2, sd) > 0; G <- G[, keep, drop = FALSE]; pos <- pos[keep]
    y_row <- expr_rows[[g$gene]]; expr <- as.numeric(y_row[-(1:4)]); names(expr) <- hdr[-(1:4)]; X <- scale(G); X[!is.finite(X)] <- 0
    old <- readRDS(file.path(OUT_DIR, paste0(tag, ".rds"))); stopifnot(identical(old$pos, pos))
    L[[tag]] <- list(g = g, G = G, X = X, y = geu_y(expr[ord], ord), pos = pos, j_lead = match(g$lead_pos, pos), eig = eigen(tcrossprod(X), symmetric = TRUE)) }
  res <- do.call(rbind, lapply(names(L), function(tag) { l <- L[[tag]]; s <- lapply(c(15L, 101L, 201L), function(nn) fit(l$y, l$X, l$eig, nn))
    data.frame(gene = l$g$symbol, sel_15 = seqk(s[[1]]), sel_101 = seqk(s[[2]]), sel_201 = seqk(s[[3]]), same_set_15_101 = key(s[[1]]) == key(s[[2]]), same_set_101_201 = key(s[[2]]) == key(s[[3]]),
               same_order_15_101 = seqk(s[[1]]) == seqk(s[[2]]), pos_15 = paste(l$pos[s[[1]]], collapse = ","), pos_101 = paste(l$pos[s[[2]]], collapse = ",")) }))
  write.csv(res, file.path(OUT, sprintf("grid_loci%s.csv", SFX)), row.names = FALSE); options(width = 220); print(res[, 1:7], row.names = FALSE) }
