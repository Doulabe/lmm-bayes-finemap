# ==============================================================================
# 110_geuvadis_tss_prior.R
# Eight GEUVADIS loci with a prior inclusion probability based on the distance d_j to the
# transcription start site: pi_j = 0.7 for d_j <= 10 kb, 0.5 for 10 < d_j <= 100 kb, 0.3 beyond.
# CBF-LMM (primary settings, ranking by log BF + logit pi_j) and SuSiE (prior weights pi_j / sum(pi)),
# compared with the uniform selections stored by 91_geuvadis_nbhd.R. Phenotype as in 91 (CBF_GEU_PHENO).
# Output: results/bench_full_exact/60_geuvadis_nbhd<SFX>/geuvadis_tss_prior.csv
# ==============================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
source("sim/bench_full/00_config.R"); source("R/CBF_LMM_nbhd.R"); loadNamespace("susieR")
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
ord <- readLines(SAMP); rows <- list()
for (i in seq_len(nrow(GENES))) { g <- GENES[i, ]; tag <- sub("\\..*$", "", g$gene)
  sp <- strsplit(readLines(file.path(LOC_DIR, paste0(tag, ".gt"))), "\t", fixed = TRUE)
  pos <- as.integer(vapply(sp, `[`, "", 1L)); G <- vapply(sp, function(r) gt2d(r[-1L]), integer(length(ord)))
  maf <- colMeans(G) / 2; maf <- pmin(maf, 1 - maf); keep <- maf >= 0.05 & apply(G, 2, sd) > 0; G <- G[, keep, drop = FALSE]; pos <- pos[keep]; j_lead <- match(g$lead_pos, pos)
  y_row <- expr_rows[[g$gene]]; expr <- as.numeric(y_row[-(1:4)]); names(expr) <- hdr[-(1:4)]; y <- geu_y(expr[ord], ord); X <- scale(G); X[!is.finite(X)] <- 0
  old <- readRDS(file.path(OUT_DIR, paste0(tag, ".rds"))); stopifnot(identical(old$pos, pos)); d <- abs(pos - g$tss); pj <- ifelse(d <= 1e4, 0.7, ifelse(d <= 1e5, 0.5, 0.3))
  cbf <- CBF_LMM_stepwise_nbhd(y, X, thr = 0.25, top_c = 30L, K_max = ANCHOR$K_max, prior_incl = pj)$indices
  ss <- function(...) { fit <- susieR::susie(X, y, L = ANCHOR$K_max, verbose = FALSE, ...); pip <- as.numeric(fit$pip); cs <- susieR::susie_get_cs(fit, X = X, coverage = 0.95)$cs
    as.integer(unique(vapply(cs, function(s) s[which.max(pip[s])], integer(1)))) }
  sel <- list(CBF_unif = old$indices$NB_BF, CBF_tss = cbf, SuSiE_unif = ss(), SuSiE_tss = ss(prior_weights = pj / sum(pj)))
  r2 <- function(a, b) if (length(a) && length(b)) cor(G[, a, drop = FALSE], G[, b, drop = FALSE])^2 else matrix(NA, 0, 0)
  rows[[tag]] <- do.call(rbind, lapply(names(sel), function(a) { s <- sel[[a]]; u <- sel[[sub("_tss", "_unif", a)]]
    data.frame(gene = g$symbol, method = a, K_hat = length(s), r2_lead = if (length(s)) max(r2(s, j_lead)) else NA, same_as_unif = setequal(s, u),
               tagged_unif = if (length(s) && length(u)) mean(apply(r2(s, u), 1, max) >= 0.8) else NA, dist_kb = paste(round((pos[s] - g$tss) / 1e3), collapse = ","),
               pos = paste(pos[s], collapse = ","), n_le10kb = sum(d <= 1e4), n_le100kb = sum(d <= 1e5), m = length(pos)) }))
  saveRDS(list(sel = sel, pos = pos, tss = g$tss), file.path(OUT_DIR, paste0(tag, "_tss.rds"))); cat("[done]", g$symbol, "\n") }
S <- do.call(rbind, rows); write.csv(S, file.path(OUT_DIR, "geuvadis_tss_prior.csv"), row.names = FALSE); options(width = 220); print(S[, 1:10], digits = 3, row.names = FALSE)
