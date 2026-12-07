# ==============================================================================
# 103_geuvadis_dose.R  (derived from 102_geuvadis_structured.R)
# Dose-response of the regional polygenic background on the pooled GEUVADIS windows: sigma_g2 in {0.05, 0.10, 0.25, 0.50}.
# The causal set and the direction of the background are common to the four doses of a replicate (same seed), the
# background being scaled by sqrt(sigma_g2). Output: results/bench_full_exact/68_geuvadis_dose/
# Semi-synthetic evaluation on a structured sample: GEUVADIS genotypes of the
# eight cis windows, Europeans (358) and Yoruba (87) pooled, n = 445. Real
# genotypes, simulated phenotypes. Design fixed before any run:
#   regions : the eight cis windows (TSS +/- 500 kb), variants present in both
#             releases, pooled MAF >= 0.05
#   causals : K* = 3 variants of the window, pairwise |r| < 0.3
#   effects : (0.7, 0.5, 0.4) * sqrt(503 / n), the non-centrality of the 1000G design
#   regimes : none      u = 0
#             regional  u from the non-causal variants of the window, sigma_g2 = 0.5
#             ancestry  u from the variants of the seven OTHER windows, sigma_g2 = 0.5
#                       (a polygenic background that follows the sample structure)
#             popshift  u = a mean shift per population label, shifts N(0, 0.5) (stratification)
#   methods : CBF-LMM primary (t = 0.25, c_max = 30); candidate-only Bayes factor (t > 1);
#             regional fixed-kernel arms and least squares; fixed kernel built on the
#             other windows (FK_other); least squares and SuSiE after adjustment for
#             the five population labels; SuSiE after whitening by the other-window
#             kernel; SuSiE unadjusted (credible-set lead, PIP > 0.99)
#   metric  : one-to-one matching at |r| >= 0.5
# Output: results/bench_full_exact/67_geuvadis_structured/
# Usage:  Rscript sim/bench_full/103_geuvadis_dose.R [--cores 4] [--B 25] [--pilot]
# ==============================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("sim/bench_full/00_config.R"); source("sim/bench_full/02_utils_matching.R"); source("R/CBF_LMM_exact.R")
source("R/CBF_LMM_nbhd.R"); source("sim/bench_full/03_utils_fixed_kernel.R"); loadNamespace("susieR")
args <- commandArgs(trailingOnly = TRUE); PILOT <- "--pilot" %in% args
arg_val <- function(flag, default) { i <- match(flag, args); if (!is.na(i) && i < length(args)) as.integer(args[i + 1L]) else default }
N_CORES <- arg_val("--cores", 4L); B <- arg_val("--B", 50L)
D <- "data/geuvadis"; OUT_DIR <- "results/bench_full_exact/68_geuvadis_dose"; dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
CACHE <- "results/bench_full_exact/67_geuvadis_structured/pooled_genotypes.rds"
TAGS <- c(ERAP2 = "ENSG00000164308", RPS26 = "ENSG00000197728", SLFN5 = "ENSG00000166750", SNHG5 = "ENSG00000203875",
          FLVCR1AS1 = "ENSG00000198468", PEX6 = "ENSG00000124587", TRA2AAS = "ENSG00000230658", ZNF266 = "ENSG00000174652")
REGIMES <- c("sg0.05", "sg0.10", "sg0.25", "sg0.50"); DOSE <- c(sg0.05 = 0.05, sg0.10 = 0.10, sg0.25 = 0.25, sg0.50 = 0.50); K_TRUE <- 3L; TAU <- 0.5; SG2 <- 0.5
gt2d <- function(v) { d <- integer(length(v)); d[v %in% c("0|1", "1|0", "0/1", "1/0")] <- 1L; d[v %in% c("1|1", "1/1")] <- 2L; d }
if (file.exists(CACHE)) GEN <- readRDS(CACHE) else {
  eur <- readLines(file.path(D, "geuvadis_eur_overlap.txt")); y89 <- readLines(file.path(D, "geuvadis_yri_overlap.txt")); y87 <- readLines(file.path(D, "geuvadis_yri87_1000g.txt"))
  rd <- function(f, ns) { sp <- strsplit(readLines(f), "\t", fixed = TRUE); sp <- sp[lengths(sp) == ns + 1L]; pos <- as.integer(vapply(sp, `[`, "", 1L))
    G <- vapply(sp, function(r) gt2d(r[-1L]), integer(ns)); dup <- duplicated(pos) | duplicated(pos, fromLast = TRUE); list(pos = pos[!dup], G = G[, !dup, drop = FALSE]) }
  GEN <- lapply(TAGS, function(tag) { e <- rd(file.path(D, "loci", paste0(tag, ".gt")), length(eur)); sf <- file.path(D, "loci_yri", paste0(tag, ".samples"))
    ys <- if (file.exists(sf)) readLines(sf) else y89; a <- rd(file.path(D, "loci_yri", paste0(tag, ".gt")), length(ys)); stopifnot(all(y87 %in% ys))
    common <- intersect(e$pos, a$pos); G <- rbind(e$G[, match(common, e$pos), drop = FALSE], a$G[match(y87, ys), match(common, a$pos), drop = FALSE])
    maf <- colMeans(G) / 2; maf <- pmin(maf, 1 - maf); keep <- maf >= 0.05 & apply(G, 2, sd) > 0
    list(G = G[, keep, drop = FALSE], pos = common[keep], n_eur_only = length(setdiff(e$pos, a$pos))) })
  attr(GEN, "samples") <- c(eur, y87); saveRDS(GEN, CACHE) }
smp <- attr(GEN, "samples"); n <- length(smp); cov <- read.csv(file.path(D, "geuvadis_covariates.csv")); pop <- factor(cov$ancestry[match(smp, cov$sample)]); stopifnot(!anyNA(pop))
cat(sprintf("n = %d; populations: %s\n", n, paste(names(table(pop)), table(pop), collapse = " "))); BETA <- c(0.7, 0.5, 0.4) * sqrt(503 / n)
PAN <- lapply(GEN, function(g) { X <- scale(g$G); X[!is.finite(X)] <- 0; list(X = X, KK = tcrossprod(X)) })
for (nm in names(PAN)) { P <- PAN[[nm]]; oth <- setdiff(names(PAN), nm); Ko <- Reduce(`+`, lapply(PAN[oth], `[[`, "KK")); mo <- sum(sapply(PAN[oth], function(q) ncol(q$X)))
  PAN[[nm]]$eig <- eigen(P$KK, symmetric = TRUE); PAN[[nm]]$eig_o <- eigen(Ko, symmetric = TRUE); PAN[[nm]]$mo <- mo
  yri <- pop == "YRI"; d <- abs(colMeans(GEN[[nm]]$G[yri, ]) - colMeans(GEN[[nm]]$G[!yri, ])) / 2
  cat(sprintf("%-10s m = %5d  median |freq YRI - freq EUR| = %.2f  share of the first eigenvalue: window %.2f, other windows %.2f\n", nm, ncol(P$X), median(d),
              P$eig$values[1] / sum(P$eig$values), PAN[[nm]]$eig_o$values[1] / sum(PAN[[nm]]$eig_o$values))) }
Hpop <- model.matrix(~ pop); res_pop <- function(M) M - Hpop %*% solve(crossprod(Hpop), crossprod(Hpop, M))
rr <- function(X, a, b) crossprod(X[, a, drop = FALSE], X[, b, drop = FALSE]) / (nrow(X) - 1)
pick_causals <- function(X, K, seed, r_thr = 0.3) { set.seed(seed); m <- ncol(X); sel <- integer(0)
  while (length(sel) < K) { cand <- sample.int(m, 1L); if (!length(sel) || all(abs(rr(X, cand, sel)) < r_thr)) sel <- c(sel, cand) }; sel }
susie_sets <- function(Xm, yv, ...) { fit <- susieR::susie(Xm, yv, L = ANCHOR$K_max, verbose = FALSE, ...); pip <- as.numeric(fit$pip)
  cs <- susieR::susie_get_cs(fit, X = Xm, coverage = 0.95)$cs
  list(cs_top = as.integer(unique(vapply(cs, function(s) s[which.max(pip[s])], integer(1)))), pip99 = which(pip > 0.99)) }
jobs <- expand.grid(locus = names(PAN), regime = REGIMES, b = seq_len(B), stringsAsFactors = FALSE)
if (PILOT) jobs <- jobs[jobs$b == 1L & jobs$locus %in% names(PAN)[1:2], ]
one_job <- function(i) { locus <- jobs$locus[i]; rg <- jobs$regime[i]; b <- jobs$b[i]
  out_fn <- file.path(OUT_DIR, sprintf("%s_%s_b%03d.rds", locus, rg, b)); if (!PILOT && file.exists(out_fn) && file.size(out_fn) > 0) return("cached")
  P <- PAN[[locus]]; X <- P$X; seed <- 20261208L + 1000L * b + 100000L * match(locus, names(PAN))
  causal <- pick_causals(X, K_TRUE, seed); set.seed(seed + 7L)
  Z <- X[, -causal, drop = FALSE]; u <- sqrt(DOSE[[rg]]) * as.numeric(Z %*% rnorm(ncol(Z), 0, sqrt(1 / ncol(Z))))
  y <- as.numeric(X[, causal] %*% BETA) + u + rnorm(n); sels <- list(); el <- list()
  tm <- function(nm, expr) { t0 <- proc.time()[["elapsed"]]; v <- expr; el[[nm]] <<- proc.time()[["elapsed"]] - t0; v }
  sels$NB_BF <- tm("NB_BF", CBF_LMM_stepwise_nbhd(y, X, thr = 0.25, top_c = 30L, K_max = ANCHOR$K_max, eig = P$eig)$indices)
  sels$T1_BF <- tm("T1_BF", CBF_LMM_stepwise_nbhd(y, X, thr = 2, top_c = 30L, stop = "path", K_max = ANCHOR$K_max, eig = P$eig)$indices)
  arms <- tm("arms", run_baseline_arms(y, X, causal, K_max = ANCHOR$K_max, eig = P$eig)); for (a in c("FK_refit", "FK_excl", "OLS_eBIC")) sels[[a]] <- arms[[a]]$indices
  sels$FK_other <- tm("FK_other", stepwise_baseline(y, X, kernel = "fixed", K_max = ANCHOR$K_max, eig = P$eig_o)$indices)
  ya <- as.numeric(res_pop(matrix(y))); Xa <- res_pop(X)
  sels$OLS_adj <- tm("OLS_adj", stepwise_baseline(ya, Xa, kernel = "none", K_max = ANCHOR$K_max)$indices)
  s0 <- tm("SuSiE", susie_sets(X, y)); sels$SuSiE_cs_top <- s0$cs_top; sels$SuSiE_pip99 <- s0$pip99
  s1 <- tm("SuSiE_adj", susie_sets(Xa, ya)); sels$SuSiE_adj_cs_top <- s1$cs_top
  # whitening by the other-window kernel, variance ratio by REML under the intercept-only model
  U <- P$eig_o$vectors; sK <- pmax(P$eig_o$values, 0) / P$mo; one <- matrix(1, n, 1)
  dl <- reml_delta_fixed(as.numeric(crossprod(U, y)), crossprod(U, one), sK, n); w <- 1 / sqrt(1 + dl * sK); Wm <- function(M) U %*% (crossprod(U, M) * w)
  yw <- Wm(matrix(y)); Xw <- Wm(X); ow <- Wm(one); pr <- function(M) M - ow %*% (crossprod(ow, M) / sum(ow^2))
  s2 <- tm("SuSiE_white", susie_sets(pr(Xw), as.numeric(pr(yw)), intercept = FALSE)); sels$SuSiE_white_cs_top <- s2$cs_top
  rows <- do.call(rbind, lapply(names(sels), function(mn) { s <- sels[[mn]]
    mm <- if (length(s)) matching_metrics(seq_along(s), seq_along(causal), matrix(rr(X, s, causal), length(s)), TAU) else matching_metrics(integer(0), causal, NULL, TAU)
    data.frame(method = mn, K_hat = mm$K_hat, precision = mm$precision, recall = mm$recall, f1 = mm$f1) }))
  rows$locus <- locus; rows$regime <- rg; rows$rep <- b
  if (!PILOT) saveRDS(list(rows = rows, indices = sels, causal = causal, el = el, var_u = var(u), delta_white = dl, r2_u_yri = summary(lm(u ~ I(pop == "YRI")))$r.squared), out_fn)
  if (PILOT) { cat(locus, rg, "seconds:", paste(names(el), round(unlist(el), 1), collapse = "  "), " var(u) =", round(var(u), 2), " delta =", signif(dl, 2), "\n"); print(rows[, 1:5], digits = 3, row.names = FALSE) }
  "done" }
st <- unlist(mclapply(seq_len(nrow(jobs)), function(i) tryCatch(one_job(i), error = function(e) { message("FAIL job ", i, ": ", conditionMessage(e)); "fail" }),
                      mc.cores = if (PILOT) 1L else N_CORES, mc.preschedule = FALSE)); print(table(st))
if (!PILOT) { L <- lapply(list.files(OUT_DIR, pattern = "_b[0-9]+\\.rds$", full.names = TRUE), readRDS); res <- do.call(rbind, lapply(L, `[[`, "rows"))
  write.csv(res, file.path(OUT_DIR, "geuvadis_dose_raw.csv"), row.names = FALSE); se <- function(v) sd(v) / sqrt(length(v))
  agg <- do.call(data.frame, aggregate(cbind(K_hat, precision, recall, f1) ~ method + regime, res, function(v) c(m = mean(v), se = se(v))))
  options(width = 200); print(agg[order(agg$regime, -agg$f1.m), ], digits = 3, row.names = FALSE)
  cat("median seconds:", paste(names(L[[1]]$el), round(sapply(names(L[[1]]$el), function(a) median(sapply(L, function(r) r$el[[a]]))), 1), collapse = "  "), "\n") }
