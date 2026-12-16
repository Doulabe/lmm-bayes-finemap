# ==============================================================================
# 109_geuvadis_priors.R
# Per-variant prior inclusion probabilities on the GEUVADIS windows, replicates of 103_geuvadis_dose.R
# at sigma_g2 in {0.10, 0.50} (phenotypes exported by 108_geuvadis_dose_susieinf.R export).
# Scenarios for pi_j (K* = 3 causal variants), the uniform scenario being the stored primary analysis:
#   informative  : pi_j = 0.8 for annotated variants and 0.2 otherwise; a causal variant is annotated
#                  with probability 0.8 and a non-causal variant with probability 0.10
#   misspecified : pi_j = 0.2 for the causal variants and 0.5 otherwise
#   mixed        : pi_j = 0.2, 0.5 and 0.8 for the three causal variants (random order), 0.5 otherwise
# The priors of a replicate are common to the two values of sigma_g2.
# Methods: CBF-LMM ranked by log BF + logit(pi_j); SuSiE with prior weights pi_j / sum(pi);
#          SuSiE-inf with the same weights (109_run_susieinf_priors.py).
#   Rscript sim/bench_full/109_geuvadis_priors.R export
#   Rscript sim/bench_full/109_geuvadis_priors.R fit [--cores 4]
#   python3 sim/bench_full/109_run_susieinf_priors.py <dir of susieinf.py>
#   Rscript sim/bench_full/109_geuvadis_priors.R score
# Output: results/bench_full_exact/70_geuvadis_priors/
# ==============================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel)); source("sim/bench_full/00_config.R"); source("sim/bench_full/02_utils_matching.R"); source("R/CBF_LMM_nbhd.R")
args <- commandArgs(trailingOnly = TRUE); mode <- args[1]; stopifnot(mode %in% c("export", "fit", "score"))
N_CORES <- { i <- match("--cores", args); if (!is.na(i)) as.integer(args[i + 1L]) else 4L }
EXP <- "results/bench_full_exact/69_geuvadis_dose_susieinf/export"; IN <- "results/bench_full_exact/68_geuvadis_dose"
OUT <- "results/bench_full_exact/70_geuvadis_priors"; dir.create(OUT, showWarnings = FALSE); RG <- c("sg0.10", "sg0.50"); B <- 25L; TAU <- 0.5; SC <- c("inf", "mis", "mix")
GEN <- readRDS("results/bench_full_exact/67_geuvadis_structured/pooled_genotypes.rds"); n <- length(attr(GEN, "samples")); LOCI <- names(GEN)
rr <- function(X, a, b) crossprod(X[, a, drop = FALSE], X[, b, drop = FALSE]) / (nrow(X) - 1)
causal_of <- function(l, b) readRDS(file.path(IN, sprintf("%s_%s_b%03d.rds", l, RG[1], b)))$causal
priors_of <- function(l, b, m, causal) { set.seed(20261215L + 1000L * b + 100000L * match(l, LOCI))
  ann <- runif(m) < 0.10; ann[causal] <- runif(length(causal)) < 0.8; mix <- rep(0.5, m); mix[causal] <- sample(c(0.2, 0.5, 0.8))
  mis <- rep(0.5, m); mis[causal] <- 0.2; list(inf = ifelse(ann, 0.8, 0.2), mis = mis, mix = mix) }

if (mode == "export") for (l in LOCI) { m <- ncol(GEN[[l]]$G)
  P <- do.call(cbind, lapply(seq_len(B), function(b) do.call(cbind, priors_of(l, b, m, causal_of(l, b))[SC])))
  writeBin(as.numeric(P), file.path(OUT, paste0(l, "_priors.bin")), size = 8L); cat("[priors]", l, dim(P), "\n") }

metrics <- function(s, causal, X) { mm <- if (length(s)) matching_metrics(seq_along(s), seq_along(causal), matrix(rr(X, s, causal), length(s)), TAU) else matching_metrics(integer(0), causal, NULL, TAU)
  data.frame(K_hat = length(s), M = sum(s %in% causal), mu = if (length(s)) mean(s %in% causal) else 0, f1 = mm$f1, recall = mm$recall, precision = mm$precision) }

if (mode == "fit") { loadNamespace("susieR")
  PAN <- lapply(LOCI, function(l) { X <- scale(GEN[[l]]$G); X[!is.finite(X)] <- 0; jb <- read.csv(file.path(EXP, paste0(l, "_jobs.csv")))
    list(X = X, jb = jb, Y = matrix(readBin(file.path(EXP, paste0(l, "_Y.bin")), "double", n * nrow(jb), size = 8L), n), eig = eigen(tcrossprod(X), symmetric = TRUE)) }); names(PAN) <- LOCI
  jobs <- expand.grid(locus = LOCI, regime = RG, b = seq_len(B), stringsAsFactors = FALSE)
  one <- function(i) { l <- jobs$locus[i]; rg <- jobs$regime[i]; b <- jobs$b[i]; fn <- file.path(OUT, sprintf("%s_%s_b%03d.rds", l, rg, b)); if (file.exists(fn) && file.size(fn) > 0) return("cached")
    P <- PAN[[l]]; X <- P$X; y <- P$Y[, which(P$jb$regime == rg & P$jb$b == b)]; st <- readRDS(file.path(IN, sprintf("%s_%s_b%03d.rds", l, rg, b))); causal <- st$causal
    pri <- priors_of(l, b, ncol(X), causal); sels <- list(CBF_unif = st$indices$NB_BF, SuSiE_unif = st$indices$SuSiE_cs_top)
    for (p in SC) { pj <- pri[[p]]
      sels[[paste0("CBF_", p)]] <- CBF_LMM_stepwise_nbhd(y, X, thr = 0.25, top_c = 30L, K_max = ANCHOR$K_max, eig = P$eig, prior_incl = pj)$indices
      fit <- susieR::susie(X, y, L = ANCHOR$K_max, prior_weights = pj / sum(pj), verbose = FALSE); pip <- as.numeric(fit$pip); cs <- susieR::susie_get_cs(fit, X = X, coverage = 0.95)$cs
      sels[[paste0("SuSiE_", p)]] <- as.integer(unique(vapply(cs, function(s) s[which.max(pip[s])], integer(1)))) }
    saveRDS(list(indices = sels, causal = causal, pi_causal = lapply(pri, function(v) v[causal])), fn); "done" }
  st <- unlist(mclapply(seq_len(nrow(jobs)), function(i) tryCatch(one(i), error = function(e) { message("FAIL job ", i, ": ", conditionMessage(e)); "fail" }), mc.cores = N_CORES, mc.preschedule = FALSE)); print(table(st)) }

if (mode == "score") { XL <- lapply(GEN, function(g) { X <- scale(g$G); X[!is.finite(X)] <- 0; X })
  I0 <- do.call(rbind, lapply(LOCI, function(l) read.csv(file.path("results/bench_full_exact/69_geuvadis_dose_susieinf", paste0(l, "_susieinf.csv")), stringsAsFactors = FALSE)))
  I1 <- do.call(rbind, lapply(LOCI, function(l) read.csv(file.path(OUT, paste0(l, "_susieinf_priors.csv")), stringsAsFactors = FALSE)))
  idx <- function(s) if (is.na(s) || !nzchar(s)) integer(0) else as.integer(strsplit(as.character(s), ";", fixed = TRUE)[[1]])
  fs <- list.files(OUT, pattern = "_b[0-9]+[.]rds$")
  R <- do.call(rbind, lapply(fs, function(f) { r <- readRDS(file.path(OUT, f)); k <- regmatches(f, regexec("^(.*)_(sg[0-9.]+)_b([0-9]+)[.]rds$", f))[[1]]; l <- k[2]; rg <- k[3]; b <- as.integer(k[4])
    sels <- r$indices; sels$SuSiEinf_unif <- idx(I0$cs_top[I0$locus == l & I0$regime == rg & I0$b == b])
    for (p in SC) sels[[paste0("SuSiEinf_", p)]] <- idx(I1$cs_top[I1$locus == l & I1$regime == rg & I1$b == b & I1$scenario == p])
    do.call(rbind, lapply(names(sels), function(a) cbind(data.frame(locus = l, regime = rg, rep = b, method = sub("_.*", "", a), scenario = sub(".*_", "", a)), metrics(sels[[a]], r$causal, XL[[l]])))) }))
  write.csv(R, file.path(OUT, "geuvadis_priors_raw.csv"), row.names = FALSE); se <- function(v) sd(v) / sqrt(length(v))
  A <- do.call(data.frame, aggregate(cbind(K_hat, M, mu, f1) ~ scenario + method + regime, R, function(v) c(m = mean(v), se = se(v))))
  write.csv(A, file.path(OUT, "geuvadis_priors_summary.csv"), row.names = FALSE); options(width = 220); print(A, digits = 3, row.names = FALSE)
  W <- reshape(R[, c("locus", "regime", "rep", "method", "scenario", "M")], idvar = c("locus", "regime", "rep", "method"), timevar = "scenario", direction = "wide")
  PD <- do.call(rbind, lapply(split(W, list(W$method, W$regime)), function(d) do.call(rbind, lapply(SC, function(p) { x <- d[[paste0("M.", p)]] - d$M.unif
    data.frame(regime = d$regime[1], method = d$method[1], scenario = p, n = length(x), d = mean(x), se = se(x), pi_hat = mean((x > 0) + 0.5 * (x == 0))) }))))
  write.csv(PD, file.path(OUT, "geuvadis_priors_paired.csv"), row.names = FALSE); print(PD, digits = 3, row.names = FALSE) }
