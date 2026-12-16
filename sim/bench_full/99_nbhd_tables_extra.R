# ==============================================================================
# 99_nbhd_tables_extra.R
# Complementary tables of the leave-neighbourhood-out manuscript: fixed-size
# ranking, sensitivity (1000 Genomes panels and reference configuration),
# results by panel, SuSiE decision rules, runtime, same-block stress test.
# Usage: Rscript sim/bench_full/99_nbhd_tables_extra.R
# ==============================================================================
RT <- "results/bench_full_exact"; TD <- Sys.getenv("CBF_TABLE_DIR", "results/tables"); dir.create(TD, recursive = TRUE, showWarnings = FALSE)
se <- function(x) sd(x) / sqrt(length(x)); f2 <- function(x) sprintf("%.2f", x); f3 <- function(x) sprintf("%.3f", x)
pm <- function(x) sprintf("$%.3f\\pm%.3f$", mean(x), se(x))
wr <- function(lines, file) { writeLines(lines, file.path(TD, file)); cat("wrote", file, "\n") }
row4 <- function(d) sprintf("%s & %s & %s & %s", f2(mean(d$K_hat)), f3(mean(d$precision)), f3(mean(d$recall)), pm(d$f1))
HEAD8 <- c("\\begin{tabular}{lrrrcrrrc}", "\\toprule",
  " & \\multicolumn{4}{c}{$\\sigma_g^2=0$} & \\multicolumn{4}{c}{$\\sigma_g^2=0.5$} \\\\", "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
  "Specification & $\\widehat K$ & Prec. & Recall & $F_1$ & $\\widehat K$ & Prec. & Recall & $F_1$ \\\\", "\\midrule")

## ---- 1. sensitivity on the 1000 Genomes panels (50 replicates per panel and regime)
P <- read.csv(file.path(RT, "58_semisynth_nbhd/nbhd_raw.csv")); S <- read.csv(file.path(RT, "58_semisynth_nbhd_sens/nbhd_raw.csv"))
P$key <- paste(P$locus, P$sigma_g2, P$rep); S$key <- paste(S$locus, S$sigma_g2, S$rep); keys <- unique(S$key); stopifnot(length(keys) == 200)
A <- rbind(P[P$key %in% keys & P$method %in% c("NB_BF", "NB_SC"), ], S[grepl("^NB_", S$method), ])
stopifnot(all(table(A$method, A$sigma_g2) == 100))
LS <- c(NB_BF = "Primary ($t=0.25$, $c_{\\max}=30$)", NB_BF_t0.10 = "$t=0.10$", NB_BF_t0.50 = "$t=0.50$", NB_BF_top100 = "$c_{\\max}=100$",
        NB_BF_path = "Own-kernel stopping", NB_SC = "REML plug-in and score ranking",
        NB_SC_t0.10 = "REML plug-in and score ranking, $t=0.10$", NB_SC_t0.50 = "REML plug-in and score ranking, $t=0.50$")
body <- vapply(names(LS), function(m) sprintf("%s & %s & %s \\\\", LS[[m]], row4(A[A$method == m & A$sigma_g2 == 0, ]), row4(A[A$method == m & A$sigma_g2 == 0.5, ])), "")
T1 <- read.csv(file.path(RT, "65_semisynth_t1_same/nbhd_raw.csv")); T1$key <- paste(T1$locus, T1$sigma_g2, T1$rep); stopifnot(setequal(T1$key, keys))
LT <- c(T0.75_same = "$t=0.75$", T1_same = "Candidate-only background", T1_path = "Candidate-only, own-kernel stopping", CBF_LMM = "Candidate-only, own-kernel stopping, no screening")
stopifnot(all(table(T1$method[T1$method %in% names(LT)], T1$sigma_g2[T1$method %in% names(LT)]) == 100))
body2 <- vapply(names(LT), function(m) sprintf("%s & %s & %s \\\\", LT[[m]], row4(T1[T1$method == m & T1$sigma_g2 == 0, ]), row4(T1[T1$method == m & T1$sigma_g2 == 0.5, ])), "")
wr(c(HEAD8, body, "\\midrule", body2, "\\bottomrule", "\\end{tabular}"), "tab_sens_semisynth.tex")
## ---- 1b. exclusion rule and stopping convention (factorial table of the main text), paired on the same replicates
cat("\nexclusion rule x stopping convention: mean F1 and paired contrasts\n")
for (sg in c(0, 0.5)) { b <- A[A$method == "NB_BF" & A$sigma_g2 == sg, ]; g <- function(D, m) { d <- D[D$method == m & D$sigma_g2 == sg, ]; d$f1[match(b$key, d$key)] }
  F <- cbind(t1_own = g(T1, "T1_path"), t1_common = g(T1, "T1_same"), nb_own = g(A, "NB_BF_path"), nb_common = b$f1); stopifnot(!anyNA(F))
  cat(sprintf("  sg %.1f  cells:", sg), paste(sprintf("%s %s", colnames(F), apply(F, 2, function(x) sprintf("%.3f+-%.3f", mean(x), se(x)))), collapse = "  "), "\n")
  ct <- list("common - own, minimal exclusion" = F[, 2] - F[, 1], "common - own, neighbourhood exclusion" = F[, 4] - F[, 3],
             "neighbourhood - minimal, own kernel" = F[, 3] - F[, 1], "interaction" = F[, 4] - F[, 3] - F[, 2] + F[, 1])
  for (n in names(ct)) cat(sprintf("           %-38s %+.3f +- %.3f\n", n, mean(ct[[n]]), se(ct[[n]]))) }
cat("\n1000G sensitivity, paired F1 difference primary minus arm\n")
for (sg in c(0, 0.5)) for (m in setdiff(names(LS), "NB_BF")) { b <- A[A$method == "NB_BF" & A$sigma_g2 == sg, ]; d <- A[A$method == m & A$sigma_g2 == sg, ]; d <- d[match(b$key, d$key), ]
  cat(sprintf("  sg %.1f  %-14s %+.3f +- %.3f   same K: %.2f\n", sg, m, mean(b$f1 - d$f1), se(b$f1 - d$f1), mean(b$K_hat == d$K_hat))) }

## ---- 2. sensitivity on the reference configuration (n = 1000, 100 replicates per regime)
nb <- read.csv(file.path(RT, "59_controlled_nbhd/nbhd_raw.csv")); nb <- nb[grepl("^n1000_", nb$cell), ]
TG <- file.path(RT, "63_nbhd_tau_gamma"); fs <- list.files(TG, pattern = "_b[0-9]+\\.rds$", recursive = TRUE, full.names = TRUE)
if (length(fs)) {
  metr <- function(sel, truth) { K <- length(sel); tp <- length(intersect(sel, truth)); pr <- if (K > 0) tp / K else 0; rc <- tp / length(truth)
    data.frame(K_hat = K, precision = pr, recall = rc, f1 = if (pr + rc > 0) 2 * pr * rc / (pr + rc) else 0) }
  tg <- do.call(rbind, lapply(fs, function(f) { r <- readRDS(f); do.call(rbind, lapply(names(r$sel), function(a) cbind(cell = r$cell, sg = r$sg, rep = r$rep, method = a, metr(r$sel[[a]]$indices, r$truth)))) }))
  write.csv(tg, file.path(TG, "tau_gamma_raw.csv"), row.names = FALSE)
  cat("\ntau/gamma run:", length(fs), "files\n"); print(table(tg$method, tg$sg))
  common <- intersect(c("cell", "sg", "rep", "method", "K_hat", "precision", "recall", "f1"), names(nb))
  R <- rbind(nb[, common], tg[tg$method != "CBF_LMM", common]); R$key <- paste(R$sg, R$rep)
  kk <- Reduce(intersect, lapply(split(tg$rep, tg$sg), unique)); R <- R[R$rep %in% kk, ]
  LR <- c(NB_BF = "Primary ($t=0.25$, $c_{\\max}=30$, $\\tau^2=0.04$, $\\gamma=1$)", t0.10 = "$t=0.10$", NB_BF_t0.50 = "$t=0.50$", top100 = "$c_{\\max}=100$",
          tau0.01 = "$\\tau^2=0.01$", tau0.10 = "$\\tau^2=0.10$", tau0.25 = "$\\tau^2=0.25$", gam0.5 = "$\\gamma=0.5$", gam1.5 = "$\\gamma=1.5$",
          NB_BF_path = "Own-kernel stopping", NB_SC = "REML plug-in and score ranking", CBF_LMM = "Candidate-only background")
  body <- vapply(names(LR), function(m) sprintf("%s & %s & %s \\\\", LR[[m]], row4(R[R$method == m & R$sg == 0, ]), row4(R[R$method == m & R$sg == 0.5, ])), "")
  wr(c(HEAD8, body, "\\bottomrule", "\\end{tabular}"), "tab_sens_reference.tex")
  cat("reference cell, replicates per regime:", length(kk), "\n")
  for (sg in c(0, 0.5)) for (m in setdiff(names(LR), "NB_BF")) { b <- R[R$method == "NB_BF" & R$sg == sg, ]; d <- R[R$method == m & R$sg == sg, ]; d <- d[match(b$rep, d$rep), ]
    cat(sprintf("  sg %.1f  %-12s F1 %.3f  diff %+.3f +- %.3f  same K %.2f\n", sg, m, mean(d$f1), mean(b$f1 - d$f1), se(b$f1 - d$f1), mean(b$K_hat == d$K_hat))) }
}

## ---- 3. fixed-size ranking (path forced to five steps), pooled over cells
tk <- read.csv(file.path(RT, "61_topk_nbhd/topk_raw.csv"))
cm <- aggregate(topk ~ cell + sg, tk, function(x) c(m = mean(x), v = var(x) / length(x))); cm <- do.call(data.frame, cm)
pool <- function(sg, cells = unique(cm$cell)) { d <- cm[cm$sg == sg & cm$cell %in% cells, ]; sprintf("$%.3f\\pm%.3f$", mean(d$topk.m), sqrt(sum(d$topk.v)) / nrow(d)) }
cat("\ntop-5 recall by cell\n"); print(cm, digits = 3)
small <- grep("n3000", unique(cm$cell), value = TRUE, invert = TRUE)
cat("top-5 pooled, 8 cells:", pool(0), pool(0.5), " 7 cells n<=1000:", pool(0, small), pool(0.5, small), "\n")
wr(c("\\begin{tabular}{lcc}", "\\toprule", "Method & \\multicolumn{2}{c}{Top-$K^\\star$ recall} \\\\", "\\cmidrule(lr){2-3}", "& $\\sigma_g^2=0$ & $\\sigma_g^2=0.5$ \\\\", "\\midrule",
     sprintf("\\textsc{CBF-LMM} & %s & %s \\\\", pool(0), pool(0.5)), "\\midrule",
     "\\multicolumn{3}{l}{\\emph{Separate replicates of the same design}} \\\\",
     "Candidate-only background & $0.867\\pm0.006$ & $0.799\\pm0.008$ \\\\", "SuSiE & $0.865\\pm0.006$ & $0.785\\pm0.007$ \\\\",
     "BayesB & $0.852\\pm0.006$ & $0.804\\pm0.007$ \\\\", "BayesR & $0.851\\pm0.007$ & $0.780\\pm0.008$ \\\\", "LMM scan & $0.264\\pm0.004$ & $0.283\\pm0.005$ \\\\",
     "\\bottomrule", "\\end{tabular}"), "tab_primary_topk.tex")

## ---- 4. 1000 Genomes results by panel
OC <- file.path(RT, "42_semisynth_matching/rows_cache.csv")
o <- if (file.exists(OC)) read.csv(OC) else { x <- do.call(rbind, lapply(list.files(file.path(RT, "42_semisynth_matching"), pattern = "^chr.*rds$", full.names = TRUE), function(f) readRDS(f)$rows)); write.csv(x, OC, row.names = FALSE); x }
cols <- c("method", "K_hat", "precision", "recall", "f1", "locus", "sigma_g2", "rep")
SS <- rbind(P[, cols], o[o$method %in% c("fastlmm", "BSLMM", "BayesR"), cols])
LB <- c(NB_BF = "\\textsc{CBF-LMM}", CBF_LMM = "Candidate-only background", FK_refit = "Fixed kernel, MLMM", FK_excl = "Fixed kernel, candidate excluded",
        OLS_eBIC = "Least squares, eBIC", SuSiE_cs_top = "SuSiE, credible-set lead", SuSiE_pip99 = "SuSiE, PIP $>0.99$", fastlmm = "LMM scan", BSLMM = "BayesB", BayesR = "BayesR")
cell <- function(m, l, sg) { d <- SS[SS$method == m & SS$locus == l & SS$sigma_g2 == sg, ]; stopifnot(nrow(d) == 200); sprintf("%s & %s", f2(mean(d$K_hat)), pm(d$f1)) }
body <- vapply(names(LB), function(m) sprintf("%s & %s & %s & %s & %s \\\\", LB[[m]], cell(m, "chr1", 0), cell(m, "chr6", 0), cell(m, "chr1", 0.5), cell(m, "chr6", 0.5)), "")
wr(c("\\begin{tabular}{lrcrcrcrc}", "\\toprule", " & \\multicolumn{4}{c}{$\\sigma_g^2=0$} & \\multicolumn{4}{c}{$\\sigma_g^2=0.5$} \\\\", "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
     " & \\multicolumn{2}{c}{Chromosome 1} & \\multicolumn{2}{c}{Chromosome 6} & \\multicolumn{2}{c}{Chromosome 1} & \\multicolumn{2}{c}{Chromosome 6} \\\\",
     "Method & $\\widehat K$ & $F_1$ & $\\widehat K$ & $F_1$ & $\\widehat K$ & $F_1$ & $\\widehat K$ & $F_1$ \\\\", "\\midrule", body, "\\bottomrule", "\\end{tabular}"), "tab_semisynth_bylocus_primary.tex")

## ---- 5. SuSiE decision rules
su <- read.csv(file.path(RT, "51_susie_rules/susie_rules_raw.csv")); nbc <- read.csv(file.path(RT, "59_controlled_nbhd/nbhd_raw.csv")); nbc <- nbc[nbc$method == "NB_BF", ]
su <- su[paste(su$cell, su$rep) %in% paste(nbc$cell, nbc$rep), ]
poolr <- function(d) { cmn <- aggregate(cbind(K_hat, precision, recall, f1) ~ cell, d, mean); v <- aggregate(f1 ~ cell, d, function(x) var(x) / length(x))
  sprintf("%s & %s & %s & $%.3f\\pm%.3f$", f2(mean(cmn$K_hat)), f3(mean(cmn$precision)), f3(mean(cmn$recall)), mean(cmn$f1), sqrt(sum(v$f1)) / nrow(v)) }
RL <- c(cs_top = "Credible-set lead", pip50 = "PIP $>0.5$", pip90 = "PIP $>0.9$", pip99 = "PIP $>0.99$")
b1 <- vapply(names(RL), function(r) sprintf("%s & %s & %s \\\\", RL[[r]], poolr(su[su$rule == r & su$sg == 0, ]), poolr(su[su$rule == r & su$sg == 0.5, ])), "")
RS <- c(SuSiE_cs_top = "Credible-set lead", SuSiE_pip50 = "PIP $>0.5$", SuSiE_pip99 = "PIP $>0.99$")
b2 <- vapply(names(RS), function(r) sprintf("%s & %s & %s \\\\", RS[[r]], row4(P[P$method == r & P$sigma_g2 == 0, ]), row4(P[P$method == r & P$sigma_g2 == 0.5, ])), "")
H <- HEAD8; H[5] <- sub("Specification", "SuSiE decision rule", H[5])
wr(c(H, "\\multicolumn{9}{l}{\\emph{Controlled design, 16 cells}} \\\\", b1, "\\midrule", "\\multicolumn{9}{l}{\\emph{1000 Genomes panels}} \\\\", b2, "\\bottomrule", "\\end{tabular}"), "tab_pip_thresholds.tex")

## ---- 6. runtime of the proposed procedure
nba <- read.csv(file.path(RT, "59_controlled_nbhd/nbhd_raw.csv")); nba <- nba[nba$method == "NB_BF", ]
cat("\nmedian elapsed seconds of the selection path (eigendecomposition excluded), by cell\n"); print(aggregate(elapsed ~ cell, nba, median))
cat("pooled over the two regimes (runtime table):", paste(sapply(c("n1000", "n3000"), function(k) sprintf("%s %.0f s", k, median(nba$elapsed[grepl(paste0("^", k, "_"), nba$cell)]))), collapse = ", "), "\n")

## ---- 7. same-block correlated causal variants
CF <- file.path(RT, "64_corr_causals_nbhd/corr_nbhd_raw.csv")
if (file.exists(CF)) { cc <- read.csv(CF); cat("\ncorrelated causals: replicates per cell\n"); print(table(cc$method, paste(cc$rho, cc$sigma_g2)))
  LC <- c(NB_BF = "\\textsc{CBF-LMM}", MS_L_eBIC = "Candidate-only background", SuSiE_cs_top = "SuSiE, credible-set lead", SuSiE_pip99 = "SuSiE, PIP $>0.99$",
          BSLMM = "BayesB", BayesR = "BayesR", fastlmm = "LMM scan")
  blk <- function(rho) c(sprintf("\\multicolumn{7}{l}{\\emph{$\\rho=%.2f$}} \\\\", rho), vapply(names(LC), function(m) { g <- function(sg) { d <- cc[cc$method == m & cc$rho == rho & cc$sigma_g2 == sg, ]
      sprintf("%s & %s & %s", f2(mean(d$K_hat)), f2(mean(d$tp)), pm(d$f1)) }; sprintf("%s & %s & %s \\\\", LC[[m]], g(0), g(0.5)) }, ""))
  wr(c("\\begin{tabular}{lrrcrrc}", "\\toprule", " & \\multicolumn{3}{c}{$\\sigma_g^2=0$} & \\multicolumn{3}{c}{$\\sigma_g^2=0.5$} \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
       "Method & $\\widehat K$ & TP & $F_1$ & $\\widehat K$ & TP & $F_1$ \\\\", "\\midrule", blk(0.95), "\\midrule", blk(0.98), "\\bottomrule", "\\end{tabular}"), "tab_correlated_causals.tex")
  for (rho in c(0.95, 0.98)) for (sg in c(0, 0.5)) { g <- function(m) { d <- cc[cc$method == m & cc$rho == rho & cc$sigma_g2 == sg, ]; d[order(d$rep), ] }
    b <- g("NB_BF"); for (m in c("MS_L_eBIC", "SuSiE_cs_top", "NB_SC")) { d <- g(m); cat(sprintf("  rho %.2f sg %.1f  NB_BF - %-12s %+.3f +- %.3f\n", rho, sg, m, mean(b$f1 - d$f1), se(b$f1 - d$f1))) } } }

## ---- 8. controlled design: pooled table with the n <= 1000 column, and per-cell table with every method
BC <- file.path(RT, "59_controlled_nbhd/tables_by_cell.csv")
if (file.exists(BC)) { cellm <- read.csv(BC); cat("\ncells per method in tables_by_cell.csv\n"); print(table(cellm$method, cellm$sg))
  if (any(grepl("n3000", cellm$cell))) {
  LAB <- c(NB_BF = "\\textsc{CBF-LMM}", CBF_LMM = "Candidate-only background", FK_refit = "Fixed kernel, MLMM", FK_excl = "Fixed kernel, candidate excluded",
           OLS_eBIC = "Least squares, eBIC",
           SuSiE_cs_top = "SuSiE, credible-set lead", SuSiE_pip99 = "SuSiE, PIP $>0.99$", LMM_scan = "LMM scan")
  pl <- function(d, v) c(mean(d[[paste0(v, ".m")]]), sqrt(sum(d[[paste0(v, ".s")]]^2)) / nrow(d))
  rowp <- function(a, sg) { d <- cellm[cellm$method == a & cellm$sg == sg, ]; stopifnot(nrow(d) == 8); d7 <- d[!grepl("n3000", d$cell), ]; f <- pl(d, "f1"); f7 <- pl(d7, "f1")
    sprintf("%s & $%.3f\\pm%.3f$ & $%.3f$ & $%.3f$ & $%.2f$ & $%.3f\\pm%.3f$ \\\\", LAB[[a]], f[1], f[2], pl(d, "precision")[1], pl(d, "recall")[1], pl(d, "K_hat")[1], f7[1], f7[2]) }
  blk <- function(sg, head, rows = names(LAB)) c(sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", head), vapply(rows, rowp, "", sg = sg))
  HP <- c("\\begin{tabular}{lccccc}", "\\toprule", " & \\multicolumn{4}{c}{All eight cells} & Cells with $n\\le1000$ \\\\", "\\cmidrule(lr){2-5}\\cmidrule(lr){6-6}",
          "Method & $F_1\\pm\\mathrm{SE}$ & Precision & Recall & $\\widehat K$ & $F_1\\pm\\mathrm{SE}$ \\\\", "\\midrule")
  wr(c(HP, blk(0, "Homogeneous noise, $\\sigma_g^2=0$"), "\\midrule", blk(0.5, "Polygenic background, $\\sigma_g^2=0.5$"), "\\bottomrule", "\\end{tabular}"), "tab_primary_aggregate.tex")
  LAB <- c(LAB[c("NB_BF", "SuSiE_cs_top")], BayesB = "BayesB", BayesR = "BayesR")
  wr(c(HP, blk(0, "Homogeneous noise, $\\sigma_g^2=0$"), "\\midrule", blk(0.5, "Polygenic background, $\\sigma_g^2=0.5$"), "\\bottomrule", "\\end{tabular}"), "tab_mcmc_controlled.tex")
  LA <- c(NB_BF = "\\textsc{CBF-LMM}", NB_SC = "\\textsc{CBF-LMM}, REML plug-in and score", CBF_LMM = "Candidate-only background", FK_refit = "Fixed kernel, MLMM",
          FK_excl = "Fixed kernel, candidate excluded", OLS_eBIC = "Least squares, eBIC",
          SuSiE_cs_top = "SuSiE, credible-set lead", SuSiE_pip99 = "SuSiE, PIP $>0.99$",
          LMM_scan = "LMM scan", BayesB = "BayesB", BayesR = "BayesR")
  CL <- c(n0500 = "$n=500$", n1000 = "Ref.", n3000 = "$n=3000$", rho0.80 = "$\\rho=0.80$", rho0.98 = "$\\rho=0.98$", sigweak = "Weak", sigstrong = "Strong", m10000 = "$m=10^4$")
  cb <- function(sg, head) c(sprintf("\\multicolumn{9}{l}{\\textit{%s}} \\\\", head), vapply(names(LA), function(a) sprintf("%s & %s \\\\", LA[[a]], paste(vapply(names(CL), function(cc) {
    r <- cellm[cellm$method == a & cellm$cell == sprintf("%s_sg%.1f", cc, sg), ]; stopifnot(nrow(r) == 1); sprintf("$%.3f$", r$f1.m) }, ""), collapse = " & ")), ""))
  wr(c("\\begin{tabular}{lrrrrrrrr}", "\\toprule", sprintf("Method & %s \\\\", paste(CL, collapse = " & ")), "\\midrule", cb(0, "Homogeneous noise, $\\sigma_g^2=0$"), "\\midrule",
       cb(0.5, "Polygenic background, $\\sigma_g^2=0.5$"), "\\bottomrule", "\\end{tabular}"), "tab_controlled_by_cell.tex")
  for (a in c("BayesB", "BayesR", "LMM_scan", "SuSiE_pip99")) for (sg in c(0, 0.5)) { d <- cellm[cellm$method == a & cellm$sg == sg, ]
    cat(sprintf("%-12s sg %.1f  8 cells: F1 %.3f prec %.3f rec %.3f K %.2f | n3000 F1 %.3f K %.2f | ref F1 %.3f\n", a, sg, mean(d$f1.m), mean(d$precision.m), mean(d$recall.m), mean(d$K_hat.m),
                d$f1.m[grepl("n3000", d$cell)], d$K_hat.m[grepl("n3000", d$cell)], d$f1.m[grepl("n1000", d$cell)])) } } }
