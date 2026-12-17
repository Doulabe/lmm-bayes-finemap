## Tables for the GEUVADIS structured-sample experiment (67) and the dose-response (68)
suppressMessages(library(data.table))
base <- "results/bench_full_exact"
out  <- file.path(base, "69_geuvadis_tables"); dir.create(out, showWarnings = FALSE)
A <- fread(file.path(base, "67_geuvadis_structured/geuvadis_structured_raw.csv"))
D <- fread(file.path(base, "68_geuvadis_dose/geuvadis_dose_raw.csv"))
## SuSiE-inf on the same replicates (108_geuvadis_dose_susieinf.R)
I <- fread(file.path(base, "69_geuvadis_dose_susieinf/geuvadis_dose_susieinf_raw.csv"))[, .(method = "SuSiE_inf", K_hat, precision, recall, f1, locus, regime, rep)]
A <- rbind(A, I[regime == "none"], fill = TRUE); D <- rbind(D, I[regime != "none"], fill = TRUE)
se <- function(x) sd(x) / sqrt(length(x))
lab <- c(NB_BF = "CBF-LMM", SuSiE_cs_top = "SuSiE", SuSiE_adj_cs_top = "SuSiE, population adjusted",
         SuSiE_white_cs_top = "SuSiE after LMM whitening", SuSiE_inf = "SuSiE-inf", OLS_eBIC = "Least squares, eBIC",
         OLS_adj = "Least squares, eBIC, population adjusted", FK_other = "Fixed kernel from the other windows",
         FK_refit = "Fixed kernel, MLMM", T1_BF = "Candidate-only background",
         SuSiE_pip99 = "SuSiE, PIP $>0.99$")
summ <- function(X) X[, .(n = .N, K = mean(K_hat), prec = mean(precision), rec = mean(recall),
                          f1 = mean(f1), f1se = se(f1)), by = .(method, regime)]
paired <- function(X, ref = "NB_BF") {
  W <- dcast(X, locus + regime + rep ~ method, value.var = "f1")
  ms <- setdiff(names(W), c("locus", "regime", "rep", ref))
  rbindlist(lapply(ms, function(m) W[, .(method = m, d = mean(get(ref) - get(m)), dse = se(get(ref) - get(m)),
                                         win = mean(get(ref) > get(m)), lose = mean(get(ref) < get(m))), by = regime]))
}
SA <- summ(A); SD <- summ(D); PA <- paired(A); PD <- paired(D)
fwrite(SA, file.path(out, "structured_summary.csv")); fwrite(SD, file.path(out, "dose_summary.csv"))
fwrite(PA, file.path(out, "structured_paired.csv"));  fwrite(PD, file.path(out, "dose_paired.csv"))
## by locus, regional regimes
BL <- rbind(A[regime == "regional"], D[regime == "sg0.50"][, regime := "regional"])
BLs <- BL[method %in% c("NB_BF", "SuSiE_cs_top", "SuSiE_white_cs_top", "OLS_eBIC"),
          .(n = .N, f1 = mean(f1), f1se = se(f1), K = mean(K_hat)), by = .(locus, method)]
fwrite(BLs, file.path(out, "regional_bylocus.csv"))
BLp <- dcast(BL, locus + rep + regime ~ method, value.var = "f1", fun.aggregate = mean)
## keep separate runs separate (different seeds): tag by source
A2 <- A[regime == "regional"][, src := "A"]; D2 <- D[regime == "sg0.50"][, src := "D"]
BW <- dcast(rbind(A2, D2), src + locus + rep ~ method, value.var = "f1")
BLd <- BW[, .(n = .N, d_susie = mean(NB_BF - SuSiE_cs_top), se_susie = se(NB_BF - SuSiE_cs_top),
              d_white = mean(NB_BF - SuSiE_white_cs_top), se_white = se(NB_BF - SuSiE_white_cs_top)), by = locus]
fwrite(BLd, file.path(out, "regional_bylocus_paired.csv"))
## by window on the replicates of the dose-response table at sigma_g2 = 0.50 (25 per window), and mean with one window removed
W5 <- dcast(D[regime == "sg0.50"], locus + rep ~ method, value.var = "f1")[, .(locus, d_susie = NB_BF - SuSiE_cs_top, d_inf = NB_BF - SuSiE_inf)]
W5p <- W5[, .(n = .N, d_susie = mean(d_susie), se_susie = se(d_susie), d_susieinf = mean(d_inf), se_susieinf = se(d_inf)), by = locus]
W5p[, `:=`(susie_without = vapply(locus, function(l) mean(W5$d_susie[W5$locus != l]), 0), susieinf_without = vapply(locus, function(l) mean(W5$d_inf[W5$locus != l]), 0))]
fwrite(W5p, file.path(out, "dose050_bylocus_paired.csv"))
f3 <- function(x) formatC(x, format = "f", digits = 3); f2 <- function(x) formatC(x, format = "f", digits = 2)
## LaTeX 1: structured regimes
ord <- c("NB_BF", "SuSiE_cs_top", "SuSiE_adj_cs_top", "SuSiE_white_cs_top", "OLS_eBIC", "OLS_adj", "FK_other", "FK_refit", "T1_BF", "SuSiE_pip99")
rgA <- c("none", "popshift", "ancestry", "regional")
L <- c("\\begin{tabular}{l cc cc cc cc}", "\\toprule",
       " & \\multicolumn{2}{c}{No background} & \\multicolumn{2}{c}{Population shift} & \\multicolumn{2}{c}{Genome-wide background} & \\multicolumn{2}{c}{Regional background} \\\\",
       "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
       "Method & $\\hat K$ & F1 & $\\hat K$ & F1 & $\\hat K$ & F1 & $\\hat K$ & F1 \\\\", "\\midrule")
for (m in ord) L <- c(L, paste0(lab[m], " & ", paste(sapply(rgA, function(r) { x <- SA[method == m & regime == r]
  paste0(f2(x$K), " & ", f3(x$f1), " (", f3(x$f1se), ")") }), collapse = " & "), " \\\\"))
L <- c(L, "\\bottomrule", "\\end{tabular}"); writeLines(L, file.path(out, "tab_geuvadis_structured.tex"))
## LaTeX 2: dose-response
rgD <- c("sg0.05", "sg0.10", "sg0.25", "sg0.50"); ordD <- c("NB_BF", "SuSiE_cs_top", "SuSiE_white_cs_top", "SuSiE_inf", "OLS_eBIC", "FK_refit", "T1_BF")
L <- c("\\begin{tabular}{l cc cc cc cc}", "\\toprule",
       " & \\multicolumn{2}{c}{$\\sigma_g^2=0.05$} & \\multicolumn{2}{c}{$\\sigma_g^2=0.10$} & \\multicolumn{2}{c}{$\\sigma_g^2=0.25$} & \\multicolumn{2}{c}{$\\sigma_g^2=0.50$} \\\\",
       "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
       "Method & $\\hat K$ & F1 & $\\hat K$ & F1 & $\\hat K$ & F1 & $\\hat K$ & F1 \\\\", "\\midrule")
for (m in ordD) L <- c(L, paste0(lab[m], " & ", paste(sapply(rgD, function(r) { x <- SD[method == m & regime == r]
  paste0(f2(x$K), " & ", f3(x$f1), " (", f3(x$f1se), ")") }), collapse = " & "), " \\\\"))
L <- c(L, "\\midrule", "\\multicolumn{9}{l}{Paired F1 difference, CBF-LMM minus comparator} \\\\")
for (m in c("SuSiE_cs_top", "SuSiE_white_cs_top", "SuSiE_inf", "OLS_eBIC")) L <- c(L, paste0(lab[m], " & ", paste(sapply(rgD, function(r) { x <- PD[method == m & regime == r]
  paste0("\\multicolumn{2}{c}{$", ifelse(x$d >= 0, "+", "-"), f3(abs(x$d)), "$ (", f3(x$dse), ")}") }), collapse = " & "), " \\\\"))
L <- c(L, "\\bottomrule", "\\end{tabular}"); writeLines(L, file.path(out, "tab_geuvadis_dose.tex"))
cat("== paired structured ==\n"); print(PA[order(regime, method)], digits = 3)
cat("== paired dose ==\n"); print(PD[order(regime, method)], digits = 3)
cat("== precision/recall dose ==\n"); print(SD[method %in% c("NB_BF","SuSiE_cs_top")][order(regime, method)], digits = 3)
cat("== by locus regional ==\n"); print(dcast(BLs, locus ~ method, value.var = "f1"), digits = 3); print(BLd, digits = 3)
