## Table of the prior-scenario simulation (exact identification metrics).
## Reads the scored output of 109_geuvadis_priors.R and writes a LaTeX table.
dir_out <- "results/bench_full_exact/70_geuvadis_priors"
raw <- read.csv(file.path(dir_out, "geuvadis_priors_raw.csv"))
se <- function(x) sd(x) / sqrt(length(x))
f2 <- function(x) formatC(x, format = "f", digits = 2)
sg <- function(x) paste0("$", ifelse(x >= 0, "+", "-"), f2(abs(x)), "$")
meth <- c(CBF = "CBF-LMM", SuSiE = "SuSiE", SuSiEinf = "SuSiE-inf")
scen <- c(unif = "I, uniform", inf = "II, informative",
          mis = "III, misspecified", mix = "IV, mixed")
regs <- c("sg0.10", "sg0.50")
key <- function(d) paste(d$locus, d$rep)

cell <- function(m, s, r) {
  d <- raw[raw$method == m & raw$scenario == s & raw$regime == r, ]
  c(f2(mean(d$K_hat)),
    sprintf("%s (%s)", f2(mean(d$M)), f2(se(d$M))),
    sprintf("%s (%s)", f2(mean(d$mu)), f2(se(d$mu))))
}
paired <- function(m1, s1, m2, s2, r, v = "M") {
  a <- raw[raw$method == m1 & raw$scenario == s1 & raw$regime == r, ]
  b <- raw[raw$method == m2 & raw$scenario == s2 & raw$regime == r, ]
  x <- a[[v]] - b[[v]][match(key(a), key(b))]
  stopifnot(!anyNA(x))
  sprintf("%s (%s)", sg(mean(x)), f2(se(x)))
}

L <- c("\\begin{tabular}{ll ccc ccc}", "\\toprule",
  " & & \\multicolumn{3}{c}{$\\sigma_g^2=0.10$} & \\multicolumn{3}{c}{$\\sigma_g^2=0.50$} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
  "Method & Prior scenario & $\\widehat K$ & $\\widehat M$ & $\\widehat\\mu$ & $\\widehat K$ & $\\widehat M$ & $\\widehat\\mu$ \\\\",
  "\\midrule")
for (m in names(meth)) {
  for (s in names(scen))
    L <- c(L, paste0(paste(c(if (s == "unif") meth[m] else "", scen[s],
      cell(m, s, regs[1]), cell(m, s, regs[2])), collapse = " & "), " \\\\"))
  if (m != "SuSiEinf") L <- c(L, "\\addlinespace")
}
L <- c(L, "\\midrule",
  "\\multicolumn{8}{l}{Paired difference in $M$, informative prior minus uniform prior} \\\\")
for (m in names(meth))
  L <- c(L, sprintf("%s & & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", meth[m],
    paired(m, "inf", m, "unif", regs[1]), paired(m, "inf", m, "unif", regs[2])))
L <- c(L, "\\midrule",
  "\\multicolumn{8}{l}{Paired difference in $M$, misspecified prior minus uniform prior} \\\\")
for (m in names(meth))
  L <- c(L, sprintf("%s & & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", meth[m],
    paired(m, "mis", m, "unif", regs[1]), paired(m, "mis", m, "unif", regs[2])))
L <- c(L, "\\midrule",
  "\\multicolumn{8}{l}{Paired difference under the informative prior, CBF-LMM minus comparator} \\\\")
for (m in c("SuSiE", "SuSiEinf")) for (v in c("M", "mu"))
  L <- c(L, sprintf("%s & %s & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", meth[m],
    if (v == "M") "$M$" else "$R$",
    paired("CBF", "inf", m, "inf", regs[1], v), paired("CBF", "inf", m, "inf", regs[2], v)))
L <- c(L, "\\bottomrule", "\\end{tabular}")
writeLines(L, file.path(dir_out, "tab_geuvadis_priors.tex"))
cat(L, sep = "\n")

## Additional paired contrasts quoted in the text
for (r in regs) for (s in c("unif", "mis", "mix")) for (m in c("SuSiE", "SuSiEinf"))
  cat(r, s, "CBF -", m, " M:", paired("CBF", s, m, s, r, "M"), " R:", paired("CBF", s, m, s, r, "mu"), "\n")
for (r in regs) for (m in names(meth)) for (s in c("mis", "mix"))
  cat(r, m, s, "- unif  M:", paired(m, s, m, "unif", r, "M"), " K:", paired(m, s, m, "unif", r, "K_hat"),
      " f1:", paired(m, s, m, "unif", r, "f1"), "\n")
for (r in regs) for (m in names(meth))
  cat(r, m, "inf - unif K:", paired(m, "inf", m, "unif", r, "K_hat"), " f1:", paired(m, "inf", m, "unif", r, "f1"), "\n")

## Condensed table for the main text (uniform and informative priors only)
L2 <- c("\\begin{tabular}{ll ccc ccc}", "\\toprule",
  " & & \\multicolumn{3}{c}{$\\sigma_g^2=0.10$} & \\multicolumn{3}{c}{$\\sigma_g^2=0.50$} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
  "Method & Prior & $\\widehat K$ & $\\widehat M$ & $\\widehat\\mu$ & $\\widehat K$ & $\\widehat M$ & $\\widehat\\mu$ \\\\",
  "\\midrule")
for (m in names(meth)) for (s in c("unif", "inf"))
  L2 <- c(L2, paste0(paste(c(if (s == "unif") meth[m] else "", c(unif = "uniform", inf = "informative")[s],
    cell(m, s, regs[1]), cell(m, s, regs[2])), collapse = " & "), " \\\\"))
L2 <- c(L2, "\\bottomrule", "\\end{tabular}")
writeLines(L2, file.path(dir_out, "tab_geuvadis_exact.tex"))
