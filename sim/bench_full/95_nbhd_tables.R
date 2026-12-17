# ==============================================================================
# 95_nbhd_tables.R
# Tables of the leave-neighbourhood-out CBF-LMM manuscript.
# Every method is scored on the same replicates: in a cell where the new
# procedure ran on fewer replicates (n = 3000, 30 replicates) all methods are
# restricted to those replicates. A cell enters only once the new procedure has
# all its replicates (at least 30).
# Pooled value = mean of the cell means; SE = sqrt(sum of squared cell SEs) / #cells.
# Usage: Rscript sim/bench_full/95_nbhd_tables.R
# ==============================================================================
RT <- "results/bench_full_exact"; OUT <- Sys.getenv("CBF_TABLE_DIR", "results/tables"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LAB <- c(NB_BF = "\\textsc{CBF-LMM}", CBF_LMM = "Candidate-only background",
         FK_refit = "Fixed kernel, MLMM", FK_excl = "Fixed kernel, candidate excluded",
         OLS_eBIC = "Least squares, eBIC",
         SuSiE_cs_top = "SuSiE, credible-set lead",
         SuSiE_pip99 = "SuSiE, PIP $>0.99$", BayesB = "BayesB", BayesR = "BayesR", LMM_scan = "LMM scan")
MAIN <- setdiff(names(LAB), c("BayesB", "BayesR")); APPX <- c("NB_BF", "SuSiE_cs_top", "BayesB", "BayesR")   # MCMC comparators go to the appendix
KEEP <- c("cell", "sg", "rep", "method", "K_hat", "precision", "recall", "f1")
# ---- controlled design -------------------------------------------------------
nb <- read.csv(file.path(RT, "59_controlled_nbhd/nbhd_raw.csv")); nb <- nb[nb$method %in% c("NB_BF", "NB_SC", "CBF_LMM"), KEEP]
su <- read.csv(file.path(RT, "51_susie_rules/susie_rules_raw.csv")); su <- su[su$rule %in% c("cs_top", "pip99"), ]
su$method <- paste0("SuSiE_", su$rule); su <- su[, KEEP]
# stored payloads, not the *_raw.csv files: those predate the long-chain BayesR rerun (50_bayesr_long_controlled.R)
AXC <- file.path(RT, "59_controlled_nbhd/stored_methods_cache.csv")
if (file.exists(AXC)) ax <- read.csv(AXC) else {
  ax <- do.call(rbind, lapply(c("01_scaling_n", "02_scaling_rho", "03_arch", "04_scaling_m"), function(a)
    do.call(rbind, lapply(list.files(file.path(RT, a), pattern = "_b[0-9]+[.]rds$"), function(f) { cell <- sub("_b[0-9]+[.]rds$", "", f)
      if (!cell %in% unique(nb$cell)) return(NULL); x <- readRDS(file.path(RT, a, f))$metrics
      stopifnot("BayesR_2k" %in% x$method)   # long-chain BayesR present, short chain kept under BayesR_2k
      data.frame(cell = cell, sg = as.numeric(sub(".*_sg", "", cell)), rep = as.integer(sub(".*_b([0-9]+)[.]rds$", "\\1", f)),
                 method = x$method, K_hat = x$K_hat, precision = x$precision, recall = x$recall, f1 = x$f1) }))))
  write.csv(ax, AXC, row.names = FALSE) }
ax <- ax[ax$method %in% c("BSLMM", "BayesR", "fastlmm"), ]   # BSLMM is the stored key of BayesB (BGLR, model = "BayesB")
ax$method <- c(BSLMM = "BayesB", BayesR = "BayesR", fastlmm = "LMM_scan")[ax$method]
FKC <- file.path(RT, "49_fixed_kernel_axes/fk_raw_cache.csv")   # per-replicate cache of the stored fixed-kernel and least-squares arms
if (file.exists(FKC)) fk <- read.csv(FKC) else {
fk <- do.call(rbind, lapply(list.files(file.path(RT, "49_fixed_kernel_axes"), pattern = "_b[0-9]+[.]rds$", recursive = TRUE, full.names = TRUE), function(f) {
  r <- readRDS(f); do.call(rbind, lapply(c("FK_refit", "FK_excl", "OLS_eBIC"), function(a) { x <- r$arms[[a]]
    data.frame(cell = r$cell, sg = r$sg, rep = r$rep, method = a, K_hat = x$K_hat, precision = x$precision, recall = x$recall, f1 = x$f1) })) }))
  # reference (n = 1000) and rho = 0.98 cells: 59_fixed_kernel_baselines.R, same seeds as the n and rho axes
  fk2 <- do.call(rbind, lapply(list.files(file.path(RT, "47_fixed_kernel_baselines"), pattern = "_b[0-9]+[.]rds$", full.names = TRUE), function(f) {
    r <- readRDS(f); cell <- sprintf("%s_sg%.1f", c(anchor = "n1000", rho098 = "rho0.98")[[r$cell]], r$sg)
    do.call(rbind, lapply(c("FK_refit", "FK_excl", "OLS_eBIC"), function(a) { x <- r$arms[[a]]
      data.frame(cell = cell, sg = r$sg, rep = r$b, method = a, K_hat = x$K_hat, precision = x$precision, recall = x$recall, f1 = x$f1) })) }))
  fk <- rbind(fk, fk2); write.csv(fk, FKC, row.names = FALSE) }
C <- rbind(nb, su, ax, fk); C <- C[C$cell %in% unique(nb$cell), ]
ok <- merge(C, nb[nb$method == "NB_BF", c("cell", "rep")])            # replicates of the new procedure only
nrep <- table(nb$cell[nb$method == "NB_BF"]); ok <- ok[ok$cell %in% names(nrep)[nrep >= 30], ]
cat("cells in the tables:\n"); print(nrep[nrep >= 30]); stopifnot(length(unique(table(ok$cell, ok$method)[, names(LAB)[names(LAB) %in% ok$method]] / as.vector(table(ok$cell[ok$method == "NB_BF"])))) == 1)   # every method on every replicate
se <- function(v) sd(v) / sqrt(length(v))
cellm <- do.call(data.frame, aggregate(cbind(K_hat, precision, recall, f1) ~ cell + sg + method, ok, function(v) c(m = mean(v), s = se(v))))
pool <- do.call(rbind, lapply(split(cellm, list(cellm$sg, cellm$method), drop = TRUE), function(d) {
  o <- data.frame(sg = d$sg[1], method = d$method[1], ncell = nrow(d))
  for (v in c("K_hat", "precision", "recall", "f1")) { o[[v]] <- mean(d[[paste0(v, ".m")]]); o[[paste0(v, "_se")]] <- sqrt(sum(d[[paste0(v, ".s")]]^2)) / nrow(d) }
  o }))
write.csv(cellm, file.path(RT, "59_controlled_nbhd/tables_by_cell.csv"), row.names = FALSE)
write.csv(pool, file.path(RT, "59_controlled_nbhd/tables_pooled.csv"), row.names = FALSE)
pm <- function(m, s, d = 3) sprintf(paste0("$%.", d, "f\\pm%.", d, "f$"), m, s)
block <- function(P, head, rows = MAIN) c(sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", head), vapply(rows, function(a) { r <- P[P$method == a, ]
  if (!nrow(r)) return(NA_character_)
  sprintf("%s & %s & %s & %s & %s \\\\", LAB[[a]], pm(r$f1, r$f1_se), pm(r$precision, r$precision_se), pm(r$recall, r$recall_se),
          sprintf("$%.1f\\pm%.2f$", r$K_hat, r$K_hat_se)) }, ""))
wr <- function(lines, file) writeLines(lines[!is.na(lines)], file.path(OUT, file))
wr(c("\\begin{tabular}{lrrrr}", "\\toprule",
     "Method & $F_1\\pm\\mathrm{SE}$ & Precision $\\pm$ SE & Recall $\\pm$ SE & $\\widehat K\\pm\\mathrm{SE}$ \\\\", "\\midrule",
     block(pool[pool$sg == 0, ], "Homogeneous noise, $\\sigma_g^2=0$"), "\\midrule",
     block(pool[pool$sg == 0.5, ], "Polygenic background, $\\sigma_g^2=0.5$"), "\\bottomrule", "\\end{tabular}"), "tab_primary_aggregate.tex")
tab5 <- function(b0, b5, file) wr(c("\\begin{tabular}{lrrrr}", "\\toprule",
  "Method & $F_1\\pm\\mathrm{SE}$ & Precision $\\pm$ SE & Recall $\\pm$ SE & $\\widehat K\\pm\\mathrm{SE}$ \\\\", "\\midrule", b0, "\\midrule", b5, "\\bottomrule", "\\end{tabular}"), file)
tab5(block(pool[pool$sg == 0, ], "Homogeneous noise, $\\sigma_g^2=0$", APPX), block(pool[pool$sg == 0.5, ], "Polygenic background, $\\sigma_g^2=0.5$", APPX), "tab_mcmc_controlled.tex")
# per-cell F1
cells <- sort(unique(cellm$cell)); cn <- unique(sub("_sg.*", "", cells))
CL <- c(n0500 = "$n=500$", n1000 = "Reference", n3000 = "$n=3000$", rho0.80 = "$\\rho=0.80$", rho0.98 = "$\\rho=0.98$",
        sigweak = "Weak effects", sigstrong = "Strong effects", m10000 = "$m=10000$")
cn <- intersect(names(CL), cn)
cellblock <- function(sgv, head, rows = MAIN) c(sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", length(cn) + 1L, head), vapply(rows, function(a) {
  v <- vapply(cn, function(cc) { r <- cellm[cellm$method == a & cellm$cell == sprintf("%s_sg%.1f", cc, sgv), ]; if (nrow(r)) sprintf("$%.3f$", r$f1.m) else "--" }, "")
  sprintf("%s & %s \\\\", LAB[[a]], paste(v, collapse = " & ")) }, ""))
wr(c(sprintf("\\begin{tabular}{l%s}", strrep("r", length(cn))), "\\toprule", sprintf("Method & %s \\\\", paste(CL[cn], collapse = " & ")), "\\midrule",
     cellblock(0, "Homogeneous noise, $\\sigma_g^2=0$"), "\\midrule", cellblock(0.5, "Polygenic background, $\\sigma_g^2=0.5$"),
     "\\bottomrule", "\\end{tabular}"), "tab_controlled_by_cell.tex")
print(pool[order(pool$sg, -pool$f1), c("sg", "method", "ncell", "f1", "f1_se", "precision", "recall", "K_hat")], digits = 3, row.names = FALSE)
# ---- 1000 Genomes ------------------------------------------------------------
s <- read.csv(file.path(RT, "58_semisynth_nbhd/nbhd_raw.csv"))
o <- do.call(rbind, lapply(list.files(file.path(RT, "42_semisynth_matching"), pattern = "^chr.*rds$", full.names = TRUE), function(f) readRDS(f)$rows))
o <- o[o$method %in% c("BSLMM", "BayesR", "fastlmm"), names(s)]; o$method <- c(BSLMM = "BayesB", BayesR = "BayesR", fastlmm = "LMM_scan")[o$method]
S <- rbind(s, o); S <- S[S$method %in% c(names(LAB), "NB_SC"), ]; stopifnot(all(table(S$method, S$sigma_g2) == 400))
sp <- do.call(data.frame, aggregate(cbind(K_hat, precision, recall, f1) ~ method + sigma_g2, S, function(v) c(m = mean(v), s = se(v))))
sblock <- function(sgv, head, rows = MAIN) c(sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", head), vapply(rows, function(a) { r <- sp[sp$method == a & sp$sigma_g2 == sgv, ]
  sprintf("%s & %s & %s & %s & %s \\\\", LAB[[a]], pm(r$f1.m, r$f1.s), pm(r$precision.m, r$precision.s), pm(r$recall.m, r$recall.s),
          sprintf("$%.1f\\pm%.2f$", r$K_hat.m, r$K_hat.s)) }, ""))
wr(c("\\begin{tabular}{lrrrr}", "\\toprule",
     "Method & $F_1\\pm\\mathrm{SE}$ & Precision $\\pm$ SE & Recall $\\pm$ SE & $\\widehat K\\pm\\mathrm{SE}$ \\\\", "\\midrule",
     sblock(0, "Homogeneous noise, $\\sigma_g^2=0$"), "\\midrule", sblock(0.5, "Polygenic background, $\\sigma_g^2=0.5$"),
     "\\bottomrule", "\\end{tabular}"), "tab_primary_semisynth.tex")
tab5(sblock(0, "Homogeneous noise, $\\sigma_g^2=0$", APPX), sblock(0.5, "Polygenic background, $\\sigma_g^2=0.5$", APPX), "tab_mcmc_semisynth.tex")
write.csv(sp, file.path(RT, "58_semisynth_nbhd/tables_pooled.csv"), row.names = FALSE)
print(sp[order(sp$sigma_g2, -sp$f1.m), c("sigma_g2", "method", "f1.m", "f1.s", "precision.m", "recall.m", "K_hat.m")], digits = 3, row.names = FALSE)
# paired differences against the new procedure
pd <- function(D, by) { ref <- D[D$method == "NB_BF", c(by, "f1")]; names(ref)[length(by) + 1L] <- "f0"; M <- merge(D, ref); M$d <- M$f0 - M$f1
  do.call(data.frame, aggregate(d ~ method, M[M$method %in% setdiff(names(LAB), "NB_BF") | M$method == "NB_SC", ], function(v) c(mean = mean(v), se = se(v), win = mean(v > 0), loss = mean(v < 0)))) }
cat("\npaired F1 difference, new procedure minus method\n")
for (g in c(0, 0.5)) { cat("1000G sg =", g, "\n"); print(pd(S[S$sigma_g2 == g, ], c("locus", "sigma_g2", "rep")), digits = 3, row.names = FALSE)
  cat("controlled sg =", g, "\n"); print(pd(ok[ok$sg == g, ], c("cell", "sg", "rep")), digits = 3, row.names = FALSE) }
