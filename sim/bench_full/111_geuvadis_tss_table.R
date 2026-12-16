# 111_geuvadis_tss_table.R: LaTeX table of the selections under the uniform and TSS priors (110_geuvadis_tss_prior.R).
SFX <- if (Sys.getenv("CBF_GEU_PHENO", "raw") == "adjusted") "_adj" else ""; DIR <- paste0("results/bench_full_exact/60_geuvadis_nbhd", SFX)
S <- read.csv(file.path(DIR, "geuvadis_tss_prior.csv"), stringsAsFactors = FALSE)
lab <- c(ERAP2 = "\\textit{ERAP2}", RPS26 = "\\textit{RPS26}", SLFN5 = "\\textit{SLFN5}", SNHG5 = "\\textit{SNHG5}", `FLVCR1-AS1(1q32)` = "\\textit{FLVCR1-AS1}",
         `PEX6-region` = "\\textit{PEX6} region", `TRA2A-AS(7p15)` = "\\textit{TRA2A} region", ZNF266 = "\\textit{ZNF266}")
cell <- function(g, m) { x <- S[S$gene == g & S$method == m, ]; d <- paste(abs(as.numeric(strsplit(x$dist_kb, ",")[[1]])), collapse = ", "); if (grepl("_tss", m) && !x$same_as_unif) paste0(d, "$^{\\ast}$") else d }
L <- c("\\begin{tabular}{lcccccc}", "\\toprule", " & & & \\multicolumn{2}{c}{\\textsc{CBF-LMM}} & \\multicolumn{2}{c}{SuSiE} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
       "Gene & $d_j\\le10$ kb & $d_j\\le100$ kb & Uniform & TSS & Uniform & TSS \\\\", "\\midrule")
for (g in names(lab)) { x <- S[S$gene == g, ][1, ]; L <- c(L, paste0(lab[g], " & ", x$n_le10kb, " & ", x$n_le100kb, " & ", cell(g, "CBF_unif"), " & ", cell(g, "CBF_tss"), " & ", cell(g, "SuSiE_unif"), " & ", cell(g, "SuSiE_tss"), " \\\\")) }
L <- c(L, "\\bottomrule", "\\end{tabular}"); writeLines(L, file.path(DIR, "tab_geuvadis_tss.tex")); cat(L, sep = "\n")
