# ==============================================================================
# 105_nbhd_figures.R
# Dose-response figure of the GEUVADIS design: mean F1 (left) and mean number of
# selected variants (right) against the variance of the regional background.
# Reads the summaries written by 104_geuvadis_tables.R. The four positive values
# share their replicates (200 per value); the value 0 comes from the 240
# replicates without background of 102_geuvadis_structured.R.
# Usage: Rscript sim/bench_full/105_nbhd_figures.R
# ==============================================================================
suppressPackageStartupMessages(library(ggplot2))
TD <- "results/bench_full_exact/69_geuvadis_tables"; OUT <- "results/figures"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ds <- read.csv(file.path(TD, "dose_summary.csv")); st <- read.csv(file.path(TD, "structured_summary.csv")); st <- st[st$regime == "none", ]
ds$sg <- as.numeric(sub("sg", "", ds$regime)); st$sg <- 0; d <- rbind(ds, st)
LAB <- c(NB_BF = "CBF-LMM", SuSiE_cs_top = "SuSiE", SuSiE_white_cs_top = "SuSiE after LMM whitening", OLS_eBIC = "Least squares, eBIC",
         FK_refit = "Fixed regional kernel", T1_BF = "Candidate-only background")
COL <- c(NB_BF = "#D55E00", SuSiE_cs_top = "#0072B2", SuSiE_white_cs_top = "#56B4E9", OLS_eBIC = "#009E73", FK_refit = "#7F7F7F", T1_BF = "#E69F00")
SHP <- c(NB_BF = 15, SuSiE_cs_top = 17, SuSiE_white_cs_top = 2, OLS_eBIC = 1, FK_refit = 4, T1_BF = 0)
d <- d[d$method %in% names(LAB), ]; d$method <- factor(d$method, levels = names(LAB)); stopifnot(all(table(d$method) == 5))
long <- rbind(data.frame(d[, c("method", "sg")], panel = "F1", v = d$f1, se = d$f1se), data.frame(d[, c("method", "sg")], panel = "K", v = d$K, se = NA))
long$panel <- factor(long$panel, levels = c("F1", "K")); ref <- data.frame(panel = factor("K", levels = c("F1", "K")), y = 3)
p <- ggplot(long, aes(sg, v, colour = method, shape = method)) +
  geom_hline(data = ref, aes(yintercept = y), linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.5) + geom_errorbar(aes(ymin = v - se, ymax = v + se), width = 0.012, linewidth = 0.4, na.rm = TRUE) + geom_point(size = 2.4, stroke = 0.9) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y", strip.position = "left",
             labeller = as_labeller(c(F1 = "Mean~F[1]", K = "Mean~number~of~selected~variants"), label_parsed)) +
  scale_colour_manual(values = COL, labels = LAB) + scale_shape_manual(values = SHP, labels = LAB) +
  scale_x_continuous(breaks = c(0, 0.05, 0.10, 0.25, 0.50), labels = c("0", "0.05", "0.10", "0.25", "0.50")) +
  labs(x = expression("Variance of the regional background " * sigma[g]^2), y = NULL) + theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.3, colour = "grey92"),
        strip.background = element_blank(), strip.placement = "outside", strip.text = element_text(size = 11),
        legend.position = "bottom", legend.title = element_blank()) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
ggsave(file.path(OUT, "fig_geuvadis_dose.pdf"), p, width = 9, height = 4.6, units = "in")
print(d[order(d$sg, d$method), c("sg", "method", "n", "K", "f1", "f1se")], digits = 3, row.names = FALSE)
