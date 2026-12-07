# ==============================================================================
# nbhd_example.R -- CBF-LMM with the leave-neighbourhood-out background
#
# Simulates a block-AR(1) region with 3 causal variants and a regional
# polygenic background, then runs
#   (a) the primary procedure: kernel without the LD neighbourhood (r^2 >= 0.25)
#       of the candidate and of the selected variants, eBIC with both models
#       under the kernel of the enlarged model;
#   (b) the candidate-only background (t > 1, own-kernel stopping), the special
#       case of R/CBF_LMM_exact.R.
#
# Usage (from the repository root):  Rscript examples/nbhd_example.R
# No external data; about a minute on a laptop.
# ==============================================================================
source("R/CBF_LMM_exact.R"); source("R/CBF_LMM_nbhd.R")

set.seed(1); n <- 500L; m <- 1000L; block <- 10L; rho <- 0.95
Z <- matrix(rnorm(n * m), n, m)
L <- chol(outer(seq_len(block), seq_len(block), function(a, b) rho^abs(a - b)))
for (b in seq_len(m %/% block)) { cols <- ((b - 1L) * block + 1L):(b * block); Z[, cols] <- Z[, cols] %*% L }
X <- scale(Z); truth <- c(5L, 405L, 805L); nc <- setdiff(seq_len(m), truth)
u <- as.numeric(X[, nc] %*% rnorm(length(nc), 0, sqrt(0.5 / length(nc))))
y <- as.numeric(X[, truth] %*% c(0.7, 0.5, 0.4) + u + rnorm(n))

fit  <- CBF_LMM_stepwise_nbhd(y, X, thr = 0.25, top_c = 30L, K_max = 10L)
fit1 <- CBF_LMM_stepwise_nbhd(y, X, thr = 2, top_c = Inf, stop = "path", K_max = 10L)
cat("causal variants               :", truth, "\n")
cat("leave-neighbourhood-out (0.25):", sort(fit$indices), "\n")
cat("candidate-only background     :", sort(fit1$indices), "\n")
