# ==============================================================================
# CBF_LMM_nbhd.R
#
# CBF-LMM with a leave-neighbourhood-out polygenic background.
#
# Model for candidate j at step k (selected set S_{k-1}):
#   y = F_k alpha + x_j beta + u_jk + eps,   u_jk ~ N(0, sg2 * K_jk),
#   N_t(l)  = { s : r^2(s, l) >= t }  (LD neighbourhood, l in N_t(l)),
#   A_k     = union of N_t(l), l in S_{k-1},
#   E_jk    = A_k u N_t(j),   B_jk = {1..m} \ E_jk,   m_jk = |B_jk|,
#   K_jk    = X_{B_jk} X_{B_jk}' / m_jk.
# With t > 1 the neighbourhood of a marker is the marker itself and the model
# is exactly that of R/CBF_LMM_exact.R (checked by cbf_nbhd_check()).
#
# Computation: ONE eigendecomposition X X' = U D U'. For an excluded set E of
# size p,  I + delta K = U (I + c D) U' - c X_E X_E',  c = delta / (m - p),
# so every quadratic form and log-determinant follows from a rank-p Woodbury
# update (direct eigendecomposition of the kernel when p > n / 3).
#
# Ranking : conjugate Bayes factor, delta marginalised on the Gauss-Legendre
#           grid of LMM_core.R (delta_eval = "marginal"), or its REML plug-in
#           node ("reml"); rank_by = "score" ranks by Q^2 at that node.
# Stopping: profile-ML eBIC, |S| (log n + 2 gamma log m). stop = "same": the
#           current and the enlarged model are both fitted with the kernel of
#           the enlarged model K(S_k) (markers outside N_t(S_k)); stop = "path":
#           each model with its own kernel, as in CBF_LMM_exact.R.
# Screening: the candidates of a step are the top_c largest conditional
#           least-squares statistics given F_k (top_c = Inf evaluates all).
# ==============================================================================
.try_source_nbhd <- function(paths) for (p in paths) if (file.exists(p)) { source(p); return(invisible(p)) }
if (!exists("make_delta_grid")) .try_source_nbhd(c("R/LMM_core.R", "../R/LMM_core.R", "LMM_core.R"))

# quadratic forms T' V^-1 T and log|V| for V = I + delta K_E, as a function of delta
.nbhd_qf <- function(Tt, Zt, d_raw, mk, direct = NULL) {
  if (!is.null(direct)) { w0 <- direct
    return(function(delta) { w <- 1 / (delta * w0 + 1); list(A = crossprod(Tt * w, Tt), logdet = -sum(log(w))) }) }
  p <- if (is.null(Zt)) 0L else ncol(Zt)
  function(delta) { c <- delta / mk; w <- 1 / (c * d_raw + 1); A0 <- crossprod(Tt * w, Tt)
    if (p == 0L) return(list(A = A0, logdet = -sum(log(w))))
    wZ <- Zt * w; G <- diag(1 / c, p) - crossprod(Zt, wZ); B <- crossprod(wZ, Tt)
    R <- chol(G); H <- backsolve(R, B, transpose = TRUE)
    list(A = A0 + crossprod(H), logdet = -sum(log(w)) + 2 * sum(log(diag(R))) + p * log(c)) }
}
# -2 profile ML log-likelihood (constants dropped) of y = F alpha + u + eps; y is column 1, F columns iF
.nbhd_neg2ml <- function(qf, iF, n, lo = log(1e-6), hi = log(1e6)) {
  f <- function(ld) { o <- tryCatch(qf(exp(ld)), error = function(e) NULL); if (is.null(o)) return(1e10)
    A <- o$A; rss <- A[1, 1] - sum(A[1, iF] * solve(A[iF, iF, drop = FALSE] + 1e-12 * diag(length(iF)), A[iF, 1]))
    if (!is.finite(rss) || rss <= 0) return(1e10); o$logdet + n * log(rss / n) }
  min(optimize(f, c(lo, hi))$objective, f(lo))
}

CBF_LMM_stepwise_nbhd <- function(y, X, thr = 0.25, top_c = 30L, tau2 = 0.04, K_max = 10L,
                                  delta_eval = c("marginal", "reml"), rank_by = c("bf", "score"),
                                  stop = c("same", "path"), gamma = 1, n_nodes = 15L,
                                  prior = "half_cauchy", prior_params = list(scale = 1.0),
                                  delta_lo = 1e-4, delta_hi = 1e3, eig = NULL, min_keep = 50L,
                                  force_direct = FALSE, force_K = NULL, prior_incl = NULL) {
  # prior_incl: optional length-m vector of prior inclusion probabilities pi_j in (0, 1). The candidates of a step are
  # ranked by log BF_jk + logit(pi_j), the log posterior odds of the two-model comparison; NULL is the uniform pi_j = 1/2.
  # force_K: run exactly force_K greedy steps without the stopping test (top-K ranking)
  if (!is.null(force_K)) K_max <- as.integer(force_K)
  delta_eval <- match.arg(delta_eval); rank_by <- match.arg(rank_by); stop <- match.arg(stop)
  lpo <- if (is.null(prior_incl)) rep(0, ncol(X)) else { stopifnot(length(prior_incl) == ncol(X), all(prior_incl > 0 & prior_incl < 1)); qlogis(prior_incl) }
  n <- nrow(X); m <- ncol(X); pen_unit <- log(n) + 2 * gamma * log(m)
  if (is.null(eig)) eig <- eigen(tcrossprod(X), symmetric = TRUE)
  U <- eig$vectors; d_raw <- pmax(eig$values, 0); yt <- as.numeric(crossprod(U, y))
  Xs <- scale(X); Xs[!is.finite(Xs)] <- 0
  nb <- function(j) if (thr > 1) j else union(j, which((as.numeric(crossprod(Xs, Xs[, j])) / (n - 1))^2 >= thr - 1e-9))
  grid <- make_delta_grid(n_nodes, delta_lo, delta_hi); dv <- grid$delta
  lqw <- log(grid$w_GL) + log(dv) + log(pmax(lmm_prior_delta(dv, prior = prior, params = prior_params), 1e-300)); lqw <- lqw - max(lqw)
  lse <- function(v) { M <- max(v); M + log(sum(exp(v - M))) }
  # kernel handle for an excluded set E and raw columns Traw (n x q)
  ZA <- matrix(0, n, 0); A_set <- integer(0)
  handle <- function(E, Traw, Tt = NULL) { mk <- m - length(E)
    if (force_direct || length(E) > n / 3) { keep <- setdiff(seq_len(m), E)
      e <- eigen(tcrossprod(X[, keep, drop = FALSE]) / mk, symmetric = TRUE)
      return(.nbhd_qf(crossprod(e$vectors, Traw), NULL, NULL, mk, direct = pmax(e$values, 0))) }
    new <- setdiff(E, A_set); Z <- if (length(new)) cbind(ZA, crossprod(U, X[, new, drop = FALSE])) else ZA
    .nbhd_qf(if (is.null(Tt)) crossprod(U, Traw) else Tt, Z, d_raw, mk) }
  S <- integer(0); log_BF_at_step <- numeric(0); path <- list()
  ebic_prev <- if (stop == "path") .nbhd_neg2ml(handle(integer(0), cbind(y, 1)), 2L, n) else NA_real_
  for (k_step in seq_len(K_max)) {
    Fm <- cbind(1, X[, S, drop = FALSE]); k <- ncol(Fm); cand <- setdiff(seq_len(m), S)
    if (length(cand) <= 1L) break
    if (is.finite(top_c) && top_c < length(cand)) { qF <- qr(Fm); ry <- qr.resid(qF, y); RX <- qr.resid(qF, X[, cand, drop = FALSE])
      ols <- as.numeric(crossprod(RX, ry))^2 / pmax(colSums(RX^2), 1e-10)
      cand <- cand[order(ols, decreasing = TRUE)[seq_len(top_c)]] }
    Ft <- crossprod(U, Fm); iF <- 1L + seq_len(k); ix <- k + 2L; best <- NULL
    for (j in cand) { E <- union(A_set, nb(j)); if (m - length(E) < min_keep) next
      qf <- handle(E, cbind(y, Fm, X[, j]), cbind(yt, Ft, crossprod(U, X[, j])))
      lp0 <- lp1 <- q2 <- numeric(n_nodes)
      for (r in seq_len(n_nodes)) { o <- qf(dv[r]); A <- o$A; AF <- A[iF, iF, drop = FALSE] + 1e-12 * diag(k)
        L0 <- chol(AF); sy <- backsolve(L0, forwardsolve(t(L0), A[iF, 1])); sx <- backsolve(L0, forwardsolve(t(L0), A[iF, ix]))
        rss0 <- max(A[1, 1] - sum(A[1, iF] * sy), 1e-300); D <- max(A[ix, ix] - sum(A[ix, iF] * sx), 1e-300); u <- A[ix, 1] - sum(A[ix, iF] * sy)
        v <- tau2 * D; rss1 <- max(rss0 - v * u^2 / (D * (1 + v)), 1e-300); base <- -0.5 * o$logdet - sum(log(diag(L0)))
        lp0[r] <- base - 0.5 * (n - k) * log(rss0); lp1[r] <- base - 0.5 * (n - k) * log(rss1) - 0.5 * log1p(v)
        q2[r] <- u^2 / (D * rss0 / (n - k)) }
      i0 <- which.max(lp0)
      lbf <- if (delta_eval == "marginal") lse(lp1 + lqw) - lse(lp0 + lqw) else lp1[i0] - lp0[i0]
      sc <- if (rank_by == "bf") lbf + lpo[j] else q2[i0]
      if (is.finite(sc) && (is.null(best) || sc > best$sc)) best <- list(sc = sc, j = j, E = E, lbf = lbf, q2 = q2[i0], delta = dv[i0]) }
    if (is.null(best)) break
    S_prop <- c(S, best$j); Fp <- cbind(Fm, X[, best$j])
    qfS <- handle(best$E, cbind(y, Fp), cbind(yt, Ft, crossprod(U, X[, best$j])))
    e_new <- .nbhd_neg2ml(qfS, 1L + seq_len(k + 1L), n) + length(S_prop) * pen_unit
    e_old <- if (stop == "same") .nbhd_neg2ml(qfS, iF, n) + length(S) * pen_unit else ebic_prev
    path[[k_step]] <- data.frame(step = k_step, j = best$j, log_BF = best$lbf, Q2 = best$q2, delta = best$delta,
                                 n_excl = length(best$E), e_old = e_old, e_new = e_new)
    if (is.null(force_K) && e_new >= e_old) break
    S <- S_prop; log_BF_at_step <- c(log_BF_at_step, best$lbf); ebic_prev <- e_new
    new <- setdiff(best$E, A_set); if (length(new) && length(best$E) <= n / 3) ZA <- cbind(ZA, crossprod(U, X[, new, drop = FALSE]))
    if (length(best$E) <= n / 3) A_set <- best$E else { A_set <- best$E; ZA <- matrix(0, n, 0); force_direct <- TRUE }
  }
  list(indices = S, K_hat = length(S), log_BF_at_step = log_BF_at_step,
       path = if (length(path)) do.call(rbind, path) else NULL,
       variant = sprintf("nbhd_t%s_%s_%s_%s", thr, delta_eval, rank_by, stop))
}
