################################################################################
# newsim_lib.R -- shared functions for the revision simulations.
# Reuses the manuscript's estimator exactly (association -> one-shot eigen ->
# rotation -> geometric-mean ALS / adaptive half-max / Procrustes) and adds:
#   parallel_analysis_K : Horn-type parallel analysis via column permutation
#   fa_rotate           : varimax (default) or promax initial rotation
#   error_breakdown     : FP / FN / item-level / by-pattern recovery
#   simulate_NIDA       : optional random g_k, s_k per replication
# Base R only.
################################################################################
K <- 4L
gm <- function(x, eps = 1e-12) exp(mean(log(pmax(x, eps))))
fix_psd <- function(R) { eg <- eigen(R, symmetric = TRUE)
  if (any(eg$values < 0)) { eg$values[eg$values < 0] <- 1e-6
    R <- eg$vectors %*% diag(eg$values) %*% t(eg$vectors); R <- cov2cor(R) }; R }
or_cosine_assoc <- function(X) {
  X <- as.matrix(X); N <- nrow(X); J <- ncol(X); cs <- colSums(X)
  n11 <- crossprod(X); n10 <- outer(cs, rep(1, J)) - n11
  n01 <- outer(rep(1, J), cs) - n11; n00 <- N - n11 - n10 - n01
  odds <- ((n11 + .5)*(n00 + .5)) / ((n10 + .5)*(n01 + .5)); R <- cos(pi/(1 + sqrt(odds)))
  P <- suppressWarnings(cor(X)); zc <- (n11*n00 == 0) | (n10*n01 == 0); R[zc] <- P[zc]
  R[!is.finite(R)] <- 0; od <- row(R) != col(R); R[od] <- pmax(pmin(R[od], .99), -.99); diag(R) <- 1
  fix_psd(R)
}
## initial loadings: one-shot eigen, then varimax or promax
fa_rotate <- function(Sigma, K, rotation = c("varimax", "promax")) {
  rotation <- match.arg(rotation)
  eg <- eigen(Sigma, symmetric = TRUE)
  L0 <- eg$vectors[, 1:K, drop = FALSE] %*% diag(sqrt(pmax(eg$values[1:K], 0)), K, K)
  if (K == 1) return(L0)
  if (rotation == "varimax") as.matrix(varimax(L0, normalize = TRUE)$loadings)
  else as.matrix(promax(L0, m = 4)$loadings)          # oblique pattern matrix
}
procrustes_R <- function(A, B) { sv <- svd(t(A) %*% B); sv$u %*% t(sv$v) }
estimate_pr_given_Q <- function(L, Q, eps = 1e-10, maxit = 300L, tol = 1e-10) {
  L <- abs(as.matrix(L)); Q <- as.matrix(Q); J <- nrow(L); K <- ncol(L)
  p <- pmax(apply(L, 1, max), eps); r <- rep(1, K)
  for (k in 1:K) { idx <- which(Q[,k]==1); if (length(idx)) r[k] <- median(L[idx,k]/p[idx] + eps) }
  r <- pmax(r, eps); c0 <- gm(r, eps); r <- r/c0; p <- p*c0
  for (it in 1:maxit) { po <- p; ro <- r
    for (j in 1:J) { idx <- which(Q[j,]==1); if (length(idx)) p[j] <- exp(mean(log(L[j,idx]/(r[idx]+eps)+eps))) }
    p <- pmax(p, eps)
    for (k in 1:K) { idx <- which(Q[,k]==1); if (length(idx)) r[k] <- exp(mean(log(L[idx,k]/(p[idx]+eps)+eps))) }
    r <- pmax(r, eps); c1 <- gm(r, eps); r <- r/c1; p <- p*c1
    if (max(max(abs(log(p/po))), max(abs(log(r/ro)))) < tol) break }
  list(p = p, r = r)
}
recover_Q <- function(L, half = 0.5, eps = 1e-10, maxit = 100L) {
  L <- as.matrix(L); J <- nrow(L); K <- ncol(L); Q <- matrix(0L, J, K)
  for (j in 1:J) { mj <- max(abs(L[j,]))
    if (mj <= 0 || !is.finite(mj)) Q[j, which.max(abs(L[j,]))] <- 1L
    else { Q[j,] <- as.integer(abs(L[j,]) >= half*mj); if (sum(Q[j,])==0) Q[j, which.max(abs(L[j,]))] <- 1L } }
  pr <- estimate_pr_given_Q(L, Q, eps = eps); p <- pr$p; r <- pr$r
  for (it in 1:maxit) { Q_old <- Q
    M <- outer(p, r) * Q; Rr <- procrustes_R(L, M); L <- L %*% Rr
    eta <- abs(L) / (outer(p, r) + eps)
    for (j in 1:J) { mj <- max(eta[j,])
      if (mj <= 0 || !is.finite(mj)) { Q[j,] <- 0L; Q[j, which.max(eta[j,])] <- 1L }
      else { Q[j,] <- as.integer(eta[j,] >= half*mj); if (sum(Q[j,])==0) Q[j, which.max(eta[j,])] <- 1L } }
    pr <- estimate_pr_given_Q(L, Q, eps = eps); p <- pr$p; r <- pr$r
    if (sum(abs(Q - Q_old)) == 0) break }
  Q
}
estimate_Q <- function(X, K, rotation = "varimax") recover_Q(fa_rotate(or_cosine_assoc(X), K, rotation))

## ---- data generator; random_gs draws g_k ~ U(.05,.25), s_k ~ U(.05,.25) per rep
simulate_NIDA <- function(Q, N, latent_rho = 0, random_gs = FALSE) {
  Q <- as.matrix(Q); K <- ncol(Q); J <- nrow(Q)
  prevalence <- rev(seq_len(K)/(K+1))
  if (random_gs) { g <- runif(K, .05, .25); s <- runif(K, .05, .25) }
  else { g <- 0.2*prevalence; s <- 0.15*(1 - prevalence) }
  Sig <- matrix(latent_rho, K, K); diag(Sig) <- 1
  U <- pnorm(matrix(rnorm(N*K), N, K) %*% chol(Sig)); alpha <- matrix(0L, N, K)
  for (k in 1:K) alpha[, k] <- as.integer(U[, k] < prevalence[k])
  prob <- matrix(1, N, J)
  for (k in 1:K) { cont <- ifelse(alpha[,k]==1, 1 - s[k], g[k]); for (j in which(Q[,k]==1)) prob[,j] <- prob[,j]*cont }
  matrix(rbinom(N*J, 1, as.vector(prob)), N, J)
}
all_perms <- function(n) { if (n==1L) return(matrix(1L,1L,1L))
  pr <- all_perms(n-1L); out <- matrix(0L, factorial(n), n); r <- 1L
  for (i in 1:nrow(pr)) for (pos in 1:n) { out[r,] <- append(pr[i,], n, after = pos-1L); r <- r+1L }; out }
## best column permutation (labels are identified only up to permutation)
q_align <- function(Qh, Qt) { K <- ncol(Qt); P <- all_perms(K); best <- -1; bp <- P[1,]
  for (i in 1:nrow(P)) { a <- mean(Qh[, P[i,]] == Qt); if (a > best) { best <- a; bp <- P[i,] } }
  Qh[, bp, drop = FALSE] }
q_accuracy <- function(Qh, Qt) mean(q_align(Qh, Qt) == Qt)
## error types on the aligned estimate
error_breakdown <- function(Qh, Qt) { A <- q_align(Qh, Qt)
  fp <- mean(A[Qt == 0] == 1)                      # spurious attributes (false positives)
  fn <- mean(A[Qt == 1] == 0)                      # missed attributes (false negatives)
  item_ok <- as.integer(rowSums(A != Qt) == 0)     # whole q-vector correct, per item
  list(acc = mean(A == Qt), fp = fp, fn = fn, item_ok = item_ok) }

## ---- Stage 1: manuscript selector (permutation test on residual differences)
residual_allK <- function(R, K_max) { eg <- eigen(R, symmetric = TRUE); V <- eg$vectors; d <- pmax(eg$values, 0)
  vapply(1:K_max, function(Kk) { L <- V[, 1:Kk, drop = FALSE] %*% diag(sqrt(d[1:Kk]), Kk, Kk)
    E <- R - L %*% t(L); diag(E) <- 0; max(abs(eigen(E, symmetric = TRUE, only.values = TRUE)$values)) }, numeric(1)) }
permute_cols <- function(X) apply(X, 2, sample)
select_K <- function(X, K_max = 6L, B = 100L, alpha = 0.05) {
  R_hat <- or_cosine_assoc(X); T_obs <- residual_allK(R_hat, K_max)
  D_obs <- T_obs[1:(K_max-1)] - T_obs[2:K_max]; D_null <- matrix(NA_real_, B, K_max - 1L)
  for (b in 1:B) { Tp <- residual_allK(or_cosine_assoc(permute_cols(X)), K_max); D_null[b, ] <- Tp[1:(K_max-1)] - Tp[2:K_max] }
  q <- apply(D_null, 2, quantile, probs = 1 - alpha); ns <- which(D_obs <= q)
  if (length(ns) == 0L) K_max else min(ns) }
## ---- Stage 1: parallel analysis (Horn), column-permutation null on the same association matrix
parallel_analysis_K <- function(X, K_max = 6L, B = 100L, alpha = 0.05) {
  ev_obs <- eigen(or_cosine_assoc(X), symmetric = TRUE, only.values = TRUE)$values[1:K_max]
  ev_null <- matrix(NA_real_, B, K_max)
  for (b in 1:B) ev_null[b, ] <- eigen(or_cosine_assoc(permute_cols(X)), symmetric = TRUE, only.values = TRUE)$values[1:K_max]
  thr <- apply(ev_null, 2, quantile, probs = 1 - alpha)
  above <- ev_obs > thr; if (!above[1]) return(1L)
  run <- which(!above); if (length(run) == 0L) K_max else min(run) - 1L }

Q_I <- matrix(c(1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1,1,1,0,0,1,0,1,0,1,0,0,1,0,1,1,0,0,1,0,1,
                0,0,1,1,1,1,1,0,1,1,0,1,1,0,1,1,0,1,1,1,1,1,1,1), byrow=TRUE, ncol=4)
Q_II <- matrix(c(1,1,0,0,1,0,1,0,1,0,0,1,0,1,1,0,0,1,0,1,0,0,1,1,1,1,0,0,1,0,1,0,1,0,0,1,
                 0,1,1,0,0,1,0,1,0,0,1,1,1,1,1,0,1,0,1,1,1,1,1,1), byrow=TRUE, ncol=4)
rhos <- c(0.1, 0.3, 0.5); Ns <- c(500L, 1000L, 2000L)
