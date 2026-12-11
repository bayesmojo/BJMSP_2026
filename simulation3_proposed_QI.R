################################################################################
# Simulation 3  -- the proposed method on the complete Q-matrix Q_I.
# Reports Q-matrix recovery accuracy over the rho x N grid.
#
# Method: association -> one-shot eigen extraction -> varimax, then iterate
#   (i)   geometric-mean ALS for row scales p and column scales r on the
#         active entries,
#   (ii)  adaptive half-max thresholding, q_jk = 1 if |L_jk|/(p_j r_k) is at
#         least half the row maximum,
#   (iii) Procrustes rotation of L toward diag(p) Q diag(r),
# in the written order (Procrustes, then half-max, then re-estimate the scales),
# until Q stabilizes. Q^(0) is half-max on the raw varimax loadings.
#
# Self-contained, base R. Parallel over replications.
#   Rscript simulation3_proposed_QI.R           # R = 1000
#   Rscript simulation3_proposed_QI.R 100         # quick, R = 100
################################################################################

suppressWarnings(suppressMessages(library(parallel)))
NCORES <- as.integer(Sys.getenv("MC_CORES", unset = as.character(max(1L, detectCores()))))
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
fa_varimax <- function(Sigma, K) {
  eg <- eigen(Sigma, symmetric = TRUE)
  L0 <- eg$vectors[, 1:K, drop = FALSE] %*% diag(sqrt(pmax(eg$values[1:K], 0)), K, K)
  if (K > 1) as.matrix(varimax(L0, normalize = TRUE)$loadings) else L0
}
procrustes_R <- function(A, B) { sv <- svd(t(A) %*% B); sv$u %*% t(sv$v) }

## geometric-mean ALS for the scales given Q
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
## proposed estimator: varimax -> [Procrustes -> half-max -> re-estimate scales]
recover_Q <- function(L, half = 0.5, eps = 1e-10, maxit = 100L) {
  L <- as.matrix(L); J <- nrow(L); K <- ncol(L); Q <- matrix(0L, J, K)
  for (j in 1:J) { mj <- max(abs(L[j,]))            # Q^(0): half-max on raw loadings
    if (mj <= 0 || !is.finite(mj)) Q[j, which.max(abs(L[j,]))] <- 1L
    else { Q[j,] <- as.integer(abs(L[j,]) >= half*mj); if (sum(Q[j,])==0) Q[j, which.max(abs(L[j,]))] <- 1L } }
  pr <- estimate_pr_given_Q(L, Q, eps = eps); p <- pr$p; r <- pr$r
  for (it in 1:maxit) { Q_old <- Q
    M <- outer(p, r) * Q; Rr <- procrustes_R(L, M); L <- L %*% Rr        # Procrustes
    eta <- abs(L) / (outer(p, r) + eps)                                  # rescaled loadings
    for (j in 1:J) { mj <- max(eta[j,])                                  # adaptive half-max
      if (mj <= 0 || !is.finite(mj)) { Q[j,] <- 0L; Q[j, which.max(eta[j,])] <- 1L }
      else { Q[j,] <- as.integer(eta[j,] >= half*mj); if (sum(Q[j,])==0) Q[j, which.max(eta[j,])] <- 1L } }
    pr <- estimate_pr_given_Q(L, Q, eps = eps); p <- pr$p; r <- pr$r     # re-estimate scales
    if (sum(abs(Q - Q_old)) == 0) break }
  Q
}
estimate_Q_proposed <- function(X, K) recover_Q(fa_varimax(or_cosine_assoc(X), K))

simulate_NIDA <- function(Q, N, latent_rho = 0) {
  Q <- as.matrix(Q); K <- ncol(Q); J <- nrow(Q)
  prevalence <- rev(seq_len(K)/(K+1)); g <- 0.2*prevalence; s <- 0.15*(1 - prevalence)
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
q_accuracy <- function(Qh, Qt) { K <- ncol(Qt); P <- all_perms(K); b <- 0
  for (i in 1:nrow(P)) b <- max(b, mean(Qh[, P[i,]] == Qt)); b }

Q_I <- matrix(c(1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1,1,1,0,0,1,0,1,0,1,0,0,1,0,1,1,0,0,1,0,1,
                0,0,1,1,1,1,1,0,1,1,0,1,1,0,1,1,0,1,1,1,1,1,1,1), byrow=TRUE, ncol=4)

## ---- run ----
args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args) >= 1L) as.integer(args[1]) else 1000L
rhos <- c(0.1, 0.3, 0.5); Ns <- c(500L, 1000L, 2000L)
worker <- function(t, N, rho) { set.seed(2000L + t)
  X <- simulate_NIDA(Q_I, N, rho); q_accuracy(estimate_Q_proposed(X, K), Q_I) }
cl <- NULL
if (NCORES > 1L) { cl <- makeCluster(NCORES)   # PSOCK cluster: works on Windows and Unix
  clusterExport(cl, ls(envir = globalenv()), envir = globalenv()) }
runcell <- function(N, rho) if (is.null(cl)) unlist(lapply(1:R, worker, N = N, rho = rho)) else
  unlist(parLapply(cl, 1:R, worker, N = N, rho = rho))
M <- matrix(NA_real_, 3, 3, dimnames = list(paste0("rho=", rhos), paste0("N=", Ns)))
for (ir in seq_along(rhos)) for (iN in seq_along(Ns)) M[ir, iN] <- mean(runcell(Ns[iN], rhos[ir]))
if (!is.null(cl)) stopCluster(cl)
reported <- rbind(c(.983,.993,.997), c(.969,.977,.985), c(.926,.936,.942))
dimnames(reported) <- dimnames(M)
cat(sprintf("Simulation 3 (proposed, Q_I), R = %d, cores = %d\n\nrun:\n", R, NCORES)); print(round(M, 3))
cat("\nmanuscript Table 2 (Simulation III):\n"); print(reported)
cat(sprintf("\nmean|deviation| = %.4f\n", mean(abs(M - reported))))
