################################################################################
# Simulation 1  -- Stage 1 dimension selection.
# Reports the proportion of replications with Khat = 4, over the rho x N grid.
#
# Selector = the manuscript's simple permutation test: T_k = spectral norm of
# off(R - L_k L_k'), D_k = T_k - T_{k+1}, within-column permutation null, the
# 0.95 quantile, and Khat = min{ k : D_k <= c_k }. Since L_k L_k' does not depend
# on rotation, the varimax step is unnecessary for the residual and is omitted;
# the value is identical to using varimax loadings.
#
# Self-contained, base R. Parallel over replications.
#   Rscript simulation1_dimension_selection.R          # R = 1000
#   Rscript simulation1_dimension_selection.R 100       # quick, R = 100
################################################################################

suppressWarnings(suppressMessages(library(parallel)))
NCORES <- as.integer(Sys.getenv("MC_CORES", unset = as.character(max(1L, detectCores()))))
K_MAX  <- 6L
B_PERM <- 100L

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

## T_k for k = 1..K_max from off(R - L_k L_k'); eigen computed once
residual_allK <- function(R, K_max) {
  eg <- eigen(R, symmetric = TRUE); V <- eg$vectors; d <- pmax(eg$values, 0)
  vapply(1:K_max, function(K) { L <- V[, 1:K, drop = FALSE] %*% diag(sqrt(d[1:K]), K, K)
    E <- R - tcrossprod(L); diag(E) <- 0
    max(abs(eigen(E, symmetric = TRUE, only.values = TRUE)$values)) }, numeric(1))
}
select_K <- function(X, K_max = 6L, B = 100L, alpha = 0.05) {
  R_hat <- or_cosine_assoc(X); T_obs <- residual_allK(R_hat, K_max)
  D_obs <- T_obs[1:(K_max-1)] - T_obs[2:K_max]
  D_null <- matrix(NA_real_, B, K_max - 1L)
  for (b in 1:B) { Xp <- apply(X, 2, sample); Rp <- or_cosine_assoc(Xp)
    Tp <- residual_allK(Rp, K_max); D_null[b, ] <- Tp[1:(K_max-1)] - Tp[2:K_max] }
  q <- apply(D_null, 2, quantile, probs = 1 - alpha); ns <- which(D_obs <= q)
  if (length(ns) == 0L) K_max else min(ns)
}

## NIDA generator: prevalences 0.8, 0.6, 0.4, 0.2 (mastery == prevalence)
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

Q_I <- matrix(c(1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1,1,1,0,0,1,0,1,0,1,0,0,1,0,1,1,0,0,1,0,1,
                0,0,1,1,1,1,1,0,1,1,0,1,1,0,1,1,0,1,1,1,1,1,1,1), byrow=TRUE, ncol=4)

## ---- run ----
args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args) >= 1L) as.integer(args[1]) else 1000L
rhos <- c(0.1, 0.3, 0.5); Ns <- c(500L, 1000L, 2000L)
worker <- function(t, N, rho) { set.seed(1000L + t)
  X <- simulate_NIDA(Q_I, N, rho); as.numeric(select_K(X, K_MAX, B_PERM) == 4L) }
cl <- NULL
if (NCORES > 1L) { cl <- makeCluster(NCORES)   # PSOCK cluster: works on Windows and Unix
  clusterExport(cl, ls(envir = globalenv()), envir = globalenv()) }
runcell <- function(N, rho) if (is.null(cl)) unlist(lapply(1:R, worker, N = N, rho = rho)) else
  unlist(parLapply(cl, 1:R, worker, N = N, rho = rho))
M <- matrix(NA_real_, 3, 3, dimnames = list(paste0("rho=", rhos), paste0("N=", Ns)))
for (ir in seq_along(rhos)) for (iN in seq_along(Ns)) M[ir, iN] <- mean(runcell(Ns[iN], rhos[ir]))
if (!is.null(cl)) stopCluster(cl)
reported <- rbind(c(.619,.831,.890), c(.786,.937,.984), c(.873,.975,.997))
dimnames(reported) <- dimnames(M)
cat(sprintf("Simulation 1 (proportion Khat=4), R = %d, cores = %d\n\nrun:\n", R, NCORES)); print(round(M, 3))
cat("\nmanuscript Table 2 (Simulation I):\n"); print(reported)
cat(sprintf("\nmean|deviation| = %.4f\n", mean(abs(M - reported))))
