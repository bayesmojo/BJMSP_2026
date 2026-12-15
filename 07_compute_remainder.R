this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))
dir.create("tables", showWarnings = FALSE)

mu <- c(.8, .6, .4, .2); g <- 0.2 * mu; s <- 0.15 * (1 - mu); d <- 1 - s - g; a <- g + d * mu; r <- d / a; cuts <- qnorm(mu)
prof <- as.matrix(expand.grid(0:1, 0:1, 0:1, 0:1)); m_j <- rowSums(Q_I)
cat(sprintf("g = %s; s = %s; d = %s\n", paste(g, collapse = ", "), paste(s, collapse = ", "), paste(d, collapse = ", ")))
cat(sprintf("r_k = %s;  1/mu_k = %s\n", paste(formatC(r, format = "f", digits = 4), collapse = ", "), paste(formatC(1/mu, format = "f", digits = 4), collapse = ", ")))
cat(sprintf("mean g = %.3f, mean s = %.3f, mean d = %.3f\n", mean(g), mean(s), mean(d)))

prob_profile <- function(al, rho) {
  ig <- function(f) vapply(f, function(ff) { pk <- pnorm((cuts - sqrt(rho) * ff) / sqrt(1 - rho)); dnorm(ff) * prod(ifelse(al == 1, pk, 1 - pk)) }, numeric(1))
  integrate(ig, -Inf, Inf, rel.tol = 1e-11, abs.tol = 1e-13)$value }
wcov <- function(M, p) { mm <- colSums(M * p); Z <- sweep(M, 2, mm, "-"); crossprod(Z * sqrt(p), Z * sqrt(p)) }

t3 <- NULL; disc <- NULL
for (rho in rhos) {
  p <- apply(prof, 1, prob_profile, rho = rho); p <- p / sum(p)
  Z <- sweep(prof, 2, mu, "-"); X <- sweep(Z, 2, r, "*")
  Dj <- apply(Q_I, 1, function(q) { act <- which(q == 1); lin <- rowSums(X[, act, drop = FALSE])
    hp <- apply(1 + X[, act, drop = FALSE], 1, prod) - 1 - lin; sqrt(sum(p * hp^2) / sum(p * lin^2)) })
  DjD <- apply(Q_I, 1, function(q) { act <- which(q == 1); if (length(act) < 2) return(0)
    pm <- prod(mu[act]); lin <- rowSums(sapply(act, function(k) Z[, k] * prod(mu[setdiff(act, k)])))
    rem <- apply(prof[, act, drop = FALSE], 1, prod) - pm - lin; sqrt(sum(p * rem^2) / sum(p * lin^2)) })
  P <- t(sapply(seq_len(nrow(prof)), function(h) { v <- g + d * prof[h, ]; apply(Q_I, 1, function(q) prod(v[q == 1])) }))
  Ce <- wcov(P, p); A <- sweep(sweep(Q_I, 1, apply(Q_I, 1, function(q) prod(a[q == 1])), "*"), 2, r, "*"); Cl <- A %*% wcov(prof, p) %*% t(A)
  E <- Ce; diag(E) <- 0; L <- Cl; diag(L) <- 0
  Cb <- wcov(prof, p); Rb <- cov2cor(Cb); offb <- Rb[upper.tri(Rb)]
  t3 <- rbind(t3, data.frame(rho = rho, m_j = 1:4, D_j_NIDA = sapply(1:4, function(mm) mean(Dj[m_j == mm])), D_j_DINA = sapply(1:4, function(mm) mean(DjD[m_j == mm]))))
  disc <- rbind(disc, data.frame(rho = rho, delta_cov = sqrt(sum((E - L)^2)) / sqrt(sum(E^2)), corr_offdiag = cor(E[upper.tri(E)], L[upper.tri(L)]),
                                 binary_corr_min = min(offb), binary_corr_max = max(offb)))
  cat(sprintf("rho = %.1f | D_j NIDA m2 %.3f m3 %.3f m4 %.3f | DINA m2 %.3f m3 %.3f m4 %.3f | Delta_cov %.3f corr %.3f | binary corr %.3f-%.3f\n",
              rho, mean(Dj[m_j == 2]), mean(Dj[m_j == 3]), mean(Dj[m_j == 4]), mean(DjD[m_j == 2]), mean(DjD[m_j == 3]), mean(DjD[m_j == 4]),
              sqrt(sum((E - L)^2)) / sqrt(sum(E^2)), cor(E[upper.tri(E)], L[upper.tri(L)]), min(offb), max(offb))) }
write.csv(t3, "tables/table3_remainder.csv", row.names = FALSE)
write.csv(disc, "tables/discussion_remainder.csv", row.names = FALSE)
cat("written: tables/table3_remainder.csv, tables/discussion_remainder.csv\n")
