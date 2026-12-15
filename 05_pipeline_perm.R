this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))
dir.create("off", showWarnings = FALSE)

out <- NULL; t0 <- Sys.time()
for (ci in seq_len(nrow(CELLS))) { rho <- CELLS$rho[ci]; N <- CELLS$N[ci]
  d <- read.csv(sprintf("cmp/R_QI_rho%.1f_N%d.csv", rho, N))
  for (i in seq_len(nrow(d))) { t <- d$rep[i]; kh <- d$K_perm[i]
    acc <- if (kh == 4L) d$acc_prop[i] else {
      data_file <- sprintf("data/QI_rho%.1f_N%d_r%03d.csv", rho, N, t)
      if (file.exists(data_file)) X <- as.matrix(read.table(data_file, sep = ",")) else {
        set.seed(3e5 + 1e4*which(rhos == rho) + 1e3*which(Ns == N) + t)
        X <- simulate_NIDA(Q_I, N, rho)
      }
      q_acc_pad(estimate_Q(X, kh, "varimax"), Q_I) }
    out <- rbind(out, data.frame(rho = rho, N = N, rep = t, K_perm = kh, acc_knownK = d$acc_prop[i], acc_pipe_perm = acc)) } }
write.csv(out, "off/pipeline_perm_QI.csv", row.names = FALSE)
a <- aggregate(cbind(knownK = acc_knownK, pipe_perm = acc_pipe_perm) ~ rho + N, out, mean)
cat(sprintf("recomputed %d replications (%d at K_hat != 4) in %.0f s\n", nrow(out), sum(out$K_perm != 4), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
print(a[order(a$rho, a$N), ], row.names = FALSE, digits = 3)
