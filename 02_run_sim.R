################################################################################
# 02_run_sim.R <rotation|errors|randomgs> <R> [cells]
#
# The 1,000-replication studies on Q_I at the true K = 4 (R = 1000 in the paper):
#   rotation : the proposed method with the varimax start (Simulation III,
#              Table 4) and with the promax start (Simulation V, Table 4;
#              Section 4.1.3) on the same data
#   errors   : the proposed method with the varimax start; entry accuracy, false
#              positive and false negative rates and whole q-vector recovery per
#              item (Table 7, Section 4.1.4). Same seeds as rotation, so the
#              data sets are identical and acc equals Simulation III
#   randomgs : the proposed method with g_k, s_k ~ U(0.05, 0.25) drawn anew in
#              every replication (Simulation VI, Table 4; Section 4.1.5)
# Seed of replication t in cell (rho, N): 1e5*rho_index + 1e3*N_index + t.
# Output : results/<sim>_rho<rho>_N<N>.csv ; a cell file with at least R replications is skipped, an incomplete one is recomputed.
# Parallel over replications (PSOCK, NCORES environment variable).
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
sim <- if (length(args) >= 1) args[1] else stop("usage: 02_run_sim.R <rotation|errors|randomgs> <R> [cells]")
R <- if (length(args) >= 2) as.integer(args[2]) else 1000L
cells <- if (length(args) >= 3) as.integer(strsplit(args[3], ",")[[1]]) else seq_len(nrow(CELLS))
stopifnot(sim %in% c("rotation", "errors", "randomgs"), is.finite(R), R > 0L,
          length(cells) > 0L, all(cells %in% seq_len(nrow(CELLS))))
dir.create("results", showWarnings = FALSE)

one_rep <- function(t, sim, rho, N) {
  set.seed(1e5 * which(rhos == rho) + 1e3 * which(Ns == N) + t)
  if (sim == "rotation") {
    X <- simulate_NIDA(Q_I, N, rho)
    data.frame(rep = t, acc_varimax = q_accuracy(estimate_Q(X, K, "varimax"), Q_I),
                        acc_promax  = q_accuracy(estimate_Q(X, K, "promax"),  Q_I))
  } else if (sim == "errors") {
    X <- simulate_NIDA(Q_I, N, rho); e <- error_breakdown(estimate_Q(X, K, "varimax"), Q_I)
    out <- data.frame(rep = t, acc = e$acc, fp = e$fp, fn = e$fn)
    for (j in 1:nrow(Q_I)) out[[paste0("item", j)]] <- e$item_ok[j]
    out
  } else {
    X <- simulate_NIDA(Q_I, N, rho, random_gs = TRUE)
    data.frame(rep = t, acc_randomgs = q_accuracy(estimate_Q(X, K, "varimax"), Q_I))
  }
}
for (ci in cells) {
  rho <- CELLS$rho[ci]; N <- CELLS$N[ci]
  f <- sprintf("results/%s_rho%.1f_N%d.csv", sim, rho, N)
  if (file.exists(f)) { n0 <- nrow(read.csv(f))
    if (n0 >= R) {
      d <- read.csv(f); stopifnot(!anyDuplicated(d$rep), all(seq_len(R) %in% d$rep))
      cat("skip (complete, ", n0, " replications):", f, "\n"); next }
    cat("incomplete file (", n0, " of ", R, " replications), recomputing:", f, "\n") }
  t0 <- Sys.time()
  res <- do.call(rbind, run_reps(1:R, one_rep, sim = sim, rho = rho, N = N))
  write.csv(res, f, row.names = FALSE)
  cat(sprintf("%s cell %d (rho = %.1f, I = %d): R = %d, %.0f s\n", sim, ci, rho, N, R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
