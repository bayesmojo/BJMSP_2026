################################################################################
# run_sim.R <sim> <R> [cells]
#   sim   : stage1 | rotation | errors | randomgs | qII_rotation
#   R     : replications per cell
#   cells : optional comma list of cell indices 1..9 (rho-major); default all
# Writes results/<sim>_rho<rho>_N<N>.csv once per cell; existing cells are skipped.
# Seeds: cell-specific so every method sees identical data within a replication.
################################################################################
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R"))
args <- commandArgs(trailingOnly = TRUE)
sim <- args[1]; R <- as.integer(args[2])
cells <- if (length(args) >= 3) as.integer(strsplit(args[3], ",")[[1]]) else 1:9
dir.create("results", showWarnings = FALSE)
grid <- expand.grid(N = Ns, rho = rhos)[, c("rho","N")]; grid <- grid[order(grid$rho, grid$N), ]

one_rep <- function(sim, t, N, rho) {
  set.seed(1e5 * which(rhos == rho) + 1e3 * which(Ns == N) + t)
  if (sim == "stage1") {
    X <- simulate_NIDA(Q_I, N, rho)
    data.frame(rep = t, K_perm = select_K(X, 6L, 100L), K_pa = parallel_analysis_K(X, 6L, 100L))
  } else if (sim == "rotation") {
    X <- simulate_NIDA(Q_I, N, rho)
    data.frame(rep = t, acc_varimax = q_accuracy(estimate_Q(X, K, "varimax"), Q_I),
                        acc_promax  = q_accuracy(estimate_Q(X, K, "promax"),  Q_I))
  } else if (sim == "qII_rotation") {
    X <- simulate_NIDA(Q_II, N, rho)
    data.frame(rep = t, acc_varimax = q_accuracy(estimate_Q(X, K, "varimax"), Q_II),
                        acc_promax  = q_accuracy(estimate_Q(X, K, "promax"),  Q_II))
  } else if (sim == "errors") {
    X <- simulate_NIDA(Q_I, N, rho); e <- error_breakdown(estimate_Q(X, K, "varimax"), Q_I)
    out <- data.frame(rep = t, acc = e$acc, fp = e$fp, fn = e$fn)
    for (j in 1:nrow(Q_I)) out[[paste0("item", j)]] <- e$item_ok[j]; out
  } else if (sim == "randomgs") {
    X <- simulate_NIDA(Q_I, N, rho, random_gs = TRUE)
    data.frame(rep = t, acc_randomgs = q_accuracy(estimate_Q(X, K, "varimax"), Q_I))
  } else stop("unknown sim")
}
for (ci in cells) {
  rho <- grid$rho[ci]; N <- grid$N[ci]
  f <- sprintf("results/%s_rho%.1f_N%d.csv", sim, rho, N)
  if (file.exists(f)) { cat("skip", f, "\n"); next }
  t0 <- Sys.time()
  res <- do.call(rbind, lapply(1:R, function(t) one_rep(sim, t, N, rho)))
  write.csv(res, f, row.names = FALSE)
  cat(sprintf("%s  cell %d (rho=%.1f, N=%d)  R=%d  %.0fs\n", sim, ci, rho, N, R, as.numeric(difftime(Sys.time(), t0, units="secs"))))
}
