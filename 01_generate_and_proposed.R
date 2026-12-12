################################################################################
# 01_generate_and_proposed.R <QI|QII> <R> [cells]
#
# Generates the data sets of the comparison studies and saves each one, runs the
# proposed method at the true K = 4 on every data set, and, for Q_I, runs the
# Stage 1 permutation selector (K_max = 6, B = 100).
#   Q_I  with R = 1000: Simulation I (Table 4, row I), the known-K accuracies of
#                       Section 4.1.1, and the first 20 / 50 data sets reused by
#                       the paired comparisons of Tables 5 and 6
#   Q_II with R = 100 : the first 30 data sets reused by Table 6
# Seed of replication t in cell (rho, N): 3e5 + 1e4*rho_index + 1e3*N_index + t.
# Output : data/<Q>_rho<rho>_N<N>_r<ttt>.csv   (one binary response matrix each)
#          cmp/R_<Q>_rho<rho>_N<N>.csv         (rep, acc_prop, fp_prop, fn_prop,
#                                               row_prop[, K_perm])
# A cell whose cmp/ file holds at least R replications is skipped; an incomplete file is recomputed. Parallel over replications (PSOCK,
# NCORES environment variable; NCORES=1 runs serially).
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
Qn <- if (length(args) >= 1) args[1] else "QI"
R  <- if (length(args) >= 2) as.integer(args[2]) else if (Qn == "QI") 1000L else 100L
cells <- if (length(args) >= 3) as.integer(strsplit(args[3], ",")[[1]]) else seq_len(nrow(CELLS))
stopifnot(Qn %in% c("QI", "QII"), is.finite(R), R > 0L,
          length(cells) > 0L, all(cells %in% seq_len(nrow(CELLS))))
Qt <- if (Qn == "QI") Q_I else Q_II
dir.create("data", showWarnings = FALSE); dir.create("cmp", showWarnings = FALSE)

one_rep <- function(t, Qn, Qt, rho, N) {
  set.seed(3e5 + 1e4*which(rhos == rho) + 1e3*which(Ns == N) + t)
  X <- simulate_NIDA(Qt, N, rho)
  write.table(X, sprintf("data/%s_rho%.1f_N%d_r%03d.csv", Qn, rho, N, t), sep = ",", row.names = FALSE, col.names = FALSE)
  e <- error_breakdown(estimate_Q(X, K, "varimax"), Qt)
  row <- data.frame(rep = t, acc_prop = e$acc, fp_prop = e$fp, fn_prop = e$fn, row_prop = mean(e$item_ok))
  if (Qn == "QI") row$K_perm <- select_K(X, 6L, 100L)
  row
}
for (ci in cells) {
  rho <- CELLS$rho[ci]; N <- CELLS$N[ci]
  f <- sprintf("cmp/R_%s_rho%.1f_N%d.csv", Qn, rho, N)
  if (file.exists(f)) { n0 <- nrow(read.csv(f))
    if (n0 >= R) {
      # The distributed archive contains results but deliberately omits data/.
      # Restore missing responses without recomputing or replacing archived results.
      d <- read.csv(f)
      stopifnot(!anyDuplicated(d$rep), all(seq_len(R) %in% d$rep))
      paths <- sprintf("data/%s_rho%.1f_N%d_r%03d.csv", Qn, rho, N, seq_len(R))
      absent <- which(!file.exists(paths))
      for (t in absent) {
        set.seed(3e5 + 1e4*which(rhos == rho) + 1e3*which(Ns == N) + t)
        X <- simulate_NIDA(Qt, N, rho)
        write.table(X, paths[t], sep = ",", row.names = FALSE, col.names = FALSE)
      }
      cat("results complete:", f, "; restored", length(absent), "missing response matrices\n")
      next
    }
    cat("incomplete file (", n0, " of ", R, " replications), recomputing:", f, "\n") }
  t0 <- Sys.time()
  out <- do.call(rbind, run_reps(1:R, one_rep, Qn = Qn, Qt = Qt, rho = rho, N = N))
  write.csv(out, f, row.names = FALSE)
  cat(sprintf("%s cell %d (rho = %.1f, I = %d): R = %d, %.0f s\n", Qn, ci, rho, N, R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
