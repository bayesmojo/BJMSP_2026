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
