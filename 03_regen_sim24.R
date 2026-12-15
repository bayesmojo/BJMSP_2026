################################################################################
# 03_regen_sim24.R [R] [budget_seconds]
#
# Simulations II and IV of Table 4 (R = 1000 in the paper):
#   II : the hard-cut baseline on Q_I. Association -> spectral extraction ->
#        varimax -> q_jk = 1{|L_jk| >= 0.5}, no row or column scales, no
#        half-max rule, no Procrustes; an item with no loading at or above 0.5
#        keeps its largest absolute loading
#   IV : the proposed method on the incomplete Q-matrix Q_II at the true K = 4
# Both use the same seed, 9e5 + 1e4*rho_index + 1e3*N_index + t, and draw the
# Q_I and the Q_II data set in that order within a replication.
# Output : off/sim24_regen.csv (rho, N, rep, simII_hardcut, simIV_proposed_QII),
# one row appended per completed replication; rerunning resumes.
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 1000L
budget <- if (length(args) >= 2) as.numeric(args[2]) else Inf
stopifnot(is.finite(R), R > 0L, !is.na(budget), budget > 0)
dir.create("off", showWarnings = FALSE); f <- "off/sim24_regen.csv"
done <- if (file.exists(f)) read.csv(f) else NULL; t0 <- Sys.time(); n_new <- 0L
if (!is.null(done)) stopifnot(!anyDuplicated(done[, c("rho", "N", "rep")]))

hardcut_Q <- function(X, K) { L <- fa_rotate(or_cosine_assoc(X), K, "varimax"); Q <- (abs(L) >= 0.5) * 1L
  for (j in 1:nrow(Q)) if (sum(Q[j, ]) == 0) Q[j, which.max(abs(L[j, ]))] <- 1L; Q }

for (ir in 1:3) for (iN in 1:3) for (t in 1:R) { rho <- rhos[ir]; N <- Ns[iN]
  if (!is.null(done) && any(done$rho == rho & done$N == N & done$rep == t)) next
  if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) { cat(sprintf("budget reached: %d new replications\n", n_new)); quit(save = "no") }
  set.seed(9e5 + 1e4*ir + 1e3*iN + t); X1 <- simulate_NIDA(Q_I, N, rho); X2 <- simulate_NIDA(Q_II, N, rho)
  row <- data.frame(rho = rho, N = N, rep = t, simII_hardcut = q_accuracy(hardcut_Q(X1, K), Q_I),
                    simIV_proposed_QII = q_accuracy(estimate_Q(X2, K, "varimax"), Q_II))
  write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f), append = file.exists(f)); n_new <- n_new + 1L }
cat(sprintf("COMPLETE: Simulations II and IV, R = %d per cell (%d new replications this run)\n", R, n_new))
