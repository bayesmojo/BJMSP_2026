################################################################################
# 04_run_official.R <task> <QI|QII> <R> [budget_seconds]
#
# The published cdmTools / GDINA functions, run on the data sets written by
# 01_generate_and_proposed.R, so that every method sees identical responses
# within a replication. Replications 1..R of each cell are processed in order.
#   pak    (QI, R = 100) : cdmTools::paK in its recommended configuration
#            (principal components, Pearson correlations, mean of 100 permuted
#            eigenvalues), then Stage 2 of the proposed method at paK's K.
#            Table 5, Section 4.1.1
#   mck2   (QI, R = 20)  : cdmTools::modelcompK with its default settings
#            (exploreK = 1:6, stop = "none", val.Q = TRUE), K by AIC and by BIC,
#            then Stage 2 at each K; a call that terminates with an error is
#            recorded with K = NA and its message. Table 5, Section 4.1.1
#            (the suffix "2" is historical: it is the rerun with the unmodified
#            sirt package that Table 5 reports)
#   dfl    (QI, R = 50; QII, R = 30) : the discrete factor loading procedure,
#            cdmTools::estQ under the row-mean and the loading-difference rule,
#            on the tetrachoric matrix from psych::tetrachoric (continuity
#            correction 0.5, smoothing), uls extraction, oblimin rotation.
#            Table 6, Section 4.1.2
#   valq2  (QI, R = 50; QII, R = 30) : cdmTools::valQ at its standalone defaults; conv_val2 is valQ's
#            convergence code as assigned in its source: 1 converged, 2 loop of suggested Q-matrices,
#            3 empty attribute, 4 iteration limit (the package manual lists 2 and 4 the other way round)
#            (PVAF, iterative test-attribute Hull validation, maxitr = 100,
#            CDMconv = 1e-4) applied to the row-mean estQ estimate after a GDINA
#            fit. Table 6, Section 4.1.2
#   valq2conv (optional) : repeats valq2 and records valQ's convergence code
#            (1 converged, 2 looped, 3 empty attribute, 4 iteration limit)
#            and iteration count only, to off/valq2conv_<Q>.csv
# Stage 2 at a selected K uses q_acc_pad (zero-padded to max(K, K_hat) columns).
# Seed before each replication: 7e5 + 1e3*cell + t (paK also receives 7e5 + t).
# Output : off/<task>_<Q>.csv, one row appended per replication; rerunning
# resumes and stops after budget_seconds (default none).
# Requires cdmTools, GDINA, psych (and sirt, used internally by cdmTools).
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))
suppressMessages({ library(cdmTools); library(GDINA) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 04_run_official.R <pak|mck2|dfl|valq2|valq2conv> <QI|QII> <R> [budget_seconds]")
task <- args[1]; Qn <- args[2]; R <- as.integer(args[3]); budget <- if (length(args) >= 4) as.numeric(args[4]) else Inf
stopifnot(task %in% c("pak", "mck2", "dfl", "valq2", "valq2conv"), Qn %in% c("QI", "QII"),
          is.finite(R), R > 0L, !is.na(budget), budget > 0)
Qt <- if (Qn == "QI") Q_I else Q_II; dir.create("off", showWarnings = FALSE); f <- sprintf("off/%s_%s.csv", task, Qn)
done <- if (file.exists(f)) read.csv(f) else NULL
if (!is.null(done)) stopifnot(!anyDuplicated(done[, c("rho", "N", "rep")]))
# Older archived valq2 files carry convergence codes in a companion CSV.
# Upgrade the column layout before appending any newly requested replications.
if (task == "valq2" && !is.null(done) && !"conv_val2" %in% names(done)) {
  cf <- sprintf("off/valq2conv_%s.csv", Qn)
  done$conv_val2 <- NA_integer_
  if (file.exists(cf)) {
    cv <- read.csv(cf)
    key <- function(d) paste(d$rho, d$N, d$rep, sep = ":")
    done$conv_val2 <- cv$convergence[match(key(done), key(cv))]
  }
  write.csv(done, f, row.names = FALSE)
}
load_X <- function(rho, N, t) { p <- sprintf("data/%s_rho%.1f_N%d_r%03d.csv", Qn, rho, N, t)
  if (!file.exists(p)) stop("data set not found (run 01_generate_and_proposed.R first): ", p); as.matrix(read.table(p, sep = ",")) }
eb <- function(Qh) { m <- error_breakdown(Qh, Qt); c(acc = m$acc, fp = m$fp, fn = m$fn, row = mean(m$item_ok)) }
tetra <- function(X) suppressWarnings(psych::tetrachoric(X, smooth = TRUE, correct = 0.5)$rho)
dfl_row <- function(X, N) estQ(r = tetra(X), K = 4, n.obs = N, criterion = "row", efa.args = list(cor = "tet", rotation = "oblimin", fm = "uls"))$est.Q
t0 <- Sys.time(); n_new <- 0L
for (ci in seq_len(nrow(CELLS))) for (t in 1:R) {
  rho <- CELLS$rho[ci]; N <- CELLS$N[ci]
  if (!is.null(done) && any(done$rho == rho & done$N == N & done$rep == t)) next
  if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) { cat(sprintf("budget reached after %d new replications\n", n_new)); quit(save = "no") }
  X <- load_X(rho, N, t); set.seed(7e5 + 1e3 * ci + t); row <- data.frame(rho = rho, N = N, rep = t)
  if (task == "pak") {
    pa <- try(paK(dat = X, R = 100, fa = "pc", cor = "cor", cutoff = "mean", plot = FALSE, verbose = FALSE, seed = 7e5 + t), silent = TRUE)
    row$K_paK <- if (inherits(pa, "try-error")) NA_integer_ else as.integer(pa$sug.K[1])
    row$acc_pipe_paK <- if (is.na(row$K_paK)) NA_real_ else q_acc_pad(estimate_Q(X, row$K_paK, "varimax"), Qt)
  } else if (task == "mck2") {
    mc <- try(modelcompK(dat = X, exploreK = 1:6, stop = "none", val.Q = TRUE, verbose = FALSE), silent = TRUE)
    if (inherits(mc, "try-error")) { row$K_AIC <- NA_integer_; row$K_BIC <- NA_integer_; row$acc_pipe_BIC <- NA_real_; row$acc_pipe_AIC <- NA_real_
      row$err <- gsub("[\n,]", " ", substr(as.character(mc), 1, 100)) }
    else { row$K_AIC <- as.integer(mc$sug.K["AIC"]); row$K_BIC <- as.integer(mc$sug.K["BIC"])
      row$acc_pipe_BIC <- q_acc_pad(estimate_Q(X, row$K_BIC, "varimax"), Qt); row$acc_pipe_AIC <- q_acc_pad(estimate_Q(X, row$K_AIC, "varimax"), Qt); row$err <- "" }
  } else if (task == "dfl") {
    rt <- try(tetra(X), silent = TRUE)
    for (crit in c("row", "loaddiff")) { sfx <- if (crit == "row") "_dflrow" else "_dflld"
      e <- if (inherits(rt, "try-error")) rt else try(estQ(r = rt, K = 4, n.obs = N, criterion = crit, efa.args = list(cor = "tet", rotation = "oblimin", fm = "uls")), silent = TRUE)
      v <- if (inherits(e, "try-error")) c(acc = NA, fp = NA, fn = NA, row = NA) else eb(e$est.Q)
      for (nm in names(v)) row[[paste0(nm, sfx)]] <- v[[nm]] }
  } else if (task == "valq2") {
    v <- try({ fit <- GDINA(dat = X, Q = dfl_row(X, N), verbose = 0)
      valQ(fit = fit, index = "PVAF", iterative = "test.att", maxitr = 100, CDMconv = 0.0001, verbose = FALSE) }, silent = TRUE)
    if (inherits(v, "try-error")) { row$acc_val2 <- NA; row$fp_val2 <- NA; row$fn_val2 <- NA; row$row_val2 <- NA; row$niter_val2 <- NA; row$trunc_val2 <- NA; row$conv_val2 <- NA_integer_
      row$err_val2 <- gsub("[\n,]", " ", substr(as.character(v), 1, 120)) }
    else { vv <- eb(v$sug.Q); row$acc_val2 <- vv[["acc"]]; row$fp_val2 <- vv[["fp"]]; row$fn_val2 <- vv[["fn"]]; row$row_val2 <- vv[["row"]]
      ni <- if (is.null(v$n.iter)) NA else as.numeric(v$n.iter); row$niter_val2 <- ni; row$trunc_val2 <- as.integer(!is.na(ni) && ni >= 100)
      row$conv_val2 <- if (is.null(v$convergence)) NA_integer_ else as.integer(v$convergence); row$err_val2 <- "" }
  } else if (task == "valq2conv") {
    v <- try({ fit <- GDINA(dat = X, Q = dfl_row(X, N), verbose = 0)
      valQ(fit = fit, index = "PVAF", iterative = "test.att", maxitr = 100, CDMconv = 0.0001, verbose = FALSE) }, silent = TRUE)
    if (inherits(v, "try-error")) { row$niter <- NA; row$convergence <- NA }
    else { row$niter <- if (is.null(v$n.iter)) NA else as.numeric(v$n.iter); row$convergence <- if (is.null(v$convergence)) NA else as.integer(v$convergence) }
  }
  if (!is.null(done)) {
    if (!setequal(names(row), names(done))) stop("Output schema differs from archived file: ", f)
    row <- row[, names(done), drop = FALSE]
  }
  write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f), append = file.exists(f)); n_new <- n_new + 1L
}
cat(sprintf("task %s %s COMPLETE: %d replications x %d cells (%d new this run)\n", task, Qn, R, nrow(CELLS), n_new))
