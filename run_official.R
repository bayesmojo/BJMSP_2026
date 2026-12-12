# run_official.R <task> <QI|QII> <R> [budget_sec]   task: pak | mck | dfl | valq
# Official cdmTools/GDINA functions on the R-generated datasets (paired with the original method).
# Resumable: appends one row per completed rep to off/<task>_<Q>.csv, stops at budget; rerun to continue.
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); suppressMessages({library(cdmTools); library(GDINA)})
args <- commandArgs(TRUE); task <- args[1]; Qn <- args[2]; R <- as.integer(args[3]); budget <- if (length(args) >= 4) as.numeric(args[4]) else 215
Qt <- if (Qn == "QI") Q_I else Q_II; dir.create("off", showWarnings = FALSE); f <- sprintf("off/%s_%s.csv", task, Qn)
done <- if (file.exists(f)) read.csv(f) else NULL
grid <- expand.grid(N = Ns, rho = rhos); grid <- grid[order(grid$rho, grid$N), ]
q_acc_pad <- function(Qh, Qt) { Qh <- as.matrix(Qh); m <- max(ncol(Qh), ncol(Qt)); pad <- function(M) cbind(M, matrix(0L, nrow(M), m - ncol(M)))
  A <- pad(Qh); B <- pad(Qt); P <- all_perms(m); best <- -1; for (i in 1:nrow(P)) best <- max(best, mean(A[, P[i,]] == B)); best }
load_X <- function(rho, N, t) as.matrix(read.table(sprintf("data/%s_rho%.1f_N%d_r%03d.csv", Qn, rho, N, t), sep = ","))
eb <- function(Qh) { m <- error_breakdown(Qh, Qt); c(acc = m$acc, fp = m$fp, fn = m$fn, row = mean(m$item_ok)) }
t0 <- Sys.time(); n_new <- 0L
for (ci in 1:9) for (t in 1:R) {
  rho <- grid$rho[ci]; N <- grid$N[ci]
  if (!is.null(done) && any(done$rho == rho & done$N == N & done$rep == t)) next
  if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) { cat(sprintf("budget reached after %d new reps\n", n_new)); quit(save = "no") }
  X <- load_X(rho, N, t); set.seed(7e5 + 1e3 * ci + t); row <- data.frame(rho = rho, N = N, rep = t)
  if (task == "pak") {
    pa <- try(paK(dat = X, R = 100, fa = "pc", cor = "cor", cutoff = "mean", plot = FALSE, verbose = FALSE, seed = 7e5 + t), silent = TRUE)
    row$K_paK <- if (inherits(pa, "try-error")) NA_integer_ else as.integer(pa$sug.K[1])
    row$acc_pipe_paK <- if (is.na(row$K_paK)) NA_real_ else q_acc_pad(estimate_Q(X, row$K_paK, "varimax"), Qt)
  } else if (task == "mck") {
    mc <- try(modelcompK(dat = X, exploreK = 1:6, stop = "none", val.Q = TRUE, verbose = FALSE), silent = TRUE)
    if (inherits(mc, "try-error")) { row$K_AIC <- NA_integer_; row$K_BIC <- NA_integer_; row$acc_pipe_BIC <- NA_real_; row$acc_pipe_AIC <- NA_real_ }
    else { row$K_AIC <- as.integer(mc$sug.K["AIC"]); row$K_BIC <- as.integer(mc$sug.K["BIC"])
      row$acc_pipe_BIC <- q_acc_pad(estimate_Q(X, row$K_BIC, "varimax"), Qt); row$acc_pipe_AIC <- q_acc_pad(estimate_Q(X, row$K_AIC, "varimax"), Qt) }
  } else if (task == "dfl") {
    rt <- try(suppressWarnings(psych::tetrachoric(X, smooth = TRUE, correct = 0.5)$rho), silent = TRUE)
    for (crit in c("row","loaddiff")) { sfx <- if (crit == "row") "_dflrow" else "_dflld"
      e <- if (inherits(rt, "try-error")) rt else try(estQ(r = rt, K = 4, n.obs = N, criterion = crit, efa.args = list(cor = "tet", rotation = "oblimin", fm = "uls")), silent = TRUE)
      v <- if (inherits(e, "try-error")) c(acc=NA,fp=NA,fn=NA,row=NA) else eb(e$est.Q); for (nm in names(v)) row[[paste0(nm, sfx)]] <- v[[nm]] }
  } else if (task == "valq") {
    v <- try({ rt <- suppressWarnings(psych::tetrachoric(X, smooth = TRUE, correct = 0.5)$rho)
      q0 <- estQ(r = rt, K = 4, n.obs = N, criterion = "row", efa.args = list(cor = "tet", rotation = "oblimin", fm = "uls"))$est.Q
      fit <- GDINA(dat = X, Q = q0, verbose = 0); valQ(fit = fit, index = "PVAF", iterative = "test.att", maxitr = 5, CDMconv = 0.01, verbose = FALSE)$sug.Q }, silent = TRUE)
    vv <- if (inherits(v, "try-error")) c(acc=NA,fp=NA,fn=NA,row=NA) else eb(v); for (nm in names(vv)) row[[paste0(nm, "_dflval")]] <- vv[[nm]]
  } else if (task == "mck2") {   # modelcompK rerun with GENUINE sirt (no substitution)
    mc <- try(modelcompK(dat = X, exploreK = 1:6, stop = "none", val.Q = TRUE, verbose = FALSE), silent = TRUE)
    if (inherits(mc, "try-error")) { row$K_AIC <- NA_integer_; row$K_BIC <- NA_integer_; row$acc_pipe_BIC <- NA_real_; row$acc_pipe_AIC <- NA_real_; row$err <- gsub("[\n,]"," ",substr(as.character(mc),1,100)) }
    else { row$K_AIC <- as.integer(mc$sug.K["AIC"]); row$K_BIC <- as.integer(mc$sug.K["BIC"]); row$acc_pipe_BIC <- q_acc_pad(estimate_Q(X, row$K_BIC, "varimax"), Qt); row$acc_pipe_AIC <- q_acc_pad(estimate_Q(X, row$K_AIC, "varimax"), Qt); row$err <- "" }
  } else if (task == "valq2") {   # standalone valQ defaults, with diagnostics (audit 4.2)
    v <- try({ rt <- suppressWarnings(psych::tetrachoric(X, smooth = TRUE, correct = 0.5)$rho)
      q0 <- estQ(r = rt, K = 4, n.obs = N, criterion = "row", efa.args = list(cor = "tet", rotation = "oblimin", fm = "uls"))$est.Q
      fit <- GDINA(dat = X, Q = q0, verbose = 0); valQ(fit = fit, index = "PVAF", iterative = "test.att", maxitr = 100, CDMconv = 0.0001, verbose = FALSE) }, silent = TRUE)
    if (inherits(v, "try-error")) { row$acc_val2 <- NA; row$fp_val2 <- NA; row$fn_val2 <- NA; row$row_val2 <- NA; row$niter_val2 <- NA; row$trunc_val2 <- NA; row$err_val2 <- gsub("[\n,]", " ", substr(as.character(v), 1, 120)) }
    else { vv <- eb(v$sug.Q); row$acc_val2 <- vv[["acc"]]; row$fp_val2 <- vv[["fp"]]; row$fn_val2 <- vv[["fn"]]; row$row_val2 <- vv[["row"]]
      ni <- if (is.null(v$n.iter)) NA else as.numeric(v$n.iter); row$niter_val2 <- ni; row$trunc_val2 <- as.integer(!is.na(ni) && ni >= 100); row$err_val2 <- "" }
  }
  write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f), append = file.exists(f)); n_new <- n_new + 1L
}
cat(sprintf("task %s %s COMPLETE: %d reps x 9 cells (%d new this call)\n", task, Qn, R, n_new))
