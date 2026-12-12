################################################################################
# 06_aggregate.R
#
# Assembles Tables 4 to 7 and every number quoted in Sections 4.1.1 to 4.1.5
# from the result files written by scripts 01 to 05. No estimation is done here.
# Reads  cmp/R_QI_*.csv, cmp/R_QII_*.csv          (01: Simulation I; known-K runs)
#        off/sim24_regen.csv                      (03: Simulations II, IV)
#        results/{rotation,errors,randomgs}_*.csv (02: Simulations III, V, VI; Table 7)
#        off/pipeline_perm_QI.csv                 (05: selector, Stage 2 at K_hat)
#        off/pak_QI.csv, off/mck2_QI.csv          (04: Table 5)
#        off/dfl_QI.csv, off/dfl_QII.csv,
#        off/valq2_QI.csv, off/valq2_QII.csv      (04: Table 6)
#        off/valq2conv_<Q>.csv                    (04, optional: convergence codes; valq2 now records them itself)
# Writes tables/table4_simulation_results.csv, tables/table5_dimension_selection.csv,
#        tables/table6_dfl_comparison.csv, tables/table7_error_rates.csv,
#        tables/text_section_4_1_1.txt, ..._4_1_2.txt, ..._4_1_4.txt, ..._4_1_5.txt
# Conventions (as in the paper): Table 5 rates are per attempted data set on the
# first 20 replications of each cell, a modelcompK call that terminated with an
# error counts as an incorrect selection, and Stage 2 accuracies and agreement
# counts use the replications with a completed call. Table 6 averages the
# proposed and the validated estimates over the replications with a returned
# validation result and the DFL estimates over all attempted replications.
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))
dir.create("tables", showWarnings = FALSE)

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
need <- function(f) { if (!file.exists(f)) stop("missing result file: ", f); read.csv(f, stringsAsFactors = FALSE) }
read_cells <- function(pattern) { out <- NULL
  for (i in seq_len(nrow(CELLS))) { d <- need(sprintf(pattern, CELLS$rho[i], CELLS$N[i])); d$rho <- CELLS$rho[i]; d$N <- CELLS$N[i]; out <- rbind(out, d) }
  out }
cellstat <- function(d, col, fun = mean) vapply(seq_len(nrow(CELLS)), function(i) {
  x <- d[d$rho == CELLS$rho[i] & d$N == CELLS$N[i], col]; if (length(x)) as.numeric(fun(x)) else NA_real_ }, numeric(1))
wide <- function(label, v, R) data.frame(Simulation = label, rho = rhos, I500 = v[CELLS$N == 500L], I1000 = v[CELLS$N == 1000L],
                                         I2000 = v[CELLS$N == 2000L], R = min(R))
show <- function(title, x, digits = 3) { cat("\n==", title, "==\n"); print(x, row.names = FALSE, digits = digits) }
save_text <- function(name, lines) { writeLines(lines, file.path("tables", name)); cat(lines, sep = "\n") }

## ---------------------------------------------------------------- Table 4
cmpI <- read_cells("cmp/R_QI_rho%.1f_N%d.csv"); cmpII <- read_cells("cmp/R_QII_rho%.1f_N%d.csv")
rot <- read_cells("results/rotation_rho%.1f_N%d.csv"); err <- read_cells("results/errors_rho%.1f_N%d.csv"); rgs <- read_cells("results/randomgs_rho%.1f_N%d.csv")
s24 <- need("off/sim24_regen.csv")
cnt <- function(d, col) cellstat(d, col, length)
t4 <- rbind(wide("I",   cellstat(cmpI, "K_perm", function(x) mean(x == 4)), cnt(cmpI, "K_perm")),
            wide("II",  cellstat(s24, "simII_hardcut"),      cnt(s24, "simII_hardcut")),
            wide("III", cellstat(rot, "acc_varimax"),        cnt(rot, "acc_varimax")),
            wide("IV",  cellstat(s24, "simIV_proposed_QII"), cnt(s24, "simIV_proposed_QII")),
            wide("V",   cellstat(rot, "acc_promax"),         cnt(rot, "acc_promax")),
            wide("VI",  cellstat(rgs, "acc_randomgs"),       cnt(rgs, "acc_randomgs")))
write.csv(t4, "tables/table4_simulation_results.csv", row.names = FALSE)
show("Table 4: simulation results (R = replications per cell)", t4)

## ---------------------------------------------------------------- Table 5
pp <- need("off/pipeline_perm_QI.csv"); pk <- need("off/pak_QI.csv"); mk <- need("off/mck2_QI.csv")
n_paired <- 20L; t5 <- NULL; agree <- c(AIC_agree = 0, AIC_agree_correct = 0, BIC_agree = 0, BIC_agree_correct = 0, n_evaluated = 0)
for (i in seq_len(nrow(CELLS))) { rho <- CELLS$rho[i]; N <- CELLS$N[i]
  o <- pp[pp$rho == rho & pp$N == N & pp$rep <= n_paired, ]; p <- pk[pk$rho == rho & pk$N == N & pk$rep <= n_paired, ]
  m <- mk[mk$rho == rho & mk$N == N & mk$rep <= n_paired, ]
  d <- merge(merge(o, p, by = c("rho", "N", "rep")), m, by = c("rho", "N", "rep")); n_att <- nrow(d)
  if (n_att != n_paired || anyDuplicated(d$rep)) stop(sprintf("cell rho=%.1f I=%d: incomplete or duplicated first-%d paired records", rho, N, n_paired))
  common_columns <- c("K_perm", "K_paK", "K_AIC", "K_BIC", "acc_pipe_perm", "acc_pipe_paK", "acc_pipe_AIC", "acc_pipe_BIC")
  ok <- complete.cases(d[, common_columns]); dd <- d[ok, ]
  rate <- function(Kv) sum(!is.na(Kv) & Kv == 4) / n_att          # error = incorrect selection
  t5 <- rbind(t5, data.frame(rho = rho, N = N, n_attempted = n_att, n_ok = sum(ok),
    sel_selector = rate(d$K_perm), sel_paK = rate(d$K_paK), sel_AIC = rate(d$K_AIC), sel_BIC = rate(d$K_BIC),
    stage2_selector = mean(dd$acc_pipe_perm), stage2_paK = mean(dd$acc_pipe_paK), stage2_AIC = mean(dd$acc_pipe_AIC), stage2_BIC = mean(dd$acc_pipe_BIC),
    paK_under = mean(d$K_paK < 4, na.rm = TRUE), AIC_under = mean(dd$K_AIC < 4), AIC_over = mean(dd$K_AIC > 4),
    BIC_under = mean(dd$K_BIC < 4), BIC_over = mean(dd$K_BIC > 4)))
  agA <- dd$K_perm == dd$K_paK & dd$K_paK == dd$K_AIC; agB <- dd$K_perm == dd$K_paK & dd$K_paK == dd$K_BIC
  agree <- agree + c(sum(agA), sum(agA & dd$K_AIC == 4), sum(agB), sum(agB & dd$K_BIC == 4), nrow(dd)) }
write.csv(t5, "tables/table5_dimension_selection.csv", row.names = FALSE)
show("Table 5: P(K_hat = 4) per attempted data set and Stage 2 accuracy at the selected K (first 20 replications, paired)",
     t5[, c("rho", "N", "n_attempted", "n_ok", "sel_selector", "sel_paK", "sel_AIC", "sel_BIC", "stage2_selector", "stage2_paK", "stage2_AIC", "stage2_BIC")])
mcse <- function(p, n) sqrt(p * (1 - p) / n)

## ---------------------------------------------------------------- Section 4.1.1 text
sel_full <- data.frame(CELLS, R = cnt(cmpI, "K_perm"), selector = cellstat(cmpI, "K_perm", function(x) mean(x == 4)),
  under = cellstat(cmpI, "K_perm", function(x) mean(x < 4)), over = cellstat(cmpI, "K_perm", function(x) mean(x > 4)))
pak_full <- data.frame(CELLS, R = cellstat(pk, "K_paK", function(x) sum(!is.na(x))), paK = cellstat(pk, "K_paK", function(x) mean(x == 4, na.rm = TRUE)))
e2e <- data.frame(CELLS, R = cnt(pp, "rep"), end_to_end = cellstat(pp, "acc_pipe_perm"), known_K = cellstat(pp, "acc_knownK"))
e2e$cost <- e2e$known_K - e2e$end_to_end
lines <- c("Section 4.1.1",
  sprintf("Monte Carlo SE of a proportion at n = 20: up to %.3f; at n = 100: up to %.3f; at n = 200: up to %.3f", mcse(.5, 20), mcse(.5, 100), mcse(.5, 200)),
  "", "Permutation selector on all replications (Table 4, row I), with the direction of its errors:",
  capture.output(print(sel_full, row.names = FALSE, digits = 3)),
  "", "Parallel analysis (cdmTools::paK) on all its replications:",
  capture.output(print(pak_full, row.names = FALSE, digits = 3)),
  "", "Paired first-20 comparison, error direction (paK under-selects; AIC/BIC on completed calls):",
  capture.output(print(t5[, c("rho", "N", "n_ok", "paK_under", "AIC_under", "AIC_over", "BIC_under", "BIC_over")], row.names = FALSE, digits = 2)),
  "", "Condition means of P(K_hat = 4) over the nine paired cells:",
  sprintf("  selector %.3f, paK %.3f, AIC %.3f, BIC %.3f", mean(t5$sel_selector), mean(t5$sel_paK), mean(t5$sel_AIC), mean(t5$sel_BIC)),
  "", sprintf("Agreement on the %d completed paired records: selector, paK and AIC agree on %d (%d of them on K = 4); selector, paK and BIC agree on %d (%d on K = 4)",
      as.integer(agree["n_evaluated"]), as.integer(agree["AIC_agree"]), as.integer(agree["AIC_agree_correct"]), as.integer(agree["BIC_agree"]), as.integer(agree["BIC_agree_correct"])),
  "", "Selector end-to-end accuracy (Stage 2 at its own K_hat) against known-K accuracy on the same replications:",
  capture.output(print(e2e, row.names = FALSE, digits = 3)))
save_text("text_section_4_1_1.txt", lines)

## ---------------------------------------------------------------- Table 6 and Section 4.1.2 text
t6 <- NULL; niter_all <- list(QI = numeric(0), QII = numeric(0))
for (Qn in c("QI", "QII")) { nmax <- if (Qn == "QI") 50L else 30L
  dfl <- need(sprintf("off/dfl_%s.csv", Qn)); val <- need(sprintf("off/valq2_%s.csv", Qn)); cmpQ <- if (Qn == "QI") cmpI else cmpII
  conv_f <- sprintf("off/valq2conv_%s.csv", Qn)
  conv <- if ("conv_val2" %in% names(val)) data.frame(rho = val$rho, N = val$N, rep = val$rep, convergence = val$conv_val2) else
    if (file.exists(conv_f)) read.csv(conv_f) else NULL
  for (i in seq_len(nrow(CELLS))) { rho <- CELLS$rho[i]; N <- CELLS$N[i]
    d <- dfl[dfl$rho == rho & dfl$N == N & dfl$rep <= nmax, ]; v <- val[val$rho == rho & val$N == N & val$rep <= nmax, ]
    o <- cmpQ[cmpQ$rho == rho & cmpQ$N == N & cmpQ$rep <= nmax, ]
    dv <- merge(o, v, by = "rep"); ok <- !is.na(dv$acc_val2); dd <- dv[ok, ]; diff <- dd$acc_prop - dd$acc_val2
    cv <- if (is.null(conv)) NULL else conv[conv$rho == rho & conv$N == N & conv$rep <= nmax, ]
    niter_all[[Qn]] <- c(niter_all[[Qn]], dd$niter_val2)
    t6 <- rbind(t6, data.frame(Q = Qn, rho = rho, N = N, n_attempted = nrow(v), n = sum(ok),
      proposed = mean(dd$acc_prop), dfl_row = mean(d$acc_dflrow, na.rm = TRUE), dfl_loaddiff = mean(d$acc_dflld, na.rm = TRUE), dfl_validated = mean(dd$acc_val2),
      diff_proposed_minus_validated = mean(diff), se_diff = sd(diff) / sqrt(length(diff)),
      fp_proposed = mean(dd$fp_prop), fn_proposed = mean(dd$fn_prop),
      fp_dfl_row = mean(d$fp_dflrow, na.rm = TRUE), fn_dfl_row = mean(d$fn_dflrow, na.rm = TRUE),
      fp_dfl_loaddiff = mean(d$fp_dflld, na.rm = TRUE), fn_dfl_loaddiff = mean(d$fn_dflld, na.rm = TRUE),
      fp_validated = mean(dd$fp_val2), fn_validated = mean(dd$fn_val2),
      row_proposed = if ("row_prop" %in% names(dd)) mean(dd$row_prop) else NA_real_,
      row_dfl_row = mean(d$row_dflrow, na.rm = TRUE), row_validated = mean(dd$row_val2),
      spurious_dfl_row = sum(d$fp_dflrow > 0, na.rm = TRUE), spurious_dfl_loaddiff = sum(d$fp_dflld > 0, na.rm = TRUE),
      val_failed = sum(!ok), niter_median = median(dd$niter_val2), niter_max = max(dd$niter_val2),
      conv_converged = if (is.null(cv)) NA_integer_ else sum(cv$convergence == 1, na.rm = TRUE),
      conv_other = if (is.null(cv)) NA_integer_ else sum(!is.na(cv$convergence) & cv$convergence != 1))) } }
write.csv(t6, "tables/table6_dfl_comparison.csv", row.names = FALSE)
show("Table 6: entry recovery, proposed method and the DFL procedure, with paired differences",
     t6[, c("Q", "rho", "N", "n", "proposed", "dfl_row", "dfl_loaddiff", "dfl_validated", "diff_proposed_minus_validated", "se_diff")])
tQI <- t6[t6$Q == "QI", ]; tQII <- t6[t6$Q == "QII", ]
row_prop_note <- if (all(is.na(tQI$row_proposed))) {
  ov <- mean(colMeans(err[, grep("^item", names(err))]))
  sprintf("  proposed method, whole q-vector recovery: cmp/ files carry no row_prop column (archived runs); the errors study gives %.3f over all cells and items", ov)
} else sprintf("  proposed method, whole q-vector recovery on the same replications: %.3f (mean over the Q_I cells)", mean(tQI$row_proposed))
lines <- c("Section 4.1.2",
  sprintf("Q_I means over the nine cells: proposed %.3f, DFL row-mean %.3f, DFL loading-difference %.3f, DFL validated %.3f",
          mean(tQI$proposed), mean(tQI$dfl_row), mean(tQI$dfl_loaddiff), mean(tQI$dfl_validated)),
  sprintf("Q_I paired difference proposed - validated: %.3f to %.3f; cells exceeding twice the SE: %d of 9",
          min(tQI$diff_proposed_minus_validated), max(tQI$diff_proposed_minus_validated), sum(tQI$diff_proposed_minus_validated > 2 * tQI$se_diff)),
  sprintf("Q_II: proposed leads in %d of 9 cells (by %s), trails in %d (by %s); leads exceeding twice the SE: %d",
          sum(tQII$diff_proposed_minus_validated > 0), paste(fmt(sort(tQII$diff_proposed_minus_validated[tQII$diff_proposed_minus_validated > 0])), collapse = ", "),
          sum(tQII$diff_proposed_minus_validated <= 0), paste(fmt(tQII$diff_proposed_minus_validated[tQII$diff_proposed_minus_validated <= 0]), collapse = ", "),
          sum(tQII$diff_proposed_minus_validated > 2 * tQII$se_diff)),
  sprintf("Validation returned a result for %d of %d Q_I and %d of %d Q_II data sets", sum(tQI$n), sum(tQI$n_attempted), sum(tQII$n), sum(tQII$n_attempted)),
  sprintf("Validation iterations over all replications with a result: Q_I median %s, max %d; Q_II median %s, max %d",
          fmt(median(niter_all$QI), 0), max(niter_all$QI), fmt(median(niter_all$QII), 0), max(niter_all$QII)),
  if (all(is.na(t6$conv_converged))) "Convergence codes not recorded (run task valq2conv of 04_run_official.R to record them)" else
    sprintf("Convergence codes (valq2conv): converged %d, other %d", sum(t6$conv_converged, na.rm = TRUE), sum(t6$conv_other, na.rm = TRUE)),
  sprintf("Spurious attributes on Q_I: DFL row-mean in %d of %d replications, loading-difference in %d of %d", sum(tQI$spurious_dfl_row), sum(tQI$n_attempted),
          sum(tQI$spurious_dfl_loaddiff), sum(tQI$n_attempted)),
  sprintf("False negative rate on Q_I: DFL row-mean %.2f to %.2f, after validation %.2f to %.2f", min(tQI$fn_dfl_row), max(tQI$fn_dfl_row), min(tQI$fn_validated), max(tQI$fn_validated)),
  sprintf("Proposed method on these replications (Q_I): false positive rate up to %.2f (rho = 0.5: %s), false negative rate up to %.2f",
          max(tQI$fp_proposed), paste(fmt(tQI$fp_proposed[tQI$rho == 0.5], 2), collapse = ", "), max(tQI$fn_proposed)),
  sprintf("Whole q-vector recovery on Q_I: DFL row-mean %.2f (mean over cells), after validation %.2f to %.2f", mean(tQI$row_dfl_row), min(tQI$row_validated), max(tQI$row_validated)),
  row_prop_note,
  "", "Per cell:", capture.output(print(t6[, c("Q", "rho", "N", "n", "fp_proposed", "fn_proposed", "fp_dfl_row", "fn_dfl_row", "fp_validated", "fn_validated", "row_dfl_row", "row_validated", "niter_median", "niter_max")], row.names = FALSE, digits = 3)))
conv_lines <- character(0)
for (Qn in c("QI", "QII")) { vf <- sprintf("off/valq2_%s.csv", Qn); cf <- sprintf("off/valq2conv_%s.csv", Qn); cv <- NULL
  if (file.exists(vf)) { v <- read.csv(vf); if ("conv_val2" %in% names(v)) cv <- v$conv_val2 }
  if (is.null(cv) && file.exists(cf)) cv <- read.csv(cf)$convergence
  if (!is.null(cv)) { tb <- table(factor(cv[!is.na(cv)], levels = 1:4))
    conv_lines <- c(conv_lines, sprintf("valQ convergence on %s (%d returned runs): converged %d, loop of suggested Q-matrices %d, empty attribute %d, iteration limit %d",
      Qn, sum(!is.na(cv)), tb[["1"]], tb[["2"]], tb[["3"]], tb[["4"]])) } }
if (length(conv_lines)) lines <- c(lines, "", conv_lines)
save_text("text_section_4_1_2.txt", lines)

## ---------------------------------------------------------------- Table 7 and Section 4.1.4 text
t7 <- data.frame(CELLS, R = cnt(err, "acc"), accuracy = cellstat(err, "acc"), false_positive = cellstat(err, "fp"), false_negative = cellstat(err, "fn"))
write.csv(t7, "tables/table7_error_rates.csv", row.names = FALSE)
show("Table 7: false positive and false negative rates of the proposed method, Q_I", t7)
item_cols <- grep("^item", names(err), value = TRUE); m_j <- rowSums(Q_I)
by_rho <- NULL; per_item <- NULL
for (rho in rhos) { cellmeans <- t(sapply(Ns, function(N) colMeans(err[err$rho == rho & err$N == N, item_cols])))
  v <- colMeans(cellmeans)                                  # averaged over the three sample sizes, equal weights
  by_rho <- rbind(by_rho, data.frame(rho = rho, m1 = mean(v[m_j == 1]), m2 = mean(v[m_j == 2]), m3 = mean(v[m_j == 3]), m4 = mean(v[m_j == 4])))
  per_item <- rbind(per_item, data.frame(rho = rho, item = seq_along(v), m_j = m_j, recovery = as.numeric(v), q = apply(Q_I, 1, paste, collapse = ""))) }
hardest <- do.call(rbind, lapply(rhos, function(r) { s <- per_item[per_item$rho == r, ]; s[order(s$recovery), ][1:3, ] }))
lines <- c("Section 4.1.4 (errors study, 1,000 replications per cell)",
  "Whole q-vector recovery by the number of required attributes m_j, averaged over sample sizes:", capture.output(print(by_rho, row.names = FALSE, digits = 3)),
  "", "Three hardest items per rho:", capture.output(print(hardest, row.names = FALSE, digits = 3)),
  "", "All items:", capture.output(print(per_item, row.names = FALSE, digits = 3)))
save_text("text_section_4_1_4.txt", lines)

## ---------------------------------------------------------------- Section 4.1.5 text
fixed <- cellstat(rot, "acc_varimax"); random <- cellstat(rgs, "acc_randomgs")
t45 <- data.frame(CELLS, fixed = fixed, random = random, difference = fixed - random)
lines <- c("Section 4.1.5", "Proposed method with the fixed design (Simulation III) and with g_k, s_k ~ U(0.05, 0.25) (Simulation VI):",
  capture.output(print(t45, row.names = FALSE, digits = 3)),
  sprintf("random design: recovery %.2f to %.2f, from %.2f to %.2f below the fixed design", min(random), max(random), min(fixed - random), max(fixed - random)),
  sprintf("fixed design parameters: mean g = %.3f, mean s = %.3f, mean d = %.3f; U(0.05, 0.25) draws: mean g = mean s = 0.15, mean d = 0.70",
          mean(0.2 * c(.8, .6, .4, .2)), mean(0.15 * (1 - c(.8, .6, .4, .2))), mean(1 - 0.2 * c(.8, .6, .4, .2) - 0.15 * (1 - c(.8, .6, .4, .2)))))
## expected column scales r_k = d_k / (g_k + d_k mu_k) under the fixed design and under the uniform draws
mu <- c(.8, .6, .4, .2); gf <- 0.2 * mu; sf <- 0.15 * (1 - mu); df <- 1 - sf - gf
set.seed(1); gu <- runif(2e5, .05, .25); su <- runif(2e5, .05, .25); du <- 1 - su - gu
r_fixed <- df / (gf + df * mu); r_unif <- sapply(mu, function(m) mean(du / (gu + du * m)))
lines <- c(lines, sprintf("column scales r_k, fixed design: %s; expected under U(0.05, 0.25) draws: %s",
  paste(sprintf("%.2f", r_fixed), collapse = ", "), paste(sprintf("%.2f", r_unif), collapse = ", ")))
## lower tail of Simulation III at rho = 0.5 (Figure 1): replications below the lower whisker of the boxplot
n1 <- sum(Q_I == 1); n0 <- sum(Q_I == 0)
for (N in Ns) { d <- read.csv(sprintf("results/errors_rho0.5_N%d.csv", N)); q <- quantile(d$acc, c(.25, .75)); lo <- d$acc < q[1] - 1.5 * diff(q)
  fpn <- d$fp[lo] * n0; fnn <- d$fn[lo] * n1
  lines <- c(lines, sprintf("rho = 0.5, I = %d: %d replications below the lower whisker; spurious entries %.1f (%d to %d), missed entries %.1f (%d to %d), with a spurious attribute alone: %d",
    N, sum(lo), mean(fpn), round(min(fpn)), round(max(fpn)), mean(fnn), round(min(fnn)), round(max(fnn)), sum(fnn == 0))) }
save_text("text_section_4_1_5.txt", lines)
cat("\nTables written to tables/\n")
