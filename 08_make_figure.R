################################################################################
# 08_make_figure.R
#
# Figure 1: distribution of the proposed method's entry accuracy over the 1,000
# replications of the rotation study (boxplots, varimax start) with the cell
# means of the promax start and of the random g_k, s_k study overlaid.
# Reads  results/rotation_*.csv, results/randomgs_*.csv (02_run_sim.R)
# Output : figure_recovery.pdf (package root)
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))

# Cairo embeds the font used for Greek rho instead of relying on a viewer's Symbol font.
use_cairo <- isTRUE(capabilities("cairo"))
if (use_cairo) grDevices::cairo_pdf("figure_recovery.pdf", width = 9, height = 3.4) else
  grDevices::pdf("figure_recovery.pdf", width = 9, height = 3.4)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
for (r in rhos) {
  acc <- lapply(Ns, function(N) read.csv(sprintf("results/rotation_rho%.1f_N%d.csv", r, N))$acc_varimax)
  pm  <- sapply(Ns, function(N) mean(read.csv(sprintf("results/rotation_rho%.1f_N%d.csv", r, N))$acc_promax))
  rg  <- sapply(Ns, function(N) mean(read.csv(sprintf("results/randomgs_rho%.1f_N%d.csv", r, N))$acc_randomgs))
  boxplot(acc, names = Ns, ylim = c(0.6, 1), xlab = "Sample size I", ylab = "Q-matrix recovery accuracy",
          main = if (use_cairo) as.expression(bquote(rho == .(r))) else sprintf("rho = %.1f", r),
          col = "grey90", outline = TRUE, cex = 0.5)
  lines(1:3, sapply(acc, mean), type = "b", pch = 16, lwd = 2)
  lines(1:3, pm, type = "b", pch = 17, lwd = 1.5, lty = 2)
  lines(1:3, rg, type = "b", pch = 15, lwd = 1.5, lty = 3)
  if (r == rhos[1]) legend("bottomright", bty = "n", cex = 0.85, lty = c(1, 2, 3), pch = c(16, 17, 15), lwd = c(2, 1.5, 1.5),
       legend = c("Proposed (varimax), mean", "Promax start, mean", "Random g, s, mean"))
}
dev.off(); cat("written: figure_recovery.pdf\n")
