source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R"))
pdf("figure_recovery.pdf", width = 9, height = 3.4); par(mfrow = c(1,3), mar = c(4,4,2.5,1))
for (r in rhos) {
  acc <- lapply(Ns, function(N) read.csv(sprintf("results/rotation_rho%.1f_N%d.csv", r, N))$acc_varimax)
  pm  <- sapply(Ns, function(N) mean(read.csv(sprintf("results/rotation_rho%.1f_N%d.csv", r, N))$acc_promax))
  rg  <- sapply(Ns, function(N) mean(read.csv(sprintf("results/randomgs_rho%.1f_N%d.csv", r, N))$acc_randomgs))
  boxplot(acc, names = Ns, ylim = c(0.6, 1), xlab = "Sample size I", ylab = "Q-matrix recovery accuracy",
          main = bquote(rho == .(r)), col = "grey90", outline = TRUE, cex = 0.5)
  lines(1:3, sapply(acc, mean), type = "b", pch = 16, lwd = 2)
  lines(1:3, pm, type = "b", pch = 17, lwd = 1.5, lty = 2)
  lines(1:3, rg, type = "b", pch = 15, lwd = 1.5, lty = 3)
  if (r == rhos[1]) legend("bottomright", bty = "n", cex = 0.85, lty = c(1,2,3), pch = c(16,17,15), lwd = c(2,1.5,1.5),
       legend = c("Proposed (varimax), mean", "Promax start, mean", "Random g, s, mean"))
}
dev.off(); cat("figure written\n")
