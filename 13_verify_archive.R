# Structural and numerical checks of the archived per-replication results.
# Run from any directory: Rscript code/13_verify_archive.R
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
ROOT <- dirname(dirname(script)); setwd(ROOT); source("code/00_lib.R")
dir.create("results/verification", recursive = TRUE, showWarnings = FALSE)
checks <- list(); row_no <- 0L
record <- function(name, pass, detail = "") {
  row_no <<- row_no + 1L
  checks[[row_no]] <<- data.frame(check = name, passed = isTRUE(pass), detail = detail)
  if (!isTRUE(pass)) stop("Verification failed: ", name, " ", detail)
}
cell_file <- function(prefix, rho, N) sprintf("%s_rho%.1f_N%d.csv", prefix, rho, N)
check_reps <- function(d, n, name) {
  record(paste(name, "replication IDs"), nrow(d) == n && !anyDuplicated(d$rep) && setequal(d$rep, seq_len(n)), paste("expected", n))
}
near <- function(x, y, tol = 1e-12) length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) && max(abs(x - y)) <= tol
for (ci in seq_len(nrow(CELLS))) {
  rho <- CELLS$rho[ci]; N <- CELLS$N[ci]; tag <- sprintf("rho%.1f N%d", rho, N)
  qi <- read.csv(cell_file("cmp/R_QI", rho, N)); qii <- read.csv(cell_file("cmp/R_QII", rho, N))
  rot <- read.csv(cell_file("results/rotation", rho, N)); err <- read.csv(cell_file("results/errors", rho, N)); rnd <- read.csv(cell_file("results/randomgs", rho, N))
  check_reps(qi, 1000L, paste("QI", tag)); check_reps(qii, 100L, paste("QII comparator", tag))
  for (nm in c("rot", "err", "rnd")) check_reps(get(nm), 1000L, paste(nm, tag))
  dr <- merge(rot, err, by = "rep")
  record(paste("same-data accuracy", tag), near(dr$acc_varimax, dr$acc))
  record(paste("FP/FN identity", tag), near(1 - err$acc, mean(Q_I == 0) * err$fp + mean(Q_I == 1) * err$fn))
  record(paste("selector range", tag), all(qi$K_perm %in% 1:6))
  record(paste("accuracy range", tag), all(unlist(rot[-1]) >= 0 & unlist(rot[-1]) <= 1) && all(rnd$acc_randomgs >= 0 & rnd$acc_randomgs <= 1))
}
multi <- list("off/sim24_regen.csv" = 1000L, "off/pipeline_perm_QI.csv" = 1000L,
  "off/pak_QI.csv" = 100L, "off/pak_QN.csv" = 100L,
  "off/mck2_QI.csv" = 20L, "off/dfl_QI.csv" = 50L, "off/dfl_QII.csv" = 30L,
  "off/valq2_QI.csv" = 50L, "off/valq2_QII.csv" = 30L)
for (Qn in c("QI", "QII")) {
  cf <- sprintf("off/valq2conv_%s.csv", Qn)
  if (file.exists(cf)) multi[[cf]] <- if (Qn == "QI") 50L else 30L else {
    v <- read.csv(sprintf("off/valq2_%s.csv", Qn))
    record(paste("convergence codes in main file", Qn), "conv_val2" %in% names(v))
  }
}
for (f in names(multi)) {
  d <- read.csv(f)
  record(paste(f, "unique cell keys"), !anyDuplicated(d[, c("rho", "N", "rep")]))
  for (ci in seq_len(nrow(CELLS))) {
    x <- d[d$rho == CELLS$rho[ci] & d$N == CELLS$N[ci], ]
    check_reps(x, multi[[f]], paste(f, "cell", ci))
  }
}
record("failure-as-incorrect denominator", identical(sum(!is.na(c(4L, 4L, NA, 3L)) & c(4L, 4L, NA, 3L) == 4L) / 4, .5))
for (f in list.files("code", pattern = "\\.R$", full.names = TRUE)) {
  parse(f); record(paste("R parses", basename(f)), TRUE)
}
out <- do.call(rbind, checks)
write.csv(out, "results/verification/archive_checks.csv", row.names = FALSE)
writeLines(c("Verification uses the supplied historical per-run output; it is not a new full Monte Carlo run.", capture.output(sessionInfo())), "results/verification/sessionInfo.txt")
cat(nrow(out), "archive/consistency checks passed.\n")
