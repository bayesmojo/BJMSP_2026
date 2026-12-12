# Portable entry point. Rscript run_all.R [verify|tables|full]
# verify (default): archived-data checks, reaggregation and targeted seed replays.
# tables: rebuild displayed tables/figure from archived output, without model fits.
# full: reproduce all Monte Carlo/comparator runs at the original seeds (slow).
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
ROOT <- dirname(script); setwd(ROOT)
args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "verify"
stopifnot(mode %in% c("verify", "tables", "full"))
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step <- function(script, ...) {
  a <- c(shQuote(file.path(ROOT, "code", script)), ...)
  cat("\n>>", script, paste(..., collapse = " "), "\n")
  status <- system2(RSCRIPT, a)
  if (!identical(as.integer(status), 0L)) stop("Step failed (no automatic retry): ", script)
}
if (mode == "full") {
  pkgs <- c("cdmTools", "GDINA", "psych", "sirt", "CDM")
  ok <- vapply(pkgs, function(p) tryCatch(requireNamespace(p, quietly = TRUE), error = function(e) FALSE), logical(1))
  if (any(!ok)) stop("Install compatible packages before a full rerun: ", paste(pkgs[!ok], collapse = ", "))
  step("01_generate_and_proposed.R", "QI", "1000")
  step("01_generate_and_proposed.R", "QII", "100")
  for (s in c("rotation", "errors", "randomgs")) step("02_run_sim.R", s, "1000")
  step("03_regen_sim24.R", "1000")
  step("04_run_official.R", "pak", "QI", "100")
  step("04_run_official.R", "mck2", "QI", "20")
  for (Qn in c("QI", "QII")) for (task in c("dfl", "valq2"))
    step("04_run_official.R", task, Qn, if (Qn == "QI") "50" else "30")
  step("05_pipeline_perm.R")
  step("09_empirical_fraction.R")
  step("12_pa_design.R", "--mode=full", "--engine=official")
}
step("06_aggregate.R")
step("07_compute_remainder.R")
step("08_make_figure.R")
step("11_population_check.R")
step("12_pa_design.R", if (mode == "verify") "--mode=verify" else "--mode=summarize", "--engine=base")
step("13_verify_archive.R")
if (mode == "verify") step("14_replay_archived.R")
step("10_record_environment.R", paste0("current_", mode))
cat("\nCompleted mode:", mode, ". Original Monte Carlo output and its original environment record remain identified separately.\n")
