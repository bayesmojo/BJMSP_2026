# Record the CURRENT environment without overwriting the historical run's record.
# Rscript code/10_record_environment.R [label=current]
# Historical build/session_info*.txt and cran_sources.md5 remain unchanged.
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
ROOT <- dirname(dirname(script)); setwd(ROOT)
args <- commandArgs(TRUE); label <- if (length(args)) args[1] else "current"
if (!grepl("^[A-Za-z0-9_-]+$", label)) stop("Use a simple alphanumeric label.")
dir.create("build", showWarnings = FALSE)
pkgs <- c("cdmTools", "GDINA", "sirt", "psych", "CDM", "GPArotation", "parallel")
rows <- lapply(pkgs, function(p) {
  ver <- tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
  status <- tryCatch({ loadNamespace(p); "loadable" }, error = function(e) conditionMessage(e))
  data.frame(package = p, version = ver, status = status)
})
d <- do.call(rbind, rows)
write.csv(d, file.path("build", paste0("packages_", label, ".csv")), row.names = FALSE)
lines <- c("This is the current verification/rerun environment, not the historical Monte Carlo environment.",
           capture.output(print(d, row.names = FALSE)), "", capture.output(sessionInfo()))
target <- file.path("build", paste0("session_info_", label, ".txt"))
writeLines(lines, target); cat("Recorded", target, "\n")
