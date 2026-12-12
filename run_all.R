# run_all.R -- project-root driver. Run from the package root. Creates data/, cmp/, off/, results/ and regenerates
# every result file used by the manuscript; each step is resumable and skips completed work.
# Order: 1 gen_run_R.R (data + original method + selector; QI 200, QII 100)  2 run_sim.R rotation/errors/randomgs (1000)
#        3 regen_sim24.R (Simulations II, IV; 400)  4 run_official.R pak/mck/dfl/valq2 (official cdmTools/GDINA)
#        5 pipeline_perm.R  6 paired_agg.R + agg_official.R + aggregate.R  7 compute_remainder.R  8 make_figure.R
setwd(dirname(normalizePath(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])))); dir.create("results",showWarnings=FALSE)
run <- function(...) { cmd <- paste("Rscript", ...); cat(">>", cmd, "\n"); system(cmd) }
for (c in 1:9) run("code/gen_run_R.R QI 200", c); run("code/gen_run_R.R QII 100")
for (s in c("rotation","errors","randomgs")) run(sprintf("code/run_sim.R %s 1000", s))
run("code/regen_sim24.R 400 1e9")
for (task in c("pak","mck","dfl","valq2")) { Rn <- c(pak=100,mck=20,dfl=50,valq2=50)[task]; repeat { out <- system(sprintf("Rscript code/run_official.R %s QI %d 1e9", task, Rn), intern=TRUE); if (any(grepl("COMPLETE", out))) break } }
for (task in c("dfl","valq2")) repeat { out <- system(sprintf("Rscript code/run_official.R %s QII 30 1e9", task), intern=TRUE); if (any(grepl("COMPLETE", out))) break }
run("code/pipeline_perm.R"); run("code/paired_agg.R"); run("code/agg_official.R"); run("code/aggregate.R"); run("code/compute_remainder.R"); run("code/make_figure.R")
