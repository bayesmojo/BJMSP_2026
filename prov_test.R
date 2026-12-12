src <- readLines("simulation3_proposed_QI.R"); end <- grep("^args <- commandArgs", src)[1]; eval(parse(text = src[1:(end-1)]))
worker <- function(t, N, rho) { set.seed(2000L + t); X <- simulate_NIDA(Q_I, N, rho); q_accuracy(estimate_Q_proposed(X, K), Q_I) }
acc <- sapply(1:600, function(t) worker(t, 500L, 0.5))
cat(sprintf("ARCHIVED simulation3 (own seeds 2000+t), rho=0.5 N=500, 600 reps: mean %.4f (MCSE %.4f)   [Table 4 says .926; new run said .899]\n", mean(acc), sd(acc)/sqrt(600)))
