source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); cellfile <- function(s,r,N) sprintf("results/%s_rho%.1f_N%d.csv",s,r,N)
cat("=== STAGE I: P(Khat=4) selector vs parallel analysis; and Khat distribution ===\n")
s1 <- NULL; dist <- NULL
for (r in rhos) for (N in Ns) { d <- read.csv(cellfile("stage1",r,N))
  s1 <- rbind(s1, data.frame(rho=r,N=N, perm=mean(d$K_perm==4), pa=mean(d$K_pa==4), agree=mean(d$K_perm==d$K_pa),
                              both_correct=mean(d$K_perm==4 & d$K_pa==4)))
  dist <- rbind(dist, data.frame(rho=r,N=N, perm_under=mean(d$K_perm<4), perm_over=mean(d$K_perm>4),
                                  pa_under=mean(d$K_pa<4), pa_over=mean(d$K_pa>4))) }
print(s1, row.names=FALSE, digits=3); cat("\n-- Khat distribution (under = <4, over = >4) --\n"); print(dist, row.names=FALSE, digits=3)
cat("\n=== ERROR BREAKDOWN (Q_I): acc, FP rate, FN rate ===\n")
eb <- NULL; item <- NULL
for (r in rhos) for (N in Ns) { d <- read.csv(cellfile("errors",r,N))
  eb <- rbind(eb, data.frame(rho=r,N=N, acc=mean(d$acc), fp=mean(d$fp), fn=mean(d$fn)))
  item <- rbind(item, data.frame(rho=r, N=N, t(colMeans(d[,grep("^item",names(d))])))) }
print(eb, row.names=FALSE, digits=3)
cat("\n-- item-level whole-row recovery, averaged over N, by rho; grouped by m_j (Q_I rows 1-4:m=1, 5-10:m=2, 11-14:m=3, 15:m=4) --\n")
m <- rowSums(Q_I); for (r in rhos) { sub <- item[item$rho==r, grep("^item",names(item))]; v <- colMeans(sub)
  cat(sprintf("rho=%.1f: m=1 %.3f  m=2 %.3f  m=3 %.3f  m=4 %.3f\n", r, mean(v[m==1]), mean(v[m==2]), mean(v[m==3]), mean(v[m==4]))) }
cat("\n-- per-item (rho=0.3, N=1000) --\n"); sub <- item[item$rho==0.3 & item$N==1000, grep("^item",names(item))]; print(round(unlist(sub),3))
cat("\n=== RANDOM g/s vs fixed (fixed = varimax column of rotation sim, same seeds) ===\n")
rg <- NULL
for (r in rhos) for (N in Ns) { d <- read.csv(cellfile("randomgs",r,N)); f <- read.csv(cellfile("rotation",r,N))
  rg <- rbind(rg, data.frame(rho=r,N=N, fixed=mean(f$acc_varimax), random=mean(d$acc_randomgs))) }
print(rg, row.names=FALSE, digits=3)
write.csv(s1,"results/summary_stage1.csv",row.names=FALSE); write.csv(dist,"results/summary_khat.csv",row.names=FALSE)
write.csv(eb,"results/summary_errors.csv",row.names=FALSE); write.csv(item,"results/summary_items.csv",row.names=FALSE)
write.csv(rg,"results/summary_randomgs.csv",row.names=FALSE)
