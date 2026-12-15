# Targeted regeneration of archived records using their documented seeds.
# Runs without external packages. The command accepts package root as its first
# argument and output directory as its second argument. Neither archived CSVs nor
# manuscript data are modified.
args <- commandArgs(trailingOnly = TRUE)
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if(length(f)) return(normalizePath(f[1])); for(fr in rev(sys.frames())) if(!is.null(fr$ofile)) return(normalizePath(fr$ofile)); stop("Run with Rscript or source by filename") })()
ROOT <- normalizePath(if(length(args)) args[1] else file.path(dirname(this_file),".."))
OUT <- if (length(args)>1) args[2] else file.path(ROOT,"results","verification")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
source(file.path(ROOT,"code","00_lib.R"))
observed <- list()
add <- function(study,rho,N,t,metric,actual,expected) {
  observed[[length(observed)+1L]] <<- data.frame(study=study,rho=rho,N=N,rep=t,metric=metric,
      actual=actual,archived=expected,absolute_difference=abs(actual-expected),
      passed=isTRUE(abs(actual-expected)<1e-12))
}
read_row <- function(p,t) {
  d<-read.csv(file.path(ROOT,p)); z<-d[d$rep==t,,drop=FALSE]; stopifnot(nrow(z)==1L); z
}
hardcut <- function(X) {
  L<-fa_rotate(or_cosine_assoc(X),4L,"varimax"); Q<-(abs(L)>=.5)*1L
  for(j in seq_len(nrow(Q))) if(sum(Q[j,])==0L) Q[j,which.max(abs(L[j,]))]<-1L
  Q
}
t0<-proc.time()
for(ci in c(1L,9L)) for(t in c(1L,1000L)) {
  rho<-CELLS$rho[ci]; N<-CELLS$N[ci]; ir<-which(rhos==rho); iN<-which(Ns==N)
  set.seed(3e5+1e4*ir+1e3*iN+t)
  X<-simulate_NIDA(Q_I,N,rho); e<-error_breakdown(estimate_Q(X,K,"varimax"),Q_I)
  kk<-select_K(X,6L,100L)
  expected<-read_row(sprintf("cmp/R_QI_rho%.1f_N%d.csv",rho,N),t)
  for(m in c("acc","fp","fn")) add("cmp_QI",rho,N,t,m,e[[m]],expected[[paste0(m,"_prop")]])
  add("cmp_QI",rho,N,t,"K_perm",kk,expected$K_perm)
  if("row_prop" %in% names(expected)) add("cmp_QI",rho,N,t,"row_prop",mean(e$item_ok),expected$row_prop)

  set.seed(1e5*ir+1e3*iN+t)
  X<-simulate_NIDA(Q_I,N,rho)
  e<-error_breakdown(estimate_Q(X,K,"varimax"),Q_I)
  p<-q_accuracy(estimate_Q(X,K,"promax"),Q_I)
  er<-read_row(sprintf("results/rotation_rho%.1f_N%d.csv",rho,N),t)
  add("rotation",rho,N,t,"acc_varimax",e$acc,er$acc_varimax)
  add("rotation",rho,N,t,"acc_promax",p,er$acc_promax)
  ee<-read_row(sprintf("results/errors_rho%.1f_N%d.csv",rho,N),t)
  for(m in c("acc","fp","fn")) add("errors",rho,N,t,m,e[[m]],ee[[m]])
  for(j in seq_len(nrow(Q_I))) add("errors",rho,N,t,paste0("item",j),e$item_ok[j],ee[[paste0("item",j)]])

  set.seed(1e5*ir+1e3*iN+t)
  X<-simulate_NIDA(Q_I,N,rho,random_gs=TRUE)
  er<-read_row(sprintf("results/randomgs_rho%.1f_N%d.csv",rho,N),t)
  add("randomgs",rho,N,t,"acc_randomgs",q_accuracy(estimate_Q(X,K,"varimax"),Q_I),er$acc_randomgs)

  set.seed(9e5+1e4*ir+1e3*iN+t)
  X1<-simulate_NIDA(Q_I,N,rho); X2<-simulate_NIDA(Q_II,N,rho)
  er<-read.csv(file.path(ROOT,"off","sim24_regen.csv")); er<-er[er$rho==rho & er$N==N & er$rep==t,]
  stopifnot(nrow(er)==1L)
  add("sim24",rho,N,t,"simII_hardcut",q_accuracy(hardcut(X1),Q_I),er$simII_hardcut)
  add("sim24",rho,N,t,"simIV_proposed_QII",q_accuracy(estimate_Q(X2,K,"varimax"),Q_II),er$simIV_proposed_QII)
  cat(sprintf("Endpoint cell rho=%.1f N=%d rep=%d replayed\n",rho,N,t))
}
out<-do.call(rbind,observed)
write.csv(out,file.path(OUT,"seed_replay.csv"),row.names=FALSE)
capture.output({cat("Targeted seed replay; not a complete Monte Carlo rerun.\n");
  cat(nrow(out),"scalar comparisons;",sum(out$passed),"passed\n"); print(proc.time()-t0); sessionInfo()},
  file=file.path(OUT,"seed_replay_session.txt"))
print(out[!out$passed,]); cat(sum(out$passed),"/",nrow(out),"passed\n")
if(any(!out$passed)) stop("One or more archived records did not reproduce")
