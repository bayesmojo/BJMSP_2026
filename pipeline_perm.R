# Selected-K pipeline for the ORIGINAL selector: Stage II at the archived K_perm, padded metric (audit §3)
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); q_acc_pad <- function(Qh, Qt) { Qh<-as.matrix(Qh); m<-max(ncol(Qh),ncol(Qt)); pad<-function(M) cbind(M, matrix(0L,nrow(M),m-ncol(M)))
  A<-pad(Qh); B<-pad(Qt); P<-all_perms(m); best<- -1; for(i in 1:nrow(P)) best<-max(best, mean(A[,P[i,]]==B)); best }
out<-NULL; t0<-Sys.time()
for (rho in rhos) for (N in Ns) { d<-read.csv(sprintf("cmp/R_QI_rho%.1f_N%d.csv",rho,N))
  for (i in 1:nrow(d)) { t<-d$rep[i]; kh<-d$K_perm[i]
    if (kh==4L) acc<-d$acc_prop[i] else { X<-as.matrix(read.table(sprintf("data/QI_rho%.1f_N%d_r%03d.csv",rho,N,t),sep=",")); acc<-q_acc_pad(estimate_Q(X,kh,"varimax"),Q_I) }
    out<-rbind(out,data.frame(rho=rho,N=N,rep=t,K_perm=kh,acc_knownK=d$acc_prop[i],acc_pipe_perm=acc)) } }
write.csv(out,"off/pipeline_perm_QI.csv",row.names=FALSE)
a<-aggregate(cbind(knownK=acc_knownK, pipe_perm=acc_pipe_perm)~rho+N,out,mean); cat(sprintf("recomputed %d reps (%d at Khat!=4) in %.0fs\n", nrow(out), sum(out$K_perm!=4), as.numeric(difftime(Sys.time(),t0,units="secs"))))
print(a[order(a$rho,a$N),],row.names=FALSE,digits=3)
