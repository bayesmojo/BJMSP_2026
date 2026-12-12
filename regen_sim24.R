# Regenerate Table 4 Simulations II (hard-cut baseline, Q_I) and IV (proposed, Q_II) from the archived functions
# (identical to newsim_lib.R), seed scheme 9e5 + 1e4*rho_index + 1e3*N_index + t. Resumable; appends per rep.
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); args<-commandArgs(TRUE); R<-as.integer(args[1]); budget<-as.numeric(args[2]); f<-"off/sim24_regen.csv"
done<-if(file.exists(f)) read.csv(f) else NULL; t0<-Sys.time(); n<-0
hardcut_Q <- function(X,K){ L<-fa_rotate(or_cosine_assoc(X),K,"varimax"); Q<-(abs(L)>=0.5)*1L; for(j in 1:nrow(Q)) if(sum(Q[j,])==0) Q[j,which.max(abs(L[j,]))]<-1L; Q }
for(ir in 1:3) for(iN in 1:3) for(t in 1:R){ rho<-rhos[ir]; N<-Ns[iN]
  if(!is.null(done)&&any(done$rho==rho&done$N==N&done$rep==t)) next
  if(as.numeric(difftime(Sys.time(),t0,units="secs"))>budget){cat(sprintf("budget: %d new\n",n)); quit(save="no")}
  set.seed(9e5+1e4*ir+1e3*iN+t); X1<-simulate_NIDA(Q_I,N,rho); X2<-simulate_NIDA(Q_II,N,rho)
  row<-data.frame(rho=rho,N=N,rep=t, simII_hardcut=q_accuracy(hardcut_Q(X1,K),Q_I), simIV_proposed_QII=q_accuracy(estimate_Q(X2,K,"varimax"),Q_II))
  write.table(row,f,sep=",",row.names=FALSE,col.names=!file.exists(f),append=file.exists(f)); n<-n+1 }
cat(sprintf("COMPLETE %d reps x 9 (%d new)\n",R,n))
