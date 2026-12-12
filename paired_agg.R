source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); mcse<-function(p,n) sqrt(p*(1-p)/n)
pp<-read.csv("off/pipeline_perm_QI.csv"); pk<-read.csv("off/pak_QI.csv"); mk<-read.csv("off/mck_QI.csv")
cat("=== STAGE 1, paired on the common first 20 replications per condition ===\n"); S<-NULL; agrA<-agrB<-corA<-corB<-evalN<-0
for (r in rhos) for (N in Ns) { o<-pp[pp$rho==r&pp$N==N&pp$rep<=20,]; p<-pk[pk$rho==r&pk$N==N&pk$rep<=20,]; m<-mk[mk$rho==r&mk$N==N&mk$rep<=20,]
  d<-merge(merge(o,p,by=c("rho","N","rep")),m,by=c("rho","N","rep")); ok<-!is.na(d$K_BIC); dd<-d[ok,]
  S<-rbind(S,data.frame(rho=r,N=N, n_att=nrow(d), n_ok=sum(ok),
    perm_att=mean(d$K_perm==4), paK_att=mean(d$K_paK==4), AIC_att=mean(d$K_AIC==4,na.rm=FALSE), BIC_att=mean(d$K_BIC==4,na.rm=FALSE),
    perm_ok=mean(dd$K_perm==4), paK_ok=mean(dd$K_paK==4), AIC_ok=mean(dd$K_AIC==4), BIC_ok=mean(dd$K_BIC==4),
    pipe_perm=mean(dd$acc_pipe_perm), pipe_paK=mean(dd$acc_pipe_paK), pipe_AIC=mean(dd$acc_pipe_AIC), pipe_BIC=mean(dd$acc_pipe_BIC)))
  agA<-dd$K_perm==dd$K_paK & dd$K_paK==dd$K_AIC; agB<-dd$K_perm==dd$K_paK & dd$K_paK==dd$K_BIC
  agrA<-agrA+sum(agA); corA<-corA+sum(agA & dd$K_AIC==4); agrB<-agrB+sum(agB); corB<-corB+sum(agB & dd$K_BIC==4); evalN<-evalN+nrow(dd) }
S[,-(1:4)]<-round(S[,-(1:4)],3); S$AIC_att[is.na(S$AIC_att)]<-NA
print(S[,c("rho","N","n_att","n_ok","perm_att","paK_att","AIC_att","BIC_att","perm_ok","AIC_ok","BIC_ok")],row.names=FALSE)
cat("\n-- pipeline on common successful set --\n"); print(S[,c("rho","N","pipe_perm","pipe_paK","pipe_AIC","pipe_BIC")],row.names=FALSE)
cat(sprintf("\nagreement (orig,paK,AIC): %d/%d agree, %d/%d correct | (orig,paK,BIC): %d/%d, %d/%d correct\n",agrA,evalN,corA,agrA,agrB,evalN,corB,agrB))
cat(sprintf("means over cells (attempted, n=20): perm %.3f paK %.3f AIC %.3f BIC %.3f\n",mean(S$perm_att),mean(S$paK_att),mean(S$AIC_att,na.rm=T),mean(S$BIC_att,na.rm=T)))
write.csv(S,"off/summary_stage1_paired.csv",row.names=FALSE)
cat("\n=== STAGE 2 paired: original - validated DFL on common successful reps, with MCSE ===\n"); P<-NULL
for (Qn in c("QI","QII")) for (r in rhos) for (N in Ns) { v<-read.csv(sprintf("off/valq_%s.csv",Qn)); v<-v[v$rho==r&v$N==N,]; o<-read.csv(sprintf("cmp/R_%s_rho%.1f_N%d.csv",Qn,r,N))
  nmax<-if(Qn=="QI") 50 else 30; v<-v[v$rep<=nmax,]; d<-merge(o,v,by="rep"); ok<-!is.na(d$acc_dflval); dd<-d[ok,]; diff<-dd$acc_prop-dd$acc_dflval
  P<-rbind(P,data.frame(Q=Qn,rho=r,N=N,n_att=nrow(d),n_ok=sum(ok),orig=mean(dd$acc_prop),val=mean(dd$acc_dflval),diff=mean(diff),mcse=sd(diff)/sqrt(length(diff)))) }
P[,6:9]<-round(P[,6:9],4); print(P,row.names=FALSE); write.csv(P,"off/summary_stage2_paired.csv",row.names=FALSE)
