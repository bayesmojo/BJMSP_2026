source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); mcse <- function(p,n) sqrt(p*(1-p)/n)
orig <- do.call(rbind, lapply(rhos, function(r) do.call(rbind, lapply(Ns, function(N){ d<-read.csv(sprintf("cmp/R_QI_rho%.1f_N%d.csv",r,N)); data.frame(rho=r,N=N,rep=d$rep,K_perm=d$K_perm,acc_prop=d$acc_prop)}))))
pak <- read.csv("off/pak_QI.csv"); mck <- read.csv("off/mck_QI.csv")
cat("=== STAGE 1: P(Khat=4) [MCSE] ; n = reps per cell ===\n"); s1 <- NULL
for (r in rhos) for (N in Ns) { o<-orig[orig$rho==r&orig$N==N,]; p<-pak[pak$rho==r&pak$N==N,]; m<-mck[mck$rho==r&mck$N==N,]; mm<-m[!is.na(m$K_BIC),]
  s1<-rbind(s1,data.frame(rho=r,N=N, perm=mean(o$K_perm==4), perm_n=nrow(o), perm_under=mean(o$K_perm<4), perm_over=mean(o$K_perm>4),
    paK=mean(p$K_paK==4,na.rm=T), paK_n=sum(!is.na(p$K_paK)), mcBIC=mean(mm$K_BIC==4), mcBIC_under=mean(mm$K_BIC<4), mcBIC_over=mean(mm$K_BIC>4),
    mcAIC=mean(mm$K_AIC==4), mcAIC_over=mean(mm$K_AIC>4), mc_n=nrow(mm), mc_fail=sum(is.na(m$K_BIC)),
    pipe_perm=mean(o$acc_prop), pipe_paK=mean(p$acc_pipe_paK,na.rm=T), pipe_BIC=mean(mm$acc_pipe_BIC), pipe_AIC=mean(mm$acc_pipe_AIC))) }
print(s1[,c("rho","N","perm","perm_n","paK","mcBIC","mcAIC","mc_n","mc_fail")], row.names=FALSE, digits=3)
cat("\n-- error direction --\n"); print(s1[,c("rho","N","perm_under","perm_over","mcBIC_under","mcBIC_over","mcAIC_over")], row.names=FALSE, digits=2)
cat("\n-- pipeline (original Stage II at each selector's K; perm column = original at its own K) --\n"); print(s1[,c("rho","N","pipe_perm","pipe_paK","pipe_BIC","pipe_AIC")], row.names=FALSE, digits=3)
cat(sprintf("\ncondition means: perm %.3f  paK %.3f  BIC %.3f  AIC %.3f ; MCSE at n=20 ~ %.2f, n=100 ~ %.2f\n", mean(s1$perm),mean(s1$paK),mean(s1$mcBIC),mean(s1$mcAIC), mcse(.75,20), mcse(.9,100)))
cat("\n=== STAGE 2 (known K): entry accuracy / row recovery / FP / FN, paired on the first n reps ===\n"); s2<-NULL
for (Qn in c("QI","QII")) for (r in rhos) for (N in Ns) {
  d<-read.csv(sprintf("off/dfl_%s.csv",Qn)); d<-d[d$rho==r&d$N==N,]; v<-read.csv(sprintf("off/valq_%s.csv",Qn)); v<-v[v$rho==r&v$N==N,]
  o<-read.csv(sprintf("cmp/R_%s_rho%.1f_N%d.csv",Qn,r,N)); n<-nrow(d); oo<-o[o$rep<=n,]; vv<-v[v$rep<=n,]
  s2<-rbind(s2,data.frame(Q=Qn,rho=r,N=N,n=n, orig=mean(oo$acc_prop), dfl_row=mean(d$acc_dflrow,na.rm=T), dfl_ld=mean(d$acc_dflld,na.rm=T), dfl_val=mean(vv$acc_dflval,na.rm=T),
    orig_fp=mean(oo$fp_prop), dfl_fp=mean(d$fp_dflrow,na.rm=T), val_fp=mean(vv$fp_dflval,na.rm=T), orig_fn=mean(oo$fn_prop), dfl_fn=mean(d$fn_dflrow,na.rm=T), val_fn=mean(vv$fn_dflval,na.rm=T),
    dfl_rowrec=mean(d$row_dflrow,na.rm=T), val_rowrec=mean(vv$row_dflval,na.rm=T), val_fail=sum(is.na(vv$acc_dflval)))) }
print(s2[,c("Q","rho","N","n","orig","dfl_row","dfl_ld","dfl_val","val_fail")], row.names=FALSE, digits=3)
cat("\n-- FP / FN --\n"); print(s2[,c("Q","rho","N","orig_fp","dfl_fp","val_fp","orig_fn","dfl_fn","val_fn")], row.names=FALSE, digits=3)
cat("\n-- means by Q --\n"); print(aggregate(cbind(orig,dfl_row,dfl_ld,dfl_val,dfl_rowrec,val_rowrec)~Q, s2, mean), digits=3)
write.csv(s1,"off/summary_stage1_official.csv",row.names=FALSE); write.csv(s2,"off/summary_stage2_official.csv",row.names=FALSE)
