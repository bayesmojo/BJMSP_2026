# gen_run_R.R <QI|QII> <R> [cells]  -- generate data (saved), run PROPOSED + (QI: selector, PA)
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE)[1])),"newsim_lib.R")); args<-commandArgs(TRUE); Qn<-args[1]; R<-as.integer(args[2])
cells<-if(length(args)>=3) as.integer(strsplit(args[3],",")[[1]]) else 1:9
Qt<-if(Qn=="QI") Q_I else Q_II; dir.create("data",showWarnings=FALSE); dir.create("cmp",showWarnings=FALSE)
grid<-expand.grid(N=Ns,rho=rhos); grid<-grid[order(grid$rho,grid$N),]
for(ci in cells){ rho<-grid$rho[ci]; N<-grid$N[ci]; f<-sprintf("cmp/R_%s_rho%.1f_N%d.csv",Qn,rho,N); if(file.exists(f)){cat("skip\n");next}
  t0<-Sys.time(); out<-NULL
  for(t in 1:R){ set.seed(3e5+1e4*which(rhos==rho)+1e3*which(Ns==N)+t); X<-simulate_NIDA(Qt,N,rho)
    df<-sprintf("data/%s_rho%.1f_N%d_r%03d.csv",Qn,rho,N,t); write.table(X,df,sep=",",row.names=FALSE,col.names=FALSE)
    e<-error_breakdown(estimate_Q(X,K,"varimax"),Qt); row<-data.frame(rep=t,acc_prop=e$acc,fp_prop=e$fp,fn_prop=e$fn)
    if(Qn=="QI"){ row$K_perm<-select_K(X,6L,100L); row$K_pa<-parallel_analysis_K(X,6L,100L) }
    out<-rbind(out,row) }
  write.csv(out,f,row.names=FALSE); cat(sprintf("%s cell %d rho=%.1f N=%d R=%d %.0fs\n",Qn,ci,rho,N,R,as.numeric(difftime(Sys.time(),t0,units="secs")))) }
