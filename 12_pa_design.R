# 12_pa_design.R -- reproducible Q-design comparison and archive verification.
# Run from any working directory:
# Rscript code/12_pa_design.R --mode=verify --workers=3
# Rscript code/12_pa_design.R --mode=full --engine=official --workers=3
# --mode=verify reruns replications 1,50,100 in every cell and both designs.
# --mode=full reruns all100 replications/cell; --reps=N changes that number.
# Engines: official calls cdmTools::paK; base implements PC/Pearson/mean PA.
# Default verification uses base; full official reruns require cdmTools.
# Every output records its engine. Full official runs create missing canonical
# QN output; existing archived output is preserved and checked for agreement.
# Original archived results remain in off/pak_QI.csv and off/pak_QN.csv.
# QN data and permutation seeds exactly match the recovered original script12.
# QI seeds match original scripts01/04. Mathematical estimator is unchanged.

pa_script_path <- function() {
  arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if(!length(arg)) stop("Run this file using Rscript.")
  normalizePath(sub("^--file=","",arg[1]),winslash="/",mustWork=TRUE)
}
pa_QN <- function() {
  pairs <- rbind(c(1,2),c(1,3),c(1,4),c(2,3),c(2,4),c(3,4),c(1,2),c(3,4))
  rbind(diag(4),diag(4),t(apply(pairs,1,function(z) as.integer(1:4 %in% z))))
}
# Direct implementation of the documented cdmTools PC/Pearson/mean algorithm.
# Algorithm source checked2026-12-11: https://rdrr.io/cran/cdmTools/src/R/paK.R
# The first strictly negative observed-minus-reference value ends retention.
# This function is an independent implementation, not a package execution.
pa_base <- function(X,B=100L) {
  ev <- eigen(cor(X),symmetric=TRUE,only.values=TRUE)$values
  ref <- rowMeans(replicate(B,eigen(cor(permute_cols(X)),
                      symmetric=TRUE,only.values=TRUE)$values))
  below <- which(ev-ref < 0)
  list(K=if(length(below)) below[1]-1L else ncol(X),
       eigen4=ev[4],reference4=ref[4])
}
pa_proposed_detail <- function(X,B=100L) {
  obs <- residual_allK(or_cosine_assoc(X),6L)
  D <- diff(-obs)
  nul <- replicate(B,{
    z <- residual_allK(or_cosine_assoc(permute_cols(X)),6L)
    diff(-z)
  })
  threshold <- apply(nul,1,quantile,probs=.95,type=7,names=FALSE)
  idx <- which(D<=threshold)
  list(K=if(length(idx)) min(idx) else 6L,D3=D[3],D4=D[4],
       c3=threshold[3],c4=threshold[4])
}
pa_one <- function(task,engine) {
  Q <- if(task$design=="QI") Q_I else pa_QN()
  ri <- match(task$rho,c(.1,.3,.5)); ni <- match(task$N,c(500L,1000L,2000L))
  ci <- (ri-1L)*3L+ni; t <- task$replication
  ds <- if(task$design=="QI") 300000L+10000L*ri+1000L*ni+t else 900000L+1000L*ci+t
  ps <- if(task$design=="QI") 700000L+t else 900000L+t
  set.seed(ds); X <- simulate_NIDA(Q,task$N,task$rho)
  # QI select_K follows generation without reseeding in original script01;
  # estimate_Q does not use RNG. QN uses the explicit original +500 seed.
  after_generation <- .Random.seed
  if(task$design=="QN") set.seed(ds+500L) else assign(".Random.seed",after_generation,.GlobalEnv)
  pr <- tryCatch(pa_proposed_detail(X),error=function(e) e)
  set.seed(ps)
  pa <- tryCatch({
    if(engine=="official") {
      z <- cdmTools::paK(dat=X,R=100,fa="pc",cor="cor",cutoff="mean",
                         plot=FALSE,verbose=FALSE,seed=ps)
      list(K=as.integer(z$sug.K[1]),
           eigen4=as.numeric(z$e.values["dat.pc.cor",4]),
           reference4=as.numeric(z$e.values["resample.pc.cor.mean",4]))
    } else pa_base(X)
  },error=function(e) e)
  failed <- inherits(pr,"error") || inherits(pa,"error")
  msg <- paste(c(if(inherits(pr,"error")) conditionMessage(pr),
                 if(inherits(pa,"error")) conditionMessage(pa)),collapse=" | ")
  if(inherits(pr,"error")) pr<-list(K=NA_integer_,D3=NA,D4=NA,c3=NA,c4=NA)
  if(inherits(pa,"error")) pa<-list(K=NA_integer_,eigen4=NA,reference4=NA)
  data.frame(design=task$design,rho=task$rho,N=task$N,replication=t,
    data_seed=ds,PA_seed=ps,proposed_seed=if(task$design=="QN") ds+500L else NA_integer_,
    proposed_rng=if(task$design=="QN") "explicit_seed" else "after_data_generation",
    engine=engine,K_PA=pa$K,K_proposed=pr$K,eigen4=pa$eigen4,
    reference4=pa$reference4,D3=pr$D3,D4=pr$D4,c3=pr$c3,c4=pr$c4,
    status=if(failed) "failed" else "ok",message=msg,stringsAsFactors=FALSE)
}
pa_summarize <- function(x) {
  out <- lapply(split(x,interaction(x$rho,x$N,drop=TRUE)),function(z) {
    n <- nrow(z)
    rate <- function(v,op) sum(op(v,4),na.rm=TRUE)/n
    data.frame(rho=z$rho[1],N=z$N[1],n=n,
      paK_K4=rate(z$K_paK,`==`),paK_under=rate(z$K_paK,`<`),
      paK_over=rate(z$K_paK,`>`),paK_failed=sum(is.na(z$K_paK)),
      sel_K4=rate(z$K_sel,`==`),sel_under=rate(z$K_sel,`<`),
      sel_over=rate(z$K_sel,`>`),sel_failed=sum(is.na(z$K_sel)))
  })
  x<-do.call(rbind,out);rownames(x)<-NULL;x[order(x$rho,x$N),]
}
pa_read_archive <- function(root,required=TRUE) {
  out<-lapply(c("QI","QN"),function(nm) {
    path<-file.path(root,"off",paste0("pak_",nm,".csv"))
    if(!file.exists(path)) {
      if(required) stop("Missing canonical PA output: ",path)
      return(NULL)
    }
    z<-read.csv(path)
    stopifnot(nrow(z)==900L, !anyDuplicated(z[c("rho","N","rep")]))
    tab<-table(z$rho,z$N);stopifnot(all(tab==100L))
    z
  })
  names(out)<-c("QI","QN");out
}
pa_archive_summary <- function(root,outdir) {
  archive<-pa_read_archive(root)
  qi<-archive$QI;qn<-archive$QN
  qns<-pa_summarize(qn)
  write.csv(qns,file.path(outdir,"table_pa_design_reaggregated.csv"),row.names=FALSE)
  dir.create(file.path(root,"tables"),recursive=TRUE,showWarnings=FALSE)
  write.csv(qns,file.path(root,"tables","table_pa_design.csv"),row.names=FALSE)
  qic<-aggregate(K_paK~rho+N,qi,function(k) c(n=length(k),K3=sum(k==3),K4=sum(k==4)))
  write.csv(data.frame(rho=qic$rho,N=qic$N,qic$K_paK),file.path(outdir,"QI_counts.csv"),row.names=FALSE)
  writeLines(sprintf("At rho>=0.3, PA selected K=3 in %d of %d archived QI runs.",
    sum(qi$K_paK[qi$rho>=.3]==3),sum(qi$rho>=.3)),file.path(outdir,"QI_count_statement.txt"))
  rows<-vapply(seq_len(nrow(qns)),function(i) {
    z<-qns[i,]
    paste(sprintf("%.1f & %d & %.2f & %.2f & %.2f & %.2f",z$rho,z$N,z$paK_K4,
      z$sel_K4,z$sel_under,z$sel_over),"\\\\")
  },character(1))
  writeLines(rows,file.path(outdir,"table7_rows.tex"))
  invisible(list(QI=qi,QN=qn))
}
pa_materialize_official_QN <- function(rows,root) {
  # This boundary is intentionally unavailable to base-R verification results.
  if(!nrow(rows) || any(rows$engine!="official"))
    stop("Only explicitly recorded official PA runs may create canonical QN output.")
  z<-rows[rows$design=="QN",]
  stopifnot(nrow(z)==900L,all(z$status=="ok"),!anyNA(z$K_PA),!anyNA(z$K_proposed),
            !anyDuplicated(z[c("rho","N","replication")]))
  stopifnot(all(table(z$rho,z$N)==100L))
  out<-data.frame(rho=z$rho,N=z$N,rep=z$replication,K_paK=z$K_PA,K_sel=z$K_proposed)
  out<-out[order(out$rho,out$N,out$rep),];rownames(out)<-NULL
  path<-file.path(root,"off","pak_QN.csv")
  if(file.exists(path)) {
    old<-read.csv(path)
    old<-old[order(old$rho,old$N,old$rep),names(out)];rownames(old)<-NULL
    if(!isTRUE(all.equal(old,out,check.attributes=FALSE,tolerance=0)))
      stop("Official QN rerun differs from the preserved archive; inspect results/pa_design/full_official before updating canonical results.")
    return(invisible("existing archive agrees and was preserved"))
  }
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  write.csv(out,path,row.names=FALSE)
  invisible("created canonical QN output from official full run")
}
pa_reference_checks <- function(root,outdir) {
  # Original population-check reference experiment: ten QI datasets at rho=.3,
  # with100 independently column-permuted references for each dataset.
  ref<-NULL
  for(N in c(500L,1000L,2000L)) {
    set.seed(110000L+N);acc<-0
    for(t in 1:10) {
      X<-simulate_NIDA(Q_I,N,.3)
      acc<-acc+rowMeans(replicate(100,eigen(cor(permute_cols(X)),
                          symmetric=TRUE,only.values=TRUE)$values))/10
    }
    ref<-rbind(ref,data.frame(N=N,t(setNames(acc[1:6],paste0("ref",1:6)))))
  }
  write.csv(ref,file.path(outdir,"pa_reference_eigenvalues.csv"),row.names=FALSE)
  oldpath<-file.path(root,"tables","pa_reference_eigenvalues.csv")
  had_reference<-file.exists(oldpath)
  err<-NA_real_
  if(had_reference) {
    old<-read.csv(oldpath);old<-old[match(ref$N,old$N),]
    err<-max(abs(as.matrix(ref)-as.matrix(old)))
  } else {
    dir.create(dirname(oldpath),recursive=TRUE,showWarnings=FALSE)
    write.csv(ref,oldpath,row.names=FALSE)
  }
  write.csv(data.frame(reference="mean_PC_eigenvalues",maximum_absolute_difference=err,
                      archived_reference_available=had_reference,within_1e_10=err<1e-10),
            file.path(outdir,"reference_archive_comparison.csv"),row.names=FALSE)
  if(is.finite(err) && err>=1e-10) warning("Reference eigenvalue rerun differs from original archive.")
  quant<-NULL
  for(rho in c(.1,.3,.5)) for(N in c(500L,1000L,2000L)) {
    seed<-120000L+N+round(10*rho);set.seed(seed)
    X<-simulate_NIDA(Q_I,N,rho)
    vals<-replicate(100,{
      Tp<-residual_allK(or_cosine_assoc(permute_cols(X)),6L)
      diff(-Tp)
    })
    cut<-apply(vals,1,quantile,probs=.95,type=7,names=FALSE)
    quant<-rbind(quant,data.frame(rho=rho,N=N,seed=seed,
                  t(setNames(cut,paste0("c",1:5)))))
  }
  write.csv(quant,file.path(outdir,"residual_gain_references.csv"),row.names=FALSE)
  writeLines(c("Reference PC eigenvalues: original seed110000+N; tenQI rho=.3datasets,100permutations each.",
    "Residual-gain reference: original seed120000+N+round(10*rho); oneQI dataset/cell,100permutations.",
    sprintf("Fourth PC references: %s.",paste(formatC(ref$ref4,digits=6,format="f"),collapse=", ")),
    sprintf("Across nine illustrative datasets, c3 ranges from %.9f to %.9f.",min(quant$c3),max(quant$c3)),
    sprintf("Maximum deviation from archived PC references: %.3g.",err)),
    file.path(outdir,"reference_checks.txt"))
  invisible(list(eigenvalues=ref,residual=quant))
}
pa_main <- function() {
  root<-dirname(dirname(pa_script_path()))
  source(file.path(root,"code","00_lib.R"),local=.GlobalEnv)
  args<-commandArgs(TRUE)
  opt<-function(k,d) {z<-grep(paste0("^--",k,"="),args,value=TRUE);if(length(z)) sub(paste0("^--",k,"="),"",z[1]) else d}
  mode<-opt("mode","verify");engine<-opt("engine","auto")
  workers<-as.integer(opt("workers",3));nrep<-as.integer(opt("reps",100))
  stopifnot(mode %in% c("verify","full","summarize"),engine %in% c("auto","base","official"),workers>=1L,nrep>=1L,nrep<=100L)
  available<-requireNamespace("cdmTools",quietly=TRUE)
  if(engine=="auto") engine<-if(mode=="full") "official" else "base"
  if(mode=="full" && engine!="official") stop("Full reruns use the official cdmTools engine; use --mode=verify --engine=base for independent verification.")
  if(engine=="official" && !available) stop("cdmTools is not installed; use --engine=base for an explicitly labelled independent verification.")
  outdir<-file.path(root,"results","pa_design")
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  archive<-if(mode=="full") pa_read_archive(root,required=FALSE) else pa_archive_summary(root,outdir)
  if(mode=="summarize") return(invisible(NULL))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  pa_reference_checks(root,outdir)
  reps<-if(mode=="verify") c(1L,50L,100L) else seq_len(nrep)
  tasks<-expand.grid(replication=reps,N=c(500L,1000L,2000L),rho=c(.1,.3,.5),design=c("QI","QN"),stringsAsFactors=FALSE)
  tasklist<-lapply(seq_len(nrow(tasks)),function(i) as.list(tasks[i,]))
  target<-file.path(outdir,paste0(mode,"_",engine))
  dir.create(target,recursive=TRUE,showWarnings=FALSE)
  capture.output(sessionInfo(),file=file.path(target,"sessionInfo.txt"))
  writeLines(c("Canonical official PA outputs use off/pak_QI.csv and off/pak_QN.csv.",
    "Existing records are preserved; a complete official rerun creates QN output only if absent.",
    "This directory records a fresh seed-matched run; engine is explicit in every row.",
    "Base engine implements PC/Pearson/mean PA independently, not cdmTools execution.",
    "Original seed scheme retained; QI proposed-selector RNG follows data generation.",
    "QN proposed-selector seed=data_seed+500; PA seeds=700000+t for QI or900000+t for QN.",
    "100 permutations per selector, Kmax6 for proposed, 95% R-type7 residual-gain reference.",
    "RNG=Mersenne-Twister/Inversion/Rejection. Failure rates retain attempted-run denominators.",
    paste0("mode=",mode,"; engine=",engine,"; attempted replications=",nrow(tasks))),
    file.path(target,"README.txt"))
  cl<-if(workers>1L) parallel::makePSOCKcluster(workers) else NULL
  if(!is.null(cl)) {
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterExport(cl,"root",envir=environment())
    parallel::clusterEvalQ(cl,{
      RNGkind("Mersenne-Twister","Inversion","Rejection")
      source(file.path(root,"code","00_lib.R"));NULL
    })
    parallel::clusterExport(cl,c("pa_QN","pa_base","pa_proposed_detail","pa_one"),envir=.GlobalEnv)
  }
  chunks<-split(seq_along(tasklist),ceiling(seq_along(tasklist)/30L))
  out<-list();started<-proc.time()[3]
  for(ii in seq_along(chunks)) {
    ts<-tasklist[chunks[[ii]]]
    now<-if(is.null(cl)) lapply(ts,pa_one,engine=engine) else parallel::parLapplyLB(cl,ts,pa_one,engine=engine)
    out<-c(out,now);rows<-do.call(rbind,out)
    write.csv(rows,file.path(target,"replications.csv"),row.names=FALSE)
    cat(sprintf("Completed %d/%d runs; %.1f seconds\n",nrow(rows),nrow(tasks),proc.time()[3]-started));flush.console()
  }
  expected<-do.call(rbind,lapply(seq_len(nrow(rows)),function(i) {
    z<-rows[i,];old<-archive[[z$design]]
    kpa<-kp<-NA_integer_
    if(!is.null(old)) {
      r<-old[old$rho==z$rho & old$N==z$N & old$rep==z$replication,]
      stopifnot(nrow(r)==1L);kpa<-r$K_paK
      if(z$design=="QN") kp<-r$K_sel
    }
    if(z$design=="QI") {
      cmppath<-file.path(root,"cmp",sprintf("R_QI_rho%.1f_N%d.csv",z$rho,z$N))
      if(file.exists(cmppath)) {
        cmp<-read.csv(cmppath);kp<-cmp$K_perm[cmp$rep==z$replication]
        stopifnot(length(kp)==1L)
      }
    }
    data.frame(design=z$design,rho=z$rho,N=z$N,replication=z$replication,
      archived_K_PA=kpa,rerun_K_PA=z$K_PA,PA_match=if(is.na(kpa)) NA else !is.na(z$K_PA) && kpa==z$K_PA,
      archived_K_proposed=kp,rerun_K_proposed=z$K_proposed,
      proposed_match=if(is.na(kp)) NA else !is.na(z$K_proposed) && kp==z$K_proposed)
  }))
  write.csv(expected,file.path(target,"archive_comparison.csv"),row.names=FALSE)
  summary<-data.frame(attempts=nrow(rows),failed=sum(rows$status!="ok"),
    PA_compared=sum(!is.na(expected$PA_match)),PA_matches=sum(expected$PA_match,na.rm=TRUE),
    proposed_compared=sum(!is.na(expected$proposed_match)),proposed_matches=sum(expected$proposed_match,na.rm=TRUE))
  write.csv(summary,file.path(target,"verification_summary.csv"),row.names=FALSE)
  rates<-do.call(rbind,lapply(c("QI","QN"),function(nm) {
    z<-rows[rows$design==nm,]
    z$K_paK<-z$K_PA;z$K_sel<-z$K_proposed
    cbind(design=nm,pa_summarize(z))
  }))
  write.csv(rates,file.path(target,"rerun_selection_rates.csv"),row.names=FALSE)
  print(summary,row.names=FALSE)
  if(any(rows$status!="ok") || any(!expected$PA_match,na.rm=TRUE) || any(!expected$proposed_match,na.rm=TRUE))
    warning("Some seed-matched verification runs differ or failed; inspect archive_comparison.csv.")
  if(mode=="full" && nrep==100L) {
    message(pa_materialize_official_QN(rows,root))
    if(file.exists(file.path(root,"off","pak_QI.csv"))) pa_archive_summary(root,outdir)
  }
  invisible(rows)
}
if(sys.nframe()==0L) pa_main()

