# D_j (RMS remainder / RMS linear) by item complexity and the off-diagonal covariance discrepancy, NIDA design
mu<-c(.8,.6,.4,.2); g<-c(.16,.12,.08,.04); s<-c(.03,.06,.09,.12); d<-1-s-g; a<-g+d*mu; r<-d/a; cuts<-qnorm(mu)
prof<-as.matrix(expand.grid(0:1,0:1,0:1,0:1)); QI<-rbind(diag(4),c(1,1,0,0),c(1,0,1,0),c(1,0,0,1),c(0,1,1,0),c(0,1,0,1),c(0,0,1,1),c(1,1,1,0),c(1,1,0,1),c(1,0,1,1),c(0,1,1,1),c(1,1,1,1))
pp<-function(al,rho){ ig<-function(f) vapply(f,function(ff){pk<-pnorm((cuts-sqrt(rho)*ff)/sqrt(1-rho)); dnorm(ff)*prod(ifelse(al==1,pk,1-pk))},numeric(1)); integrate(ig,-Inf,Inf,rel.tol=1e-11,abs.tol=1e-13)$value }
for(rho in c(.1,.3,.5)){ p<-apply(prof,1,pp,rho=rho); p<-p/sum(p); X<-sweep(sweep(prof,2,mu,"-"),2,r,"*")
  Dj<-apply(QI,1,function(q){act<-which(q==1); lin<-rowSums(X[,act,drop=FALSE]); hp<-apply(1+X[,act,drop=FALSE],1,prod)-1-lin; sqrt(sum(p*hp^2)/sum(p*lin^2))}); m<-rowSums(QI)
  P<-t(sapply(1:16,function(h){v<-g+d*prof[h,]; apply(QI,1,function(q) prod(v[q==1]))})); wc<-function(M){mm<-colSums(M*p); Z<-sweep(M,2,mm,"-"); crossprod(Z*sqrt(p),Z*sqrt(p))}
  Ce<-wc(P); A<-sweep(sweep(QI,1,apply(QI,1,function(q)prod(a[q==1])),"*"),2,r,"*"); Cl<-A%*%wc(prof)%*%t(A); E<-Ce;diag(E)<-0; L<-Cl;diag(L)<-0
  cat(sprintf("rho=%.1f  mean D_j: m2 %.3f m3 %.3f m4 %.3f | Delta_cov=||off(Cov-ASA)||_F/||off(Cov)||_F = %.3f | corr=%.3f\n",rho,mean(Dj[m==2]),mean(Dj[m==3]),Dj[m==4],sqrt(sum((E-L)^2))/sqrt(sum(E^2)),cor(E[upper.tri(E)],L[upper.tri(L)]))) }
