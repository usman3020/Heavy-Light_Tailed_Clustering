# REAL-DATA BENCHMARK: 30 REPLICATIONS

options(max.print = 100000)

library(cluster)
library(mvtnorm)
library(clue)
library(mclust) 
library(teigen)
library(MixGHD)
library(gclus)
library(ggplot2)
library(tidyr)
library(patchwork)
library(kernlab)
library(GLMsData)

set.seed(2026)

N_REPS <- 30L


run_dataset_parametric <- local({

    pGZCGamma <- function(x,psi,lambda,theta,omega){
    a=pgamma(x,shape=psi,rate=lambda); c=1-cos(pi/2*a)
    H=(exp(theta*c^2)-1)/(exp(theta)-1); H^omega}
  
  dGZCGamma <- function(x,psi,lambda,theta,omega,log=FALSE){
    a=pgamma(x,shape=psi,rate=lambda); aprime=dgamma(x,shape=psi,rate=lambda)
    c=1-cos(pi/2*a); e=exp(theta*c^2); H=(e-1)/(exp(theta)-1)
    dp=pi*c*sin(pi/2*a)*aprime
    d=ifelse(H>1e-12, omega*H^(omega-1)*theta*e*dp/(exp(theta)-1), 0)
    if(log) log(pmax(d,1e-300)) else d}
  
  pGZCGammas<-function(x,mu,psi,lambda,theta,omega){z=x-mu; ifelse(z>0,pGZCGamma(pmax(z,1e-10),psi,lambda,theta,omega),0)}
  dGZCGammas<-function(x,mu,psi,lambda,theta,omega,log=FALSE){
    z=x-mu; d=ifelse(z>0,dGZCGamma(pmax(z,1e-10),psi,lambda,theta,omega),0)
    if(log) log(pmax(d,1e-300)) else d}
  
  fitGZCGamma1 <- function(x,w,init=NULL){up=min(x)-1e-6
  if(is.null(init)) init=c(up-0.5,log(1.5),0,0,0)
  init[1]=min(init[1],up-1e-6)
  nll=function(p){
    mu=p[1]; if(mu>=up) return(1e10)
    psi=exp(p[2]); lambda=exp(p[3]); th=exp(p[4]); om=exp(p[5])
    v=-sum(w*dGZCGammas(x,mu,psi,lambda,th,om,log=TRUE)); if(!is.finite(v)) 1e10 else v}
  o=tryCatch(optim(init,nll,control=list(maxit=200)),error=function(e) NULL)
  if(is.null(o)) return(list(mu=init[1],psi=exp(init[2]),lambda=exp(init[3]),theta=exp(init[4]),omega=exp(init[5])))
  list(mu=o$par[1],psi=exp(o$par[2]),lambda=exp(o$par[3]),theta=exp(o$par[4]),omega=exp(o$par[5]))}
  

    pZCGamma <- function(x,psi,lambda,theta){
    a=pgamma(x,shape=psi,rate=lambda); c=1-cos(pi/2*a)
    (exp(theta*c^2)-1)/(exp(theta)-1)}
  
  dZCGamma <- function(x,psi,lambda,theta,log=FALSE){
    a=pgamma(x,shape=psi,rate=lambda); aprime=dgamma(x,shape=psi,rate=lambda)
    c=1-cos(pi/2*a); e=exp(theta*c^2)
    dp=pi*c*sin(pi/2*a)*aprime
    d=theta*e*dp/(exp(theta)-1)
    if(log) log(pmax(d,1e-300)) else d}
  
  pZCGammas<-function(x,mu,psi,lambda,theta){z=x-mu; ifelse(z>0,pZCGamma(pmax(z,1e-10),psi,lambda,theta),0)}
  dZCGammas<-function(x,mu,psi,lambda,theta,log=FALSE){
    z=x-mu;d=ifelse(z>0,dZCGamma(pmax(z,1e-10),psi,lambda,theta),0)
    if(log)log(pmax(d,1e-300)) else d}
  
  fitZCGamma1<-function(x,w,init=NULL){up=min(x)-1e-6
  if(is.null(init)) init=c(up-0.5,log(1.5),0,0)
  init[1]=min(init[1],up-1e-6)
  nll=function(p){mu=p[1]; if(mu>=up) return(1e10)
  psi=exp(p[2]); lambda=exp(p[3]); th=exp(p[4])
  v=-sum(w*dZCGammas(x,mu,psi,lambda,th,log=TRUE)); if(!is.finite(v)) 1e10 else v}
  o=tryCatch(optim(init,nll,control=list(maxit=150)),error=function(e) NULL)
  if(is.null(o)) return(list(mu=init[1],psi=exp(init[2]),lambda=exp(init[3]),theta=exp(init[4])))
  list(mu=o$par[1],psi=exp(o$par[2]),lambda=exp(o$par[3]),theta=exp(o$par[4]))}
  
 
   mgmm_comp_logdens <- function(X, psi, lambda, M) {
    n <- nrow(X); p <- ncol(X)
    Q <- matrix(0, n, p)
    log_marg <- rep(0, n)
    for (j in 1:p) {
      u <- pgamma(X[, j], shape = psi[j], rate = lambda[j])
      u <- pmin(pmax(u, 1e-10), 1 - 1e-10)
      Q[, j] <- qnorm(u)
      log_marg <- log_marg + dgamma(X[, j], shape = psi[j], rate = lambda[j], log = TRUE)
    }
    Minv <- tryCatch(solve(M), error = function(e) diag(p))
    ldM  <- as.numeric(determinant(M, logarithm = TRUE)$modulus)
    quad <- rowSums((Q %*% (Minv - diag(p))) * Q)
    ld <- -0.5 * ldM - 0.5 * quad + log_marg
    list(logdens = ld, Q = Q)
  }
  
  fit_MGMM_mixture <- function(X, K, max_iter = 500, tol = 1e-6) {
    n <- nrow(X); p <- ncol(X)
    X <- pmax(X, 1e-10)
    
    km <- kmeans(log(pmax(X, 1e-5)), centers = K, nstart = 50, iter.max = 5000)
    labels <- km$cluster
    pi_k <- as.numeric(table(factor(labels, levels = 1:K))) / n
    if (any(pi_k == 0)) pi_k <- rep(1 / K, K)
    
    psi <- matrix(1, K, p); lambda <- matrix(1, K, p)
    M <- vector("list", K)
    for (k in 1:K) {
      for (j in 1:p) {
        x_kj <- X[labels == k, j]
        if (length(x_kj) < 3) x_kj <- X[, j]
        m <- mean(x_kj); v <- var(x_kj)
        if (is.na(v) || v < 0.01) v <- 0.5
        if (is.na(m) || m < 0.1) m <- 0.5
        psi[k, j]    <- m^2 / v
        lambda[k, j] <- m / v
      }
      M[[k]] <- diag(p)
    }
    
    ll_old <- -Inf
    gam <- matrix(1 / K, n, K)
    ll <- -Inf
    for (iter in 1:max_iter) {
      logd <- matrix(-1e10, n, K)
      Qlist <- vector("list", K)
      for (k in 1:K) {
        res <- tryCatch(mgmm_comp_logdens(X, psi[k, ], lambda[k, ], M[[k]]),
                        error = function(e) NULL)
        if (!is.null(res)) {
          ld <- res$logdens
          ld[is.na(ld) | is.infinite(ld)] <- -1e10
          logd[, k] <- log(max(pi_k[k], 1e-10)) + ld
          Qlist[[k]] <- res$Q
        }
      }
      max_log <- apply(logd, 1, max)
      g_exp <- exp(logd - max_log)
      s_g <- rowSums(g_exp); s_g[s_g == 0] <- 1e-10
      ll <- sum(log(s_g) + max_log)
      gam <- g_exp / s_g
      if (abs(ll - ll_old) < tol) break
      ll_old <- ll
      
      N_k <- colSums(gam)
      pi_k <- pmax(N_k / n, 1e-4); pi_k <- pi_k / sum(pi_k)
      
      for (k in 1:K) {
        w <- gam[, k]
        for (j in 1:p) {
          x_j <- X[, j]
          obj <- function(par) {
            r <- -sum(w * dgamma(x_j, shape = par[1], rate = par[2], log = TRUE))
            if (is.na(r) || is.infinite(r)) 1e10 else r
          }
          try({
            opt <- optim(c(psi[k, j], lambda[k, j]), obj, method = "L-BFGS-B",
                         lower = c(1e-3, 1e-3), upper = c(100, 100),
                         control = list(maxit = 30))
            psi[k, j] <- opt$par[1]; lambda[k, j] <- opt$par[2]
          }, silent = TRUE)
        }
        Qk <- tryCatch(mgmm_comp_logdens(X, psi[k, ], lambda[k, ], diag(p))$Q,
                       error = function(e) NULL)
        if (!is.null(Qk) && N_k[k] > p + 1) {
          Qc <- sweep(Qk, 2, colSums(w * Qk) / sum(w))
          S  <- crossprod(Qc * sqrt(w)) / sum(w)
          Mk <- tryCatch(cov2cor(S), error = function(e) diag(p))
          Mk[!is.finite(Mk)] <- 0
          Mk <- 0.98 * Mk + 0.02 * diag(p)
          if (all(eigen(Mk, symmetric = TRUE, only.values = TRUE)$values > 1e-6))
            M[[k]] <- Mk
        }
      }
    }
    
    final_labels <- apply(gam, 1, which.max)
    list(labels = final_labels, pi = pi_k, psi = psi, lambda = lambda, M = M, loglik = ll)
  }
  

    wcor<-function(Z,w,sh=0.1){ w=w/sum(w); m=colSums(Z*w); Zc=sweep(Z,2,m,"-")
  S=t(Zc)%*%(Zc*w); d=sqrt(pmax(diag(S),1e-8));R=S/outer(d,d); diag(R)=1
  (1-sh)*R+sh*diag(nrow(R))}
  
  copll <- function(U,R){
    p=ncol(U); U=pmin(pmax(U,1e-8),1-1e-8);Zm=qnorm(U)
    Ri=tryCatch(solve(R),error=function(e) diag(p))
    ld=as.numeric(determinant(R,logarithm=TRUE)$modulus)
    q=rowSums((Zm%*%(Ri-diag(p)))*Zm)
    -0.5*ld-0.5*q}
  
  runEM<-function(X,G,init,fit1,dfun,pfun,pn,iters=12,floor=0.02){
    n=nrow(X); p=ncol(X)
    Z=matrix(1e-6,n,G); for(i in 1:n)Z[i,init[i]]=1; Z=Z/rowSums(Z)
    pig=colMeans(Z)
    par=vector("list",G);R=vector("list",G)
    for(g in 1:G){par[[g]]=vector("list",p);for(j in 1:p) par[[g]][[j]]=fit1(X[,j],Z[,g]); R[[g]]=diag(p)}
    ll0=-Inf
    for(it in 1:iters){ldm=matrix(0,n,G)
    for(g in 1:G){ld=matrix(0,n,p);U=matrix(0,n,p)
    for(j in 1:p){pr=par[[g]][[j]]
    ld[,j]=do.call(dfun,c(list(X[,j],pr$mu),pr[pn],log=TRUE))
    U[,j]=do.call(pfun,c(list(X[,j],pr$mu),pr[pn]))}
    ldm[,g]=log(pmax(pig[g],1e-10))+rowSums(ld)+copll(U,R[[g]])}
    mx=apply(ldm,1,max); ls=mx+log(rowSums(exp(ldm-mx)))
    Z=exp(ldm-ls); Z=pmax(Z,1e-8);Z=Z/rowSums(Z)
    ll=sum(ls); pig=colMeans(Z)
    dead=which(pig<floor)
    if(length(dead)){worst=order(apply(ldm,1,max))[1:length(dead)]
    for(k2 in seq_along(dead)){g=dead[k2];Z[,g]=1e-6;Z[worst[k2],g]=1;R[[g]]=diag(p)}
    Z=Z/rowSums(Z); pig=colMeans(Z)}
    for(g in 1:G){
      for(j in 1:p){
        pr=par[[g]][[j]]; iv=c(pr$mu,log(unlist(pr[pn])))
        par[[g]][[j]]=fit1(X[,j],Z[,g],init=iv)}
      U=matrix(0,n,p)
      for(j in 1:p){pr=par[[g]][[j]];U[,j]=do.call(pfun,c(list(X[,j],pr$mu),pr[pn]))}
      Zn=qnorm(pmin(pmax(U,1e-8),1-1e-8))
      R[[g]]=tryCatch(wcor(Zn,Z[,g]),error=function(e) diag(p))}
    if(length(dead)==0 && is.finite(ll0) && abs(ll-ll0)<1e-3*abs(ll0)) break
    ll0=ll}
    list(lab=apply(Z,1,which.max),ll=ll0)}
  
  fitmix<-function(X,G,init,fit1,dfun,pfun,pn,nr=3){
    best=NULL
    for(r in 1:nr){
      ini=if(r==1) init else kmeans(X,G,nstart=5)$cluster
      res=tryCatch(runEM(X,G,ini,fit1,dfun,pfun,pn),error=function(e) NULL)
      if(!is.null(res) && (is.null(best)||res$ll>best$ll)) best=res}
    if(is.null(best))return(init)
    best$lab}
  
  Acc=function(k,y){L=sort(unique(c(k,y))); k=factor(k,levels=L); y=factor(y,levels=L)
  t1=table(k,y); t2=table(y,k)
  p1=solve_LSAP(t1,maximum=TRUE); p2=solve_LSAP(t2,maximum=TRUE)
  max(mean(as.numeric(p1[k])==as.numeric(y)),mean(as.numeric(p2[k])==as.numeric(y)))}
  
 
   run_dataset<-function(name,X,y,G,nr=2,n_reps=30){
    X <- scale(X)
    res_list <- list()
    models <- list()
    
    for (r in seq_len(n_reps)) {
      set.seed(2026 + r)
      cat(sprintf("\n%s | Parametric comparison | Replication %02d / %02d\n",
                  name,r,n_reps))
      ki <- kmeans(X,G,nstart=20)$cluster
      
    
        ygg <- tryCatch(fitmix(X,G,ki,fitGZCGamma1,dGZCGammas,pGZCGammas,c("psi","lambda","theta","omega"),nr=nr), error=function(e) ki)
      yz  <- tryCatch(fitmix(X,G,ki,fitZCGamma1,dZCGammas,pZCGammas,c("psi","lambda","theta"),nr=nr), error=function(e) ki)
      
  
      ym  <- tryCatch(Mclust(X,G=G,verbose=FALSE)$classification, error=function(e) ki)
      yt  <- tryCatch(teigen(X,Gs=G,verbose=FALSE)$classification, error=function(e) ki)
      yh  <- tryCatch(MGHD(X,G=G,scale=TRUE,max.iter=500,eps=1e-3)@map, error=function(e) ki)
   
         ymgmm <- tryCatch({
        X_pos <- pmax(X, 1e-10)
        fit_MGMM_mixture(X_pos, G)$labels
      }, error=function(e) ki)
      
      models <- list(GMM=ym,TMM=yt,GHMM=yh,MGMM=ymgmm,ZCGMM=yz,EZCGMM=ygg)
      for (nm in names(models)) {
        acc <- Acc(models[[nm]],y)
        ari <- adjustedRandIndex(y,models[[nm]])
        res_list[[nm]] <- rbind(res_list[[nm]],c(acc=acc,ari=ari))
      }
    }
    
    res <- data.frame()
    for (nm in names(res_list)) {
      res <- rbind(res,data.frame(
        dataset=name,model=nm,
        acc_mean=mean(res_list[[nm]][,"acc"]),
        acc_sd=sd(res_list[[nm]][,"acc"]),
        ari_mean=mean(res_list[[nm]][,"ari"]),
        ari_sd=sd(res_list[[nm]][,"ari"])
      ))
    }
 
       list(res=res,X=X,labels=models,K=G,raw=res_list)
  }
  
  run_dataset
})


run_dataset_nonparametric <- local({

    pGZCGamma <- function(x,psi,lambda,theta,omega){
    a=pgamma(x,shape=psi,rate=lambda); c=1-cos(pi/2*a)
    H=(exp(theta*c^2)-1)/(exp(theta)-1); H^omega}
  
  dGZCGamma <- function(x,psi,lambda,theta,omega,log=FALSE){
    a=pgamma(x,shape=psi,rate=lambda); aprime=dgamma(x,shape=psi,rate=lambda)
    c=1-cos(pi/2*a); e=exp(theta*c^2); H=(e-1)/(exp(theta)-1)
    dp=pi*c*sin(pi/2*a)*aprime
    d=ifelse(H>1e-12, omega*H^(omega-1)*theta*e*dp/(exp(theta)-1), 0)
    if(log) log(pmax(d,1e-300)) else d}
  
  pGZCGammas<-function(x,mu,psi,lambda,theta,omega){z=x-mu; ifelse(z>0,pGZCGamma(pmax(z,1e-10),psi,lambda,theta,omega),0)}
  dGZCGammas<-function(x,mu,psi,lambda,theta,omega,log=FALSE){
    z=x-mu; d=ifelse(z>0,dGZCGamma(pmax(z,1e-10),psi,lambda,theta,omega),0)
    if(log) log(pmax(d,1e-300)) else d}
  
  fitGZCGamma1 <- function(x,w,init=NULL){up=min(x)-1e-6
  if(is.null(init)) init=c(up-0.5,log(1.5),0,0,0)
  init[1]=min(init[1],up-1e-6)
  nll=function(p){
    mu=p[1]; if(mu>=up) return(1e10)
    psi=exp(p[2]); lambda=exp(p[3]); th=exp(p[4]); om=exp(p[5])
    v=-sum(w*dGZCGammas(x,mu,psi,lambda,th,om,log=TRUE)); if(!is.finite(v)) 1e10 else v}
  o=tryCatch(optim(init,nll,control=list(maxit=200)),error=function(e) NULL)
  if(is.null(o)) return(list(mu=init[1],psi=exp(init[2]),lambda=exp(init[3]),theta=exp(init[4]),omega=exp(init[5])))
  list(mu=o$par[1],psi=exp(o$par[2]),lambda=exp(o$par[3]),theta=exp(o$par[4]),omega=exp(o$par[5]))}
  
 
   pZCGamma <- function(x,psi,lambda,theta){
    a=pgamma(x,shape=psi,rate=lambda); c=1-cos(pi/2*a)
    (exp(theta*c^2)-1)/(exp(theta)-1)}
  
  dZCGamma <- function(x,psi,lambda,theta,log=FALSE){
    a=pgamma(x,shape=psi,rate=lambda); aprime=dgamma(x,shape=psi,rate=lambda)
    c=1-cos(pi/2*a); e=exp(theta*c^2)
    dp=pi*c*sin(pi/2*a)*aprime
    d=theta*e*dp/(exp(theta)-1)
    if(log) log(pmax(d,1e-300)) else d}
  
  pZCGammas<-function(x,mu,psi,lambda,theta){z=x-mu; ifelse(z>0,pZCGamma(pmax(z,1e-10),psi,lambda,theta),0)}
  dZCGammas<-function(x,mu,psi,lambda,theta,log=FALSE){
    z=x-mu;d=ifelse(z>0,dZCGamma(pmax(z,1e-10),psi,lambda,theta),0)
    if(log)log(pmax(d,1e-300)) else d}
  
  fitZCGamma1<-function(x,w,init=NULL){up=min(x)-1e-6
  if(is.null(init)) init=c(up-0.5,log(1.5),0,0)
  init[1]=min(init[1],up-1e-6)
  nll=function(p){mu=p[1]; if(mu>=up) return(1e10)
  psi=exp(p[2]); lambda=exp(p[3]); th=exp(p[4])
  v=-sum(w*dZCGammas(x,mu,psi,lambda,th,log=TRUE)); if(!is.finite(v)) 1e10 else v}
  o=tryCatch(optim(init,nll,control=list(maxit=150)),error=function(e) NULL)
  if(is.null(o)) return(list(mu=init[1],psi=exp(init[2]),lambda=exp(init[3]),theta=exp(init[4])))
  list(mu=o$par[1],psi=exp(o$par[2]),lambda=exp(o$par[3]),theta=exp(o$par[4]))}
  
  

    wcor<-function(Z,w,sh=0.1){ w=w/sum(w); m=colSums(Z*w); Zc=sweep(Z,2,m,"-")
  S=t(Zc)%*%(Zc*w); d=sqrt(pmax(diag(S),1e-8));R=S/outer(d,d); diag(R)=1
  (1-sh)*R+sh*diag(nrow(R))}
  
  copll <- function(U,R){
    p=ncol(U); U=pmin(pmax(U,1e-8),1-1e-8);Zm=qnorm(U)
    Ri=tryCatch(solve(R),error=function(e) diag(p))
    ld=as.numeric(determinant(R,logarithm=TRUE)$modulus)
    q=rowSums((Zm%*%(Ri-diag(p)))*Zm)
    -0.5*ld-0.5*q}
  
  runEM<-function(X,G,init,fit1,dfun,pfun,pn,iters=12,floor=0.02){
    n=nrow(X); p=ncol(X)
    Z=matrix(1e-6,n,G); for(i in 1:n)Z[i,init[i]]=1; Z=Z/rowSums(Z)
    pig=colMeans(Z)
    par=vector("list",G);R=vector("list",G)
    for(g in 1:G){par[[g]]=vector("list",p);for(j in 1:p) par[[g]][[j]]=fit1(X[,j],Z[,g]); R[[g]]=diag(p)}
    ll0=-Inf
    for(it in 1:iters){ldm=matrix(0,n,G)
    for(g in 1:G){ld=matrix(0,n,p);U=matrix(0,n,p)
    for(j in 1:p){pr=par[[g]][[j]]
    ld[,j]=do.call(dfun,c(list(X[,j],pr$mu),pr[pn],log=TRUE))
    U[,j]=do.call(pfun,c(list(X[,j],pr$mu),pr[pn]))}
    ldm[,g]=log(pmax(pig[g],1e-10))+rowSums(ld)+copll(U,R[[g]])}
    mx=apply(ldm,1,max); ls=mx+log(rowSums(exp(ldm-mx)))
    Z=exp(ldm-ls); Z=pmax(Z,1e-8);Z=Z/rowSums(Z)
    ll=sum(ls); pig=colMeans(Z)
    dead=which(pig<floor)
    if(length(dead)){worst=order(apply(ldm,1,max))[1:length(dead)]
    for(k2 in seq_along(dead)){g=dead[k2];Z[,g]=1e-6;Z[worst[k2],g]=1;R[[g]]=diag(p)}
    Z=Z/rowSums(Z); pig=colMeans(Z)}
    for(g in 1:G){
      for(j in 1:p){
        pr=par[[g]][[j]]; iv=c(pr$mu,log(unlist(pr[pn])))
        par[[g]][[j]]=fit1(X[,j],Z[,g],init=iv)}
      U=matrix(0,n,p)
      for(j in 1:p){pr=par[[g]][[j]];U[,j]=do.call(pfun,c(list(X[,j],pr$mu),pr[pn]))}
      Zn=qnorm(pmin(pmax(U,1e-8),1-1e-8))
      R[[g]]=tryCatch(wcor(Zn,Z[,g]),error=function(e) diag(p))}
    if(length(dead)==0 && is.finite(ll0) && abs(ll-ll0)<1e-3*abs(ll0)) break
    ll0=ll}
    list(lab=apply(Z,1,which.max),ll=ll0)}
  
  fitmix<-function(X,G,init,fit1,dfun,pfun,pn,nr=3){
    best=NULL
    for(r in 1:nr){
      ini=if(r==1) init else kmeans(X,G,nstart=5)$cluster
      res=tryCatch(runEM(X,G,ini,fit1,dfun,pfun,pn),error=function(e) NULL)
      if(!is.null(res) && (is.null(best)||res$ll>best$ll)) best=res}
    if(is.null(best))return(init)
    best$lab}
  
  Acc=function(k,y){L=sort(unique(c(k,y))); k=factor(k,levels=L); y=factor(y,levels=L)
  t1=table(k,y); t2=table(y,k)
  p1=solve_LSAP(t1,maximum=TRUE); p2=solve_LSAP(t2,maximum=TRUE)
  max(mean(as.numeric(p1[k])==as.numeric(y)),mean(as.numeric(p2[k])==as.numeric(y)))}
  
 
   run_dataset <- function(name, X, y, G, nr=2, n_reps=30) {
    X_scaled <- scale(X)
    res_list <- list()
    
  
      for (r in seq_len(n_reps)) {
      cat(sprintf("\n%s | Non-parametric comparison | Replication %02d / %02d\n",name,r,n_reps))
      set.seed(2026 + r) 
      ki <- kmeans(X_scaled, G, nstart=5)$cluster 
      
      # --- Proposed Parametric Models ---
      ygg <- tryCatch(fitmix(X_scaled, G, ki, fitGZCGamma1, dGZCGammas, pGZCGammas, c("psi","lambda","theta","omega"), nr=nr), error=function(e) ki)
      yz  <- tryCatch(fitmix(X_scaled, G, ki, fitZCGamma1, dZCGammas, pZCGammas, c("psi","lambda","theta"), nr=nr), error=function(e) ki)
      
      # --- Non-Parametric / ML Baselines ---
      y_kmeans <- tryCatch(kmeans(X_scaled, centers=G, nstart=10, iter.max=100)$cluster, error=function(e) ki)
      y_hclust <- tryCatch({ hc <- hclust(dist(X_scaled), method = "ward.D2"); cutree(hc, k = G) }, error=function(e) ki)
      y_pam <- tryCatch(cluster::pam(X_scaled, k=G)$clustering, error=function(e) ki)
      y_spectral <- tryCatch({ sp <- specc(X_scaled, centers=G); as.vector(sp@.Data) }, error=function(e) ki)
      
      models <- list(GZCGMM=ygg, ZCGMM=yz, KMeans=y_kmeans, Hierarchical=y_hclust, PAM=y_pam, Spectral=y_spectral)
      
      # Store results for this replication
      for (nm in names(models)) {
        acc <- Acc(models[[nm]], y)
        ari <- adjustedRandIndex(y, models[[nm]])
        res_list[[nm]] <- rbind(res_list[[nm]], c(acc=acc, ari=ari))
      }
    }
    
    # Aggregate results into Mean and SD
    res <- data.frame()
    final_labels <- list()
    
    for (nm in names(res_list)) {
      res <- rbind(res, data.frame(
        dataset = name,
        model = nm,
        acc_mean = mean(res_list[[nm]][,"acc"]),
        acc_sd = sd(res_list[[nm]][,"acc"]),
        ari_mean = mean(res_list[[nm]][,"ari"]),
        ari_sd = sd(res_list[[nm]][,"ari"])
      ))
      final_labels[[nm]] <- models[[nm]]
    }
    
    list(res=res, X=X_scaled, labels=final_labels, K=G, raw=res_list)
  }
  
  run_dataset
})



dataset_runs <- list()
dataset_inputs <- list()
dataset_order <- c("Seeds", "Breast cancer", "Wi-Fi", "Iris", "AIS", "Diabetes")


get_dataset <- function(name) {
  if (!name %in% dataset_order) stop("Unknown dataset: ", name)
  if (!is.null(dataset_inputs[[name]])) return(dataset_inputs[[name]])
  
  input <- switch(name,
                  "Seeds" = {
                    d <- read.csv(file.choose())
                    if (!"variety" %in% names(d)) names(d) <- c("V1","V2","V3","V4","V5","V6","V7","V8")
                    y_seeds <- if ("variety" %in% names(d)) d$variety else d$V8
                    list(X=as.matrix(d[,1:7]), y=as.integer(factor(y_seeds)), G=3)
                  },
                  "Breast cancer" = {
                    d <- read.csv(file.choose())
                    list(X=as.matrix(d[,2:10]), y=as.integer(factor(d$Class)), G=2)
                  },
                  "Wi-Fi" = {
                    d <- read.csv(file.choose(), sep="\t")
                    list(X=as.matrix(d[,c("atb1","atb2","atb3","atb4","atb5","atr6","atb7")]),
                         y=as.integer(d$lable), G=4)
                  },
                  "Iris" = {
                    data(iris, envir=environment())
                    list(X=as.matrix(iris[,1:4]), y=as.integer(iris$Species), G=3)
                  },
                  "AIS" = {
                    library(GLMsData)
                    data(AIS, envir=environment())
                    list(X=as.matrix(AIS[,c("LBM","Ht","Wt","BMI","SSF","RBC","WBC",
                                            "HCT","HGB","Ferr","PBF")]),
                         y=as.integer(factor(AIS$Sex)), G=2)
                  },
                  "Diabetes" = {
                    data(diabetes, package="mclust", envir=environment())
                    list(X=as.matrix(diabetes[,c("glucose","insulin","sspg")]),
                         y=as.integer(diabetes$class), G=3)
                  }
  )
  
  dataset_inputs[[name]] <<- input
  input
}


run_one_comparison <- function(name, comparison=c("parametric","nonparametric")) {
  comparison <- match.arg(comparison)
  cat("\n==========", name, "|", comparison, "==========\n")
  
  runner <- switch(comparison,
                   parametric=run_dataset_parametric,
                   nonparametric=run_dataset_nonparametric)
  
  out <- tryCatch({
    input <- get_dataset(name)
    runner(name, input$X, input$y, input$G, n_reps=N_REPS)
  }, error=function(e) {
    cat("\n[", name, " / ", comparison, " failed] ",
        conditionMessage(e), "\n", sep="")
    NULL
  })
  
  if (is.null(out)) {
    cat("No new results stored for this comparison.\n")
    return(invisible(NULL))
  }
  

    entry <- dataset_runs[[name]]
  if (is.null(entry)) entry <- list()
  entry[[comparison]] <- out
  dataset_runs[[name]] <<- entry
  
  cat("\n==========", name, "|", comparison, "finished ==========\n")
  cat("\n", comparison, "comparison (mean and SD):\n")
  print(out$res, row.names=FALSE, max=100000, digits=7)
  invisible(out)
}

# ============================================================================
# PART A: PARAMETRIC COMPARISONS ONLY
# Each block runs separately with 30 replications.
# ============================================================================

run_one_comparison("Seeds", "parametric")

suppressWarnings(run_one_comparison("Breast cancer", "parametric"))

run_one_comparison("Wi-Fi", "parametric")

run_one_comparison("Iris", "parametric")

run_one_comparison("AIS", "parametric")

run_one_comparison("Diabetes", "parametric")

# ============================================================================
# PART B: NONPARAMETRIC COMPARISONS ONLY
# Each block runs separately with 30 replications.
# ============================================================================

run_one_comparison("Seeds", "nonparametric")

suppressWarnings(run_one_comparison("Breast cancer", "nonparametric"))

run_one_comparison("Wi-Fi", "nonparametric")

run_one_comparison("Iris", "nonparametric")

run_one_comparison("AIS", "nonparametric")

run_one_comparison("Diabetes", "nonparametric")

#  MERGE ALL RESULTS AND PLOTS 

if (length(dataset_runs) == 0L) stop("Run at least one dataset block first.")

collect_comparison <- function(comparison) {
  selected <- intersect(dataset_order, names(dataset_runs))
  store <- lapply(dataset_runs[selected], function(x) x[[comparison]])
  Filter(Negate(is.null), store)
}
parametric_dataset_store <- collect_comparison("parametric")
nonparametric_dataset_store <- collect_comparison("nonparametric")

merge_comparison <- function(store, comparison) {
  if (length(store) == 0L) return(data.frame())
  ans <- do.call(rbind, lapply(store, function(x) x$res))
  rownames(ans) <- NULL
  ans$comparison <- comparison
  ans$acc_fmt <- sprintf("%.4f (%.4f)", ans$acc_mean, ans$acc_sd)
  ans$ari_fmt <- sprintf("%.4f (%.4f)", ans$ari_mean, ans$ari_sd)
  ans
}


parametric_results <- merge_comparison(parametric_dataset_store, "Parametric")
nonparametric_results <- merge_comparison(nonparametric_dataset_store, "Non-parametric")
all_results <- rbind(parametric_results, nonparametric_results)
if (nrow(all_results)==0L) stop("No comparison completed successfully.")

print_summary <- function(results, title) {
  cat("\n==========", title, "==========\n")
  if (nrow(results)>0L) {
    print(results[,c("dataset","model","acc_fmt","ari_fmt")],
          row.names=FALSE, max=100000)
  } else cat("No successful dataset runs.\n")
}

print_summary(parametric_results, "PARAMETRIC COMPARISON: 30 REPLICATIONS")
print_summary(nonparametric_results, "NON-PARAMETRIC COMPARISON: 30 REPLICATIONS")
cat("\n========== MERGED RESULTS (MEAN AND SD) ==========\n")
print(all_results[,c("comparison","dataset","model","acc_mean","acc_sd",
                     "ari_mean","ari_sd")], row.names=FALSE, max=100000, digits=4)

cat("\nParametric datasets completed:", paste(names(parametric_dataset_store), collapse=", "), "\n")
cat("Non-parametric datasets completed:", paste(names(nonparametric_dataset_store), collapse=", "), "\n")
cat("Parametric datasets not completed:", paste(setdiff(dataset_order, names(parametric_dataset_store)), collapse=", "), "\n")
cat("Non-parametric datasets not completed:", paste(setdiff(dataset_order, names(nonparametric_dataset_store)), collapse=", "), "\n")

# ---- Original parametric contour plots ------------------------------------
model_order<-c("GMM","TMM","GHMM","MGMM","ZCGMM","EZCGMM")

plot_dataset_contours<-function(name,X,labels_list,K,models=model_order) {
  X<-as.matrix(X);storage.mode(X)<-"double"
  
  pca<-prcomp(X,center=FALSE,scale.=FALSE)
  pc2<-pca$x[,1:2]
  var_pct<-round(100*(pca$sdev[1:2]^2)/sum(pca$sdev^2),1)
  
  plots<-list()
  for(m in models){
    labs<-labels_list[[m]]
    if(is.null(labs)||length(labs)!=nrow(pc2)){
      cat("[skip]",m,"missing or mismatched labels\n")
      next}
    labs<-factor(labs)
    df<-data.frame(PC1=pc2[,1],PC2=pc2[,2],Cluster=labs)
    
    p<-ggplot(df,aes(x=PC1,y=PC2,color=Cluster,fill=Cluster)) +
      geom_point(alpha=0.55,size=1.2,show.legend=FALSE)+
      stat_density_2d(aes(group=Cluster),geom="density_2d",
                      color="black",alpha=0.4,linewidth=0.3,show.legend=FALSE)+
      theme_minimal()+labs(title=m,x=paste0("PC1(",var_pct[1],"%)"),
                           y=paste0("PC2(",var_pct[2],"%)"))+theme(plot.title=element_text(size=11,face="bold",hjust=0.5),
                                                                   axis.title=element_text(size=8))
    plots[[m]]<-p}
  if(length(plots)==0)return(NULL)
  patchwork::wrap_plots(plots,nrow=1)+
    patchwork::plot_annotation(title=paste0(name," cluster contours by model"),
                               theme=theme(plot.title=element_text(size=13,face="bold",hjust=0.5)))}


for(nm in names(parametric_dataset_store)){
  cat("Plotting contours for:",nm,"\n")
  ds<-parametric_dataset_store[[nm]]
  fig<-tryCatch(plot_dataset_contours(nm,ds$X,ds$labels,ds$K),
                error=function(e){cat("[contour failed]",e$message,"\n"); NULL })
  if(!is.null(fig)){
    print(fig)}}




model_colors <- c(
  GMM="#1F77B4", TMM="#FF7F00", GHMM="#984EA3", MGMM="#A65628",
  ZCGMM="#4DAF4A", EZCGMM="#E41A1C", GZCGMM="#E41A1C",
  KMeans="#377EB8", Hierarchical="#FF7F00", PAM="#984EA3", Spectral="#A65628"
)

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    plot.tag = element_text(face = "bold", size = 14),
    plot.tag.position = c(0.01, 0.02)
  )

make_performance_plot <- function(results, heading) {
  if (nrow(results)==0L) return(NULL)
  results$model <- factor(results$model, levels=unique(results$model))
  results$dataset <- factor(results$dataset, levels=dataset_order)
  
  p_acc <- ggplot(results, aes(x=dataset, y=acc_mean, color=model, group=model)) +
    geom_line(linewidth=1) +
    geom_point(size=3) +
    geom_errorbar(aes(ymin=acc_mean-acc_sd, ymax=acc_mean+acc_sd),
                  width=0.15, linewidth=0.5) +
    labs(x="(a) Accuracy", y="Accuracy", color="Models") +
    base_theme + scale_color_manual(values=model_colors)
  
  p_ari <- ggplot(results, aes(x=dataset, y=ari_mean, color=model, group=model)) +
    geom_line(linewidth=1) +
    geom_point(size=3) +
    geom_errorbar(aes(ymin=ari_mean-ari_sd, ymax=ari_mean+ari_sd),
                  width=0.15, linewidth=0.5) +
    labs(x="(b) ARI", y="ARI", color="Models") +
    base_theme + scale_color_manual(values=model_colors)
  
  (p_acc + p_ari + plot_layout(guides="collect") +
      plot_annotation(title=heading)) &
    theme(plot.title=element_text(face="bold", size=14, hjust=0.5))
}

p_parametric <- make_performance_plot(
  parametric_results, "Clustering Performance Across K for Real Data"
)
p_nonparametric <- make_performance_plot(
  nonparametric_results, "Clustering Performance Comparison with Non-parametric Methods"
)
if (!is.null(p_parametric)) print(p_parametric)
if (!is.null(p_nonparametric)) print(p_nonparametric)
