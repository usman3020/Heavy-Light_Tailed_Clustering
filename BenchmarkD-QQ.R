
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
library(MASS)
library(GLMsData)

set.seed(2026)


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

# Simulation functions needed for Q-Q plots
rZCG <- function(n, psi, lambda, theta) {
  psi <- pmax(psi, 0.01); lambda <- pmax(lambda, 0.01); theta <- pmax(pmin(theta, 50), 0.01)
  u <- runif(n)
  term <- log(u * (exp(theta) - 1) + 1) / theta
  Hx <- pmin(sqrt(pmax(term, 0)), 2)
  val <- (2/pi) * acos(pmin(pmax(1 - Hx, -1), 1))
  samples <- qgamma(pmin(pmax(val, 0), 1), shape = psi, rate = lambda)
  samples[!is.finite(samples)] <- 0.1; return(samples)
}

rGZCG <- function(n, psi, lambda, theta, omega) {
  omega <- pmax(pmin(omega, 20), 0.1)
  u <- runif(n); u_z <- pmin(pmax(u^(1/omega), 0), 1)
  term <- log(u_z * (exp(theta) - 1) + 1) / theta
  Hx <- pmin(sqrt(pmax(term, 0)), 2)
  val <- (2/pi) * acos(pmin(pmax(1 - Hx, -1), 1))
  samples <- qgamma(pmin(pmax(val, 0), 1), shape = psi, rate = lambda)
  samples[!is.finite(samples)] <- 0.1; return(samples)
}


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


run_dataset<-function(name,X,y,G,nr=2){
  X_orig <- X       
  X_scaled <- scale(X) 
  
  ki <- kmeans(X_scaled,G,nstart=20)$cluster
  res <- data.frame()
  
  ygg <- tryCatch(fitmix(X_scaled,G,ki,fitGZCGamma1,dGZCGammas,pGZCGammas,c("psi","lambda","theta","omega"),nr=nr), error=function(e) ki)
  yz  <- tryCatch(fitmix(X_scaled,G,ki,fitZCGamma1,dZCGammas,pZCGammas,c("psi","lambda","theta"),nr=nr), error=function(e) ki)
  ym  <- tryCatch(Mclust(X_scaled,G=G,verbose=FALSE)$classification, error=function(e) ki)
  yt  <- tryCatch(teigen(X_scaled,Gs=G,verbose=FALSE)$classification, error=function(e) ki)
  yh  <- tryCatch(MGHD(X_scaled,G=G,scale=TRUE,max.iter=500,eps=1e-3)@map, error=function(e) ki)
  
  ymgmm <- tryCatch({
    X_pos <- pmax(X_scaled, 1e-10)
    fit_MGMM_mixture(X_pos, G)$labels
  }, error=function(e) ki)
  
  models <- list(GZCGMM=ygg, ZCGMM=yz, MGMM=ymgmm, GMM=ym, TMM=yt, GHMM=yh)
  
  for (nm in names(models)){
    res<-rbind(res,data.frame(dataset=name, model=nm,
                              acc=round(Acc(models[[nm]],y),4),ari=round(adjustedRandIndex(y,models[[nm]]),4)))}
  
  list(res=res, X=X_scaled, X_orig=X_orig, labels=models, K=G)
}


all_results<-data.frame()
dataset_store<-list()   

d <- tryCatch(read.csv(file.choose()), error = function(e) NULL)
if (!is.null(d)) {
  if(!"variety"%in%names(d)) names(d)<-c("V1","V2","V3","V4","V5","V6","V7","V8")
  out<-tryCatch(run_dataset("seeds",as.matrix(d[,1:7]),as.integer(d$V8),3), error=function(e) NULL)
  if(!is.null(out)){all_results<-rbind(all_results, out$res); dataset_store[["seeds"]]<-out }
}

d <- tryCatch(read.csv(file.choose()), error = function(e) NULL)
if (!is.null(d)) {
  out<-tryCatch(suppressWarnings(run_dataset("breastcancer",as.matrix(d[,2:10]),as.integer(factor(d$Class)),2)), error=function(e) NULL)
  if(!is.null(out)){all_results<-rbind(all_results,out$res); dataset_store[["breastcancer"]]<-out }
}

d <- tryCatch(read.csv(file.choose(), sep="\t"), error = function(e) NULL)
if (!is.null(d)) {
  out<-tryCatch(run_dataset("wifi",as.matrix(d[,c("atb1","atb2","atb3","atb4","atb5","atr6","atb7")]),as.integer(d$lable),4), error=function(e) NULL)
  if(!is.null(out)){all_results<-rbind(all_results, out$res); dataset_store[["wifi"]] <- out }
}

data(iris)
out<-tryCatch(run_dataset("iris",as.matrix(iris[,1:4]), as.integer(iris$Species),3), error=function(e) NULL)
if(!is.null(out)){all_results<-rbind(all_results, out$res); dataset_store[["iris"]]<-out }

data(AIS)
out<-tryCatch(run_dataset("AIS",as.matrix(AIS[,c("LBM","Ht","Wt","BMI","SSF","RBC","WBC","HCT","HGB","Ferr","PBF")]),as.integer(factor(AIS$Sex)), 2), error=function(e) NULL)
if(!is.null(out)){all_results<-rbind(all_results, out$res); dataset_store[["AIS"]]<-out}

data(diabetes)
out <- tryCatch(run_dataset("diabetes", as.matrix(diabetes[,c("glucose","insulin","sspg")]),as.integer(diabetes$class), 3), error=function(e) NULL)
if(!is.null(out)){all_results <- rbind(all_results, out$res); dataset_store[["diabetes"]]<-out }

if (length(dataset_store) == 0) {
  cat("\n[WARNING] dataset_store is empty. Loading built-in datasets for demonstration...\n")
  data(iris)
  dataset_store[["iris"]] <- run_dataset("iris", as.matrix(iris[,1:4]), as.integer(iris$Species), 3)
  data(AIS)
  dataset_store[["AIS"]] <- run_dataset("AIS", as.matrix(AIS[,c("LBM","Ht","Wt","BMI","SSF","RBC","WBC","HCT","HGB","Ferr","PBF")]), as.integer(factor(AIS$Sex)), 2)
}

print(all_results, row.names=FALSE)



calc_departure_specific <- function(x, model_type) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 10) return(Inf)
  
  probs <- ppoints(n)
  x_sorted <- sort(x)
  
  if (model_type == "Normal") {
    mu <- mean(x); sd_val <- sd(x)
    q_theo <- qnorm(probs, mean = mu, sd = sd_val)
  } else if (model_type == "ZCG") {
    fit <- tryCatch(fitZCGamma1(x, w = rep(1, n)), error = function(e) NULL)
    if (is.null(fit)) return(Inf)
    set.seed(42)
    sim <- rZCG(10000, psi = fit$psi, lambda = fit$lambda, theta = fit$theta) + fit$mu
    q_theo <- quantile(sim, probs = probs)
  } else if (model_type == "EZCG") {
    fit <- tryCatch(fitGZCGamma1(x, w = rep(1, n)), error = function(e) NULL)
    if (is.null(fit)) return(Inf)
    set.seed(42)
    sim <- rGZCG(10000, psi = fit$psi, lambda = fit$lambda, theta = fit$theta, omega = fit$omega) + fit$mu
    q_theo <- quantile(sim, probs = probs)
  }
  
  sum((x_sorted - q_theo)^2, na.rm = TRUE)
}


plot_qq_top6_real <- function(X_data, dataset_name, model_type, filename) {
  if (is.null(X_data)) {
    cat("Skipping", dataset_name, "- data not found in memory.\n")
    return(NULL)
  }
  
  X <- as.matrix(X_data)
  p_ncol <- ncol(X)
  
  cat("\n--- Plotting", dataset_name, "against", model_type, "---\n")
  
  scores <- sapply(1:p_ncol, function(j) calc_departure_specific(X[, j], model_type))
  feature_names <- colnames(X)
  if (is.null(feature_names)) feature_names <- paste0("Feature_", 1:p_ncol)
  
  score_df <- data.frame(Feature_Index = 1:p_ncol, Feature_Name = feature_names, Departure_Score = scores)
  score_df <- score_df[order(-score_df$Departure_Score), ]
  to_plot <- head(score_df, n = min(5, p_ncol))
  
  plot_data <- data.frame()
  for (i in 1:nrow(to_plot)) {
    j <- to_plot$Feature_Index[i]
    fname <- to_plot$Feature_Name[i]
    x <- X[, j][is.finite(X[, j])]
    n <- length(x)
    probs <- ppoints(n)
    x_sorted <- sort(x)
    
    if (model_type == "Normal") {
      mu <- mean(x); sd_val <- sd(x)
      q_theo <- qnorm(probs, mean = mu, sd = sd_val)
    } else if (model_type == "ZCG") {
      fit <- fitZCGamma1(x, w = rep(1, n))
      set.seed(42)
      sim <- rZCG(10000, psi = fit$psi, lambda = fit$lambda, theta = fit$theta) + fit$mu
      q_theo <- quantile(sim, probs = probs)
    } else if (model_type == "EZCG") {
      fit <- fitGZCGamma1(x, w = rep(1, n))
      set.seed(42)
      sim <- rGZCG(10000, psi = fit$psi, lambda = fit$lambda, theta = fit$theta, omega = fit$omega) + fit$mu
      q_theo <- quantile(sim, probs = probs)
    }
    
    temp_df <- data.frame(Empirical = x_sorted, Theoretical = as.numeric(q_theo), 
                          Variable = paste0(fname, " (Score: ", round(to_plot$Departure_Score[i], 2), ")"))
    plot_data <- rbind(plot_data, temp_df)
  }
  
  plot_data$Variable <- factor(plot_data$Variable, levels = unique(plot_data$Variable))
  
  p <- ggplot(plot_data, aes(x = Theoretical, y = Empirical)) +
    geom_point(alpha = 0.6, size = 0.8, color = "#2B7BBA") +
    geom_abline(intercept = 0, slope = 1, color = "#D92121", linetype = "dashed", linewidth = 0.8) +
    facet_wrap(~ Variable, scales = "free", ncol = 3) +
    theme_minimal(base_size = 12) +
    labs(title = paste(dataset_name, "- Q-Q Plots against", model_type, "Distribution"), 
         x = "Theoretical Quantiles", y = "Empirical Quantiles") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13), 
          strip.text = element_text(face = "bold", size = 9), 
          strip.background = element_rect(fill = "#F0F0F0", color = NA), 
          panel.grid.minor = element_blank())
  
  print(p)  # Forces the plot to print to the RStudio Plots pane
  ggsave(filename, p, width = 12, height = 8, dpi = 300)
  cat("Saved:", filename, "\n")
}

cat("Functions loaded successfully. You can now run the dataset blocks below.\n")


plot_qq_top6_real(dataset_store[["seeds"]]$X_orig, "Seeds", "Normal", "qq_seeds_vs_normal.pdf")
plot_qq_top6_real(dataset_store[["seeds"]]$X_orig, "Seeds", "EZCG",   "qq_seeds_vs_gzcg.pdf")
plot_qq_top6_real(dataset_store[["seeds"]]$X_orig, "Seeds", "ZCG",    "qq_seeds_vs_zcg.pdf")


plot_qq_top6_real(dataset_store[["breastcancer"]]$X_orig, "Breast Cancer", "Normal", "qq_breastcancer_vs_normal.pdf")
plot_qq_top6_real(dataset_store[["breastcancer"]]$X_orig, "Breast Cancer", "EZCG",   "qq_breastcancer_vs_gzcg.pdf")
plot_qq_top6_real(dataset_store[["breastcancer"]]$X_orig, "Breast Cancer", "ZCG",    "qq_breastcancer_vs_zcg.pdf")


plot_qq_top6_real(dataset_store[["wifi"]]$X_orig, "Wi-Fi", "Normal", "qq_wifi_vs_normal.pdf")
plot_qq_top6_real(dataset_store[["wifi"]]$X_orig, "Wi-Fi", "EZCG",   "qq_wifi_vs_gzcg.pdf")
plot_qq_top6_real(dataset_store[["wifi"]]$X_orig, "Wi-Fi", "ZCG",    "qq_wifi_vs_zcg.pdf")

plot_qq_top6_real(dataset_store[["iris"]]$X_orig, "Iris", "Normal", "qq_iris_vs_normal.pdf")
plot_qq_top6_real(dataset_store[["iris"]]$X_orig, "Iris", "EZCG",   "qq_iris_vs_gzcg.pdf")
plot_qq_top6_real(dataset_store[["iris"]]$X_orig, "Iris", "ZCG",    "qq_iris_vs_zcg.pdf")


plot_qq_top6_real(dataset_store[["AIS"]]$X_orig, "AIS", "Normal", "qq_ais_vs_normal.pdf")
plot_qq_top6_real(dataset_store[["AIS"]]$X_orig, "AIS", "EZCG",   "qq_ais_vs_gzcg.pdf")
plot_qq_top6_real(dataset_store[["AIS"]]$X_orig, "AIS", "ZCG",    "qq_ais_vs_zcg.pdf")


plot_qq_top6_real(dataset_store[["diabetes"]]$X_orig, "Diabetes", "Normal", "qq_diabetes_vs_normal.pdf")
plot_qq_top6_real(dataset_store[["diabetes"]]$X_orig, "Diabetes", "EZCG",   "qq_diabetes_vs_gzcg.pdf")
plot_qq_top6_real(dataset_store[["diabetes"]]$X_orig, "Diabetes", "ZCG",    "qq_diabetes_vs_zcg.pdf")

