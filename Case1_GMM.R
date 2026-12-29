# CASE 1 ONLY: matched Gaussian generator and common stable model fitting.

library(clue)
library(mclust)
library(teigen)
library(MixGHD)
library(ggplot2)
library(GGally)
library(stats)
library(patchwork)
library(tidyr)
library(dplyr)

set.seed(42)

dZCG <- function(x, psi, lambda, theta, log = FALSE) {
  psi <- pmax(psi, 0.01)
  lambda <- pmax(lambda, 0.01)
  theta <- pmax(pmin(theta, 50), 0.01)
  
  x <- pmax(x, 1e-10)
  
  Gx <- pgamma(x, shape = psi, rate = lambda)
  gx <- dgamma(x, shape = psi, rate = lambda)
  
  Gx <- pmin(pmax(Gx, 0), 1)
  gx <- pmax(gx, 1e-100)
  
  cos_term <- cos(pi/2 * Gx)
  cos_term <- pmin(pmax(cos_term, -1), 1)
  Hx <- 1 - cos_term
  Hx <- pmax(Hx, 0)
  
  sin_term <- sin(pi/2 * Gx)
  sin_term <- pmin(pmax(sin_term, -1), 1)
  
  num <- exp(theta * Hx^2) * 2 * theta * Hx * sin_term * (pi/2) * gx
  den <- exp(theta) - 1
  
  pdf <- num / den
  pdf <- pmax(pdf, 1e-100)
  pdf[is.na(pdf) | is.infinite(pdf)] <- 1e-100
  
  if (log) return(log(pdf))
  return(pdf)
}

pZCG <- function(q, psi, lambda, theta) {
  psi <- pmax(psi, 0.01)
  lambda <- pmax(lambda, 0.01)
  theta <- pmax(pmin(theta, 50), 0.01)
  
  q <- pmax(q, 0)
  
  Gx <- pgamma(q, shape = psi, rate = lambda)
  Gx <- pmin(pmax(Gx, 0), 1)
  
  cos_term <- cos(pi/2 * Gx)
  cos_term <- pmin(pmax(cos_term, -1), 1)
  Hx <- 1 - cos_term
  Hx <- pmax(Hx, 0)
  
  val <- (exp(theta * Hx^2) - 1) / (exp(theta) - 1)
  val <- pmin(pmax(val, 0), 1)
  val[is.na(val) | is.infinite(val)] <- 0.5
  
  return(val)
}

rZCG <- function(n, psi, lambda, theta) {
  psi <- pmax(psi, 0.01)
  lambda <- pmax(lambda, 0.01)
  theta <- pmax(pmin(theta, 50), 0.01)
  
  u <- runif(n)
  
  term <- log(u * (exp(theta) - 1) + 1) / theta
  term <- pmax(term, 0)
  
  Hx <- sqrt(term)
  Hx <- pmin(Hx, 2)
  
  cos_arg <- pmin(pmax(1 - Hx, -1), 1)
  val <- (2/pi) * acos(cos_arg)
  val <- pmin(pmax(val, 0), 1)
  
  samples <- qgamma(val, shape = psi, rate = lambda)
  samples[is.na(samples) | is.infinite(samples)] <- 0.1
  
  return(samples)
}


dGZCG <- function(x, psi, lambda, theta, omega, log = FALSE) {
  omega <- pmax(pmin(omega, 20), 0.1)
  
  pz <- pZCG(x, psi, lambda, theta)
  pz <- pmin(pmax(pz, 0), 1)
  
  dz <- dZCG(x, psi, lambda, theta, log = FALSE)
  dz <- pmax(dz, 1e-100)
  
  pdf <- omega * (pz^(omega - 1)) * dz
  pdf <- pmax(pdf, 1e-100)
  pdf[is.na(pdf) | is.infinite(pdf)] <- 1e-100
  
  if (log) return(log(pdf))
  return(pdf)
}

pGZCG <- function(q, psi, lambda, theta, omega) {
  omega <- pmax(pmin(omega, 20), 0.1)
  pz <- pZCG(q, psi, lambda, theta)
  pz <- pmin(pmax(pz, 0), 1)
  val <- pz^omega
  val[is.na(val) | is.infinite(val)] <- 0.5
  return(val)
}

rGZCG <- function(n, psi, lambda, theta, omega) {
  omega <- pmax(pmin(omega, 20), 0.1)
  u <- runif(n)
  u_z <- u^(1/omega)
  u_z <- pmin(pmax(u_z, 0), 1)
  term <- log(u_z * (exp(theta) - 1) + 1) / theta
  term <- pmax(term, 0)
  Hx <- sqrt(term)
  Hx <- pmin(Hx, 2)
  cos_arg <- pmin(pmax(1 - Hx, -1), 1)
  val <- (2/pi) * acos(cos_arg)
  val <- pmin(pmax(val, 0), 1)
  samples <- qgamma(val, shape = psi, rate = lambda)
  samples[is.na(samples) | is.infinite(samples)] <- 0.1
  return(samples)}

Acc.label <- function(kmc, y) {
  lvl <- sort(unique(c(kmc, y)))
  k_f <- factor(kmc, levels = lvl)
  y_f <- factor(y, levels = lvl)
  tab <- table(k_f, y_f)
  p1 <- solve_LSAP(tab, maximum = TRUE)
  map <- as.numeric(p1)
  kmc_mapped <- map[kmc]
  mean(kmc_mapped == y)}


# COMMON STABLE ZCG/GZCG ESTIMATION (same distribution families)
# Stable quantile (inverse CDF); no change to the mathematical model.
qGZCG <- function(u, psi, lambda, theta, omega=1) {
  h <- sqrt(log1p(expm1(theta)*u^(1/omega))/theta)
  g <- (4/pi)*asin(sqrt(pmin(h,1)/2))
  g[u==0] <- 0
  g[u==1] <- 1
  qgamma(g,shape=psi,rate=lambda)
}
qZCG <- function(u,psi,lambda,theta) qGZCG(u,psi,lambda,theta,1)

log_base <- function(x, par, gradient=FALSE) {
  psi <- exp(par[1]); rate <- exp(par[2]); theta <- exp(par[3])
  lg <- pgamma(x,shape=psi,rate=rate,log.p=TRUE)
  lpdf <- dgamma(x,shape=psi,rate=rate,log=TRUE)
  a <- (pi/2)*exp(lg)
  tiny <- lg < -15
  logh <- log(2)+2*log(sin(a/2))
  logs <- log(sin(a))
  logh[tiny] <- log(pi^2/8)+2*lg[tiny]
  logs[tiny] <- log(pi/2)+lg[tiny]
  logA <- log(theta)+2*logh
  A <- exp(logA)
  lognum <- log(expm1(A))
  lognum[logA < -30] <- logA[logA < -30]
  den <- log(expm1(theta))
  lf0 <- pmin(lognum-den,0)
  ld0 <- A + log(theta)+log(pi)+logh+logs+lpdf-den
  out <- list(lF=lf0,ld=ld0)
  if(!gradient) return(out)
  
  
  
  h <- 1e-4
  dga <- (pgamma(x,shape=psi*exp(h),rate=rate,log.p=TRUE) -
            pgamma(x,shape=psi*exp(-h),rate=rate,log.p=TRUE))/(2*h)
  dgb <- exp(log(x)+lpdf-lg)     
  rh <- a*sin(a)/exp(logh)
  rs <- a*cos(a)/sin(a)
  rh[tiny] <- 2; rs[tiny] <- 1
  
  ra <- A/(-expm1(-A)); ra[A < 1e-12] <- 1
  rt <- theta/(-expm1(-theta))
  out$dF <- cbind(ra*2*rh*dga, ra*2*rh*dgb, ra-rt)
  out$dd <- cbind((2*A*rh+rh+rs)*dga+psi*(log(rate)+log(x)-digamma(psi)),
                  (2*A*rh+rh+rs)*dgb+psi-rate*x,
                  A+1-rt)
  out
}
lo <- log(c(.01,.01,.01)); hi <- log(c(60,60,50))
omega_bounds <- c(.1,20)
clip <- function(x,l,u) pmin(pmax(x,l),u)
profile_omega <- function(lF,w,generalized) {
  if(!generalized) return(1)
  clip(sum(w)/max(-sum(w*lF),1e-300),omega_bounds[1],omega_bounds[2])
}

fit_margin <- function(x,w,start,generalized) {
 
   keep <- w>0; x <- x[keep]; w <- w[keep]
  if(sum(w)<1e-8) return(start)
  w <- w/sum(w)
  ini <- clip(start[1:3],lo,hi)
  evaluate <- function(par) {
    b <- log_base(x,par,gradient=TRUE)
    omega <- profile_omega(b$lF,w,generalized)
    val <- -sum(w*(log(omega)+b$ld+(omega-1)*b$lF))
    grad <- -colSums(w*(b$dd+(omega-1)*b$dF))
    if(!is.finite(val)||any(!is.finite(grad)))
      return(list(value=1e100,gradient=rep(0,3),omega=omega))
    list(value=val,gradient=grad,omega=omega)
  }
  memo_par <- NULL; memo <- NULL
  cached <- function(par) {
    if(is.null(memo_par)||!identical(par,memo_par)) {
      memo <<- evaluate(par); memo_par <<- par
    }
    memo
  }
  old <- cached(ini)
  fit <- tryCatch(optim(ini,function(z) cached(z)$value,
                        gr=function(z) cached(z)$gradient,
                        method="L-BFGS-B",lower=lo,upper=hi,
                        control=list(maxit=12L,factr=1e8,pgtol=1e-5)),
                  error=function(e) NULL)
  if(is.null(fit)) return(c(ini,log(old$omega)))
  new <- cached(fit$par)
  if(is.finite(new$value)&&new$value<=old$value+1e-10) {
    c(fit$par,log(new$omega))
  } else {
    c(ini,log(old$omega))
  }
}


psi_grid <- exp(seq(log(.02),log(55),length.out=70))
grid_median <- vapply(psi_grid,function(a) qZCG(.5,a,1,2),numeric(1))
grid_spread <- vapply(seq_along(psi_grid),function(i) {
  q <- qZCG(c(.25,.75),psi_grid[i],1,2)
  diff(q)/grid_median[i]
},numeric(1))
init_margin <- function(x) {
  qu <- as.numeric(quantile(x,c(.25,.5,.75),names=FALSE))
  med <- max(qu[2],1e-10)
  idx <- which.min(abs(log(pmax(grid_spread,1e-10)) -
                         log(max((qu[3]-qu[1])/med,1e-10))))
  c(clip(log(c(psi_grid[idx],grid_median[idx]/med,2)),lo,hi),0)
}

estep <- function(X,par,pi_k,K) {
  logd <- matrix(0,nrow(X),K)
  for(k in seq_len(K)) {
    logd[,k] <- log(pi_k[k])
    for(j in seq_len(ncol(X))) {
      b <- log_base(X[,j],par[k,j,1:3])
      w <- exp(par[k,j,4])
      logd[,k] <- logd[,k]+log(w)+b$ld+(w-1)*b$lF
    }
  }
  maxlog <- apply(logd,1,max)
  if(any(!is.finite(maxlog))) stop("Non-finite mixture likelihood")
  ex <- exp(logd-maxlog)
  rs <- rowSums(ex)
  list(tau=ex/rs,ll=sum(maxlog+log(rs)))
}


make_family_starts <- function(X,K) {
  if(any(!is.finite(X)|X<=0)) stop("ZCG/GZCG require positive observations")
  raw <- tryCatch(kmeans(X,K,nstart=10,iter.max=100)$cluster,error=function(e) NULL)
  lg <- tryCatch(kmeans(log(X),K,nstart=10,iter.max=100)$cluster,error=function(e) NULL)
  starts <- Filter(Negate(is.null),list(raw,lg))
  if(length(starts)==2L &&
     all(rowSums(table(starts[[1]],starts[[2]])>0)==1) &&
     all(colSums(table(starts[[1]],starts[[2]])>0)==1)) starts <- starts[1]
  starts
}

fit_family_start <- function(X,K,km,generalized,max_iter,tol,initial=NULL) {
  N <- nrow(X); P <- ncol(X)
  if(is.null(initial)) {
    par <- array(0,c(K,P,4))
    pi_k <- tabulate(km,nbins=K)/N
    if(any(pi_k<=0)) stop("Empty k-means component")
    for(k in seq_len(K)) for(j in seq_len(P)) {
      w <- as.numeric(km==k)
      par[k,j,] <- fit_margin(X[,j],w,init_margin(X[km==k,j]),generalized)
    }
  } else {
    par <- initial$params; pi_k <- initial$pi
    if(!generalized) par[,,4] <- 0
  }
  E <- estep(X,par,pi_k,K)
  reason <- "iteration_limit"; iter <- 0L
  for(iter in seq_len(max_iter)) {
    prev <- E; oldpar <- par; oldpi <- pi_k
    nk <- colSums(E$tau)
    if(any(nk<1e-7)) {reason <- "empty_component";break}
    pi_k <- nk/N
    for(k in seq_len(K)) for(j in seq_len(P))
      par[k,j,] <- fit_margin(X[,j],E$tau[,k],par[k,j,],generalized)
    E <- estep(X,par,pi_k,K)
    delta <- E$ll-prev$ll
    if(delta < -1e-7*(1+abs(prev$ll))) {
      par <- oldpar; pi_k <- oldpi; E <- prev
      reason <- "likelihood_decrease";break
    }
    if(abs(delta)/(1+abs(prev$ll))<tol) {
      reason <- "converged";break
    }
  }
  list(labels=max.col(E$tau,ties.method="first"),pi=pi_k,
       params=par,loglik=E$ll,iterations=iter,status=reason)
}

fit_family <- function(X,K,generalized,starts=NULL,max_iter=100L,tol=1e-5,
                       nested=NULL) {
  if(any(!is.finite(X)|X<=0)) stop("ZCG/GZCG require positive observations")
  if(is.null(starts)) starts <- make_family_starts(X,K)
  fits <- lapply(starts,function(km)
    tryCatch(fit_family_start(X,K,km,generalized,max_iter,tol),
             error=function(e) NULL))
  if(generalized && !is.null(nested) && is.finite(nested$loglik)) {
   
     nested$status <- "nested_ZCG_candidate"
    fits <- c(fits,list(nested,tryCatch(
      fit_family_start(X,K,NULL,TRUE,max_iter,tol,initial=nested),
      error=function(e) NULL)))
  }
  fits <- Filter(function(f) !is.null(f)&&is.finite(f$loglik),fits)
  if(!length(fits)) stop("All family starts failed")
  f <- fits[[which.max(vapply(fits,function(x)x$loglik,numeric(1)))]]
  npar <- K*ncol(X)*(if(generalized) 4L else 3L)+K-1L
  f$BIC <- -2*f$loglik+npar*log(nrow(X))
  f
}
fit_ZCG_mixture <- function(X,K,max_iter=100L,tol=1e-5,starts=NULL) {
  fit_family(X,K,FALSE,starts,max_iter,tol)
}
fit_GZCG_mixture <- function(X,K,max_iter=100L,tol=1e-5,starts=NULL,nested=NULL) {
  fit_family(X,K,TRUE,starts,max_iter,tol,nested)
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
  Minv <- solve(M)
  ldM  <- as.numeric(determinant(M, logarithm = TRUE)$modulus)
  quad <- rowSums((Q %*% (Minv - diag(p))) * Q)
  ld <- -0.5 * ldM - 0.5 * quad + log_marg
  list(logdens = ld, Q = Q)
}

fit_MGMM_mixture <- function(X, K, max_iter = 500, tol = 1e-6) {
  n <- nrow(X); p <- ncol(X)
  X <- pmax(X, 1e-10)                     
  
  # ---- initialisation 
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
    # ---- E-step ----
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
    
    # ---- M-step ----
    N_k <- colSums(gam)
    pi_k <- pmax(N_k / n, 1e-4); pi_k <- pi_k / sum(pi_k)
    
    for (k in 1:K) {
      w <- gam[, k]
      # (a) marginal gamma parameters: weighted MLE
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
      # (b) copula correlation matrix from weighted normal scores
      Qk <- tryCatch(mgmm_comp_logdens(X, psi[k, ], lambda[k, ], diag(p))$Q,
                     error = function(e) NULL)
      if (!is.null(Qk) && N_k[k] > p + 1) {
        Qc <- sweep(Qk, 2, colSums(w * Qk) / sum(w))
        S  <- crossprod(Qc * sqrt(w)) / sum(w)
        Mk <- tryCatch(cov2cor(S), error = function(e) diag(p))
        Mk[!is.finite(Mk)] <- 0
        Mk <- 0.98 * Mk + 0.02 * diag(p)           # light ridge for stability
        if (all(eigen(Mk, symmetric = TRUE, only.values = TRUE)$values > 1e-6))
          M[[k]] <- Mk
      }
    }
  }
  
  final_labels <- apply(gam, 1, which.max)
  list(labels = final_labels, pi = pi_k, psi = psi, lambda = lambda, M = M, loglik = ll)
}
# CASE 1 

case1_design <- "matched_gaussian"

generate_case1_original <- function(n,p,K,sep){cc <- floor(n / K)
n_actual <- cc * K
X <- matrix(rnorm(n_actual * p), n_actual, p)
y <- rep(1:K, each = cc)
for (k in 1:K){idx <- ((k-1)*cc + 1):(k*cc)
dim_to_shift<-((k-1) %% p) + 1  
X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep + rnorm(cc, 0, 0.5)}
list(X = X, y = y)}


generate_case1 <- function(n,p,K,sep) {
  if(case1_design=="original_additive")
    return(generate_case1_original(n,p,K,sep))
  stopifnot(case1_design %in% c("matched_gaussian","matched_covariance"),
            p>=2,sep>0)
  cc <- floor(n/K); n_actual <- cc*K
  X <- matrix(0,n_actual,p); y <- rep(1:K,each=cc)
 
   pairs <- combn(p,2)
  if(K>ncol(pairs)) stop("Not enough unique coordinate patterns: increase p")
  chosen <- integer(0); counts <- integer(p)
  for(k in seq_len(K)) {
    available <- setdiff(seq_len(ncol(pairs)),chosen)
    load <- vapply(available,function(i) sum(counts[pairs[,i]]),numeric(1))
    pick <- available[which.min(load)]
    chosen <- c(chosen,pick); counts[pairs[,pick]] <- counts[pairs[,pick]]+1L
  }

    for(k in seq_len(K)) {
    idx <- ((k-1)*cc+1):(k*cc)
    active <- seq_len(p) %in% pairs[,chosen[k]]
    mu <- ifelse(active,sep,0)
    sigma <- sqrt(ifelse(active,1.25,1))
    R <- diag(p)
    if(case1_design=="matched_covariance") {
  
          rho <- .55
      v <- ifelse(active,1,-1)
      R <- (1-rho)*diag(p)+rho*tcrossprod(v)
    }
    Sigma <- diag(sigma,p,p) %*% R %*% diag(sigma,p,p)
    X[idx,] <- sweep(matrix(rnorm(cc*p),cc,p) %*% chol(Sigma),2,mu,"+")
  }
  list(X=X,y=y)
}


prepare_case1 <- function(X) {
  if(any(!is.finite(X))) stop("Non-finite input")
  mn <- apply(X,2,min)
  shift <- ifelse(mn<=0,.05-mn,0)
  sweep(X,2,shift,"+")
}

generate_case2 <- function(n, p, K, sep){cc <- floor(n / K);n_actual <- cc * K
X <- matrix(0, n_actual, p);y <- rep(1:K, each = cc)
for (j in 1:p){X[, j] <- rGZCG(n_actual,  psi = 0.7, lambda = 1.2, theta = 5, omega = 5)}
for (k in 1:K) {idx <- ((k-1)*cc + 1):(k*cc)
dim_to_shift <- ((k-1) %% p) + 1
X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep}
list(X = X, y = y)}
case3_design <- "matched_shape"

generate_case3_original <- function(n, p, K, sep){cc <- floor(n / K);n_actual <- cc * K
X <- matrix(0, n_actual, p);y <- rep(1:K, each = cc)
for (j in 1:p){X[, j] <- rZCG(n_actual, psi = 0.2, lambda = 1.5, theta = 5.33)}
for (k in 1:K) {idx <- ((k-1)*cc + 1):(k*cc)
dim_to_shift <- ((k-1) %% p) + 1
X[idx, dim_to_shift] <- X[idx, dim_to_shift]+sep}
list(X = X, y = y)}


generate_case3 <- function(n,p,K,sep) {
  if(case3_design=="original_additive")
    return(generate_case3_original(n,p,K,sep))
  stopifnot(case3_design %in% c("matched_shape","matched_rate"),p>=2,sep>0)
  cc <- floor(n/K); n_actual <- cc*K
  X <- matrix(0,n_actual,p); y <- rep(1:K,each=cc)
  pairs <- combn(p,2)
  if(K>ncol(pairs)) stop("Not enough unique coordinate patterns: increase p")
  chosen <- integer(0); counts <- integer(p)
  for(k in seq_len(K)) {
    available <- setdiff(seq_len(ncol(pairs)),chosen)
    load <- vapply(available,function(i) sum(counts[pairs[,i]]),numeric(1))
    pick <- available[which.min(load)]
    chosen <- c(chosen,pick); counts[pairs[,pick]] <- counts[pairs[,pick]]+1L
  }

    psi_ref <- .2; lambda_ref <- 1.5; theta_ref <- 5.33
  median0 <- qZCG(.5,psi_ref,lambda_ref,theta_ref)
  for(k in seq_len(K)) {
    idx <- ((k-1)*cc+1):(k*cc)
    active <- pairs[,chosen[k]]
    for(j in seq_len(p)) {
      high <- j %in% active
      target_median <- median0+(if(high) sep else 0)
      psi <- if(case3_design=="matched_shape" && high) .7 else psi_ref
      theta <- if(case3_design=="matched_shape" && high) 2.0 else theta_ref
      lambda <- qZCG(.5,psi,1,theta)/target_median
      X[idx,j] <- qZCG(runif(cc),psi,lambda,theta)
    }
  }
  list(X=X,y=y)
}

run_benchmark <- function(X, y_true, case_name, sep_val,n,K){cat(paste("Running K=",K,"..."))
  X <- prepare_case1(X)  
  results_case <- data.frame()
  pred_gmm <- tryCatch({mod<-Mclust(X,G=K,verbose=FALSE)
  if (is.null(mod))rep(NA_integer_,n) else mod$classification}, error = function(e) rep(NA_integer_,n))
  pred_t <- tryCatch({mod<-teigen(X, Gs=K, verbose = FALSE, models = "UUUU")
  if (is.null(mod)) rep(NA_integer_,n) else mod$classification}, error = function(e) rep(NA_integer_,n))
  pred_ghd <- tryCatch({mod <- MGHD(X, G = K,scale=TRUE, max.iter = 500, label = NULL,eps=1e-3)
  if(is.null(mod))rep(NA_integer_,n) else mod@map},error=function(e)rep(NA_integer_,n))
  starts <- tryCatch(make_family_starts(X,K),error=function(e) NULL)
  fit_zcg <- tryCatch(fit_ZCG_mixture(X,K,starts=starts),error=function(e) NULL)
  fit_gzcg <- tryCatch(fit_GZCG_mixture(X,K,starts=starts,nested=fit_zcg),
                       error=function(e) NULL)
  pred_zcg <- if(is.null(fit_zcg)) rep(NA_integer_,n) else fit_zcg$labels
  pred_gzcg <- if(is.null(fit_gzcg)) rep(NA_integer_,n) else fit_gzcg$labels
  pred_mgmm<-tryCatch({mod<-fit_MGMM_mixture(X,K)
  mod$labels},error=function(e)rep(NA_integer_,n))
  
  models<-list(GMM=pred_gmm,tDist=pred_t,MixGHD=pred_ghd,ZCG=pred_zcg,GZCG=pred_gzcg,MGMM=pred_mgmm)
  for(m_name in names(models)){pred<-models[[m_name]]
  valid <- length(pred)==length(y_true) && !anyNA(pred) &&
    all(is.finite(pred)) && all(pred %in% seq_len(K))
  acc <- if(valid) Acc.label(pred,y_true) else NA_real_
  ari <- if(valid) adjustedRandIndex(pred,y_true) else NA_real_
  # Comparable BIC only for the two nested models (baseline fits unchanged).
  bic <- if(m_name=="ZCG"&&!is.null(fit_zcg)) fit_zcg$BIC else
    if(m_name=="GZCG"&&!is.null(fit_gzcg)) fit_gzcg$BIC else NA_real_
  status <- if(m_name=="ZCG"&&!is.null(fit_zcg)) fit_zcg$status else
    if(m_name=="GZCG"&&!is.null(fit_gzcg)) fit_gzcg$status else
      if(valid) "ok" else "failed"
  
  results_case<-rbind(results_case, data.frame(Case=case_name,K_test=K,Model=m_name,Accuracy=round(acc,4),ARI=round(ari,4),Success=valid,Design=case1_design,BIC=bic,Status=status))}
  return(results_case)}
n<-500
p<-5
test_Ks<-c(2,3,4,5,6,7,8,9)
sep=3
all_results<-data.frame()
plot_data<-list()
cases<-list(case1=generate_case1)
n_rep <- 30

results_by_K <- setNames(vector("list", length(test_Ks)), as.character(test_Ks))

options(max.print = 100000)

summarize_replications <- function(results) {
  results %>%
    group_by(Case, Design, K_test, Model) %>%
    summarise(
      Replications = n_distinct(Rep),
      Successful = sum(Success),
      Failed = sum(!Success),
      Accuracy_mean = if(any(Success)) mean(Accuracy,na.rm=TRUE) else NA_real_,
      Accuracy_sd = sd(Accuracy,na.rm=TRUE),
      ARI_mean = if(any(Success)) mean(ARI,na.rm=TRUE) else NA_real_,
      ARI_sd = sd(ARI,na.rm=TRUE),
      .groups = "drop"
    ) %>%
    arrange(Case, K_test,
            match(Model, c("GMM","tDist","MixGHD","ZCG","GZCG","MGMM")))
}

# GENERATE, PRINT, AND EXPORT DATA BEFORE RUNNING THE SIMULATION

true_K <- 3



preview_rng_state <- .Random.seed
preview <- generate_case2(n, p, true_K, sep)

preview_df <- as.data.frame(preview$X)
names(preview_df) <- paste0("X", seq_len(ncol(preview$X)))
preview_df$Y <- preview$y

cat("\n========== GENERATED DATA: TRUE K = ", true_K, " ==========\n", sep = "")
print(preview_df, row.names = FALSE)


if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Package 'openxlsx' is required to export the preview data. ",
       "Please run install.packages('openxlsx') and rerun the script.")
}

excel_file <- file.path(getwd(), "Generated_Data_case1.xlsx")
openxlsx::write.xlsx(
  x = list(True_K3_Data = preview_df),
  file = excel_file,
  overwrite = TRUE,
  rowNames = FALSE
)

cat("\nGenerated data saved to Excel:\n", excel_file, "\n")


.Random.seed <- preview_rng_state
rm(preview_rng_state)

#  K = 2 

K <- 2
set.seed(42 + K - 2) 

results_K2 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K2<-rbind(results_K2,case_results)
  }
}
results_by_K[["2"]] <- results_K2
all_results <- bind_rows(results_by_K)
cat("\n========== K = 2 completed ==========\n")
summary_K2 <- summarize_replications(results_K2)
print(as.data.frame(summary_K2), row.names = FALSE, max = 100000, digits = 7)

#  K = 3 

K <- 3
set.seed(42 + K - 2)  
results_K3 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K3<-rbind(results_K3,case_results)
  }
}
results_by_K[["3"]] <- results_K3
all_results <- bind_rows(results_by_K)
cat("\n========== K = 3 completed ==========\n")
summary_K3 <- summarize_replications(results_K3)
print(as.data.frame(summary_K3), row.names = FALSE, max = 100000, digits = 4)


# K = 4 

K <- 4
set.seed(42 + K - 2)  

results_K4 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K4<-rbind(results_K4,case_results)
  }
}
results_by_K[["4"]] <- results_K4
all_results <- bind_rows(results_by_K)
cat("\n========== K = 4 completed ==========\n")
summary_K4 <- summarize_replications(results_K4)
print(as.data.frame(summary_K4), row.names = FALSE, max = 100000, digits = 7)


# K = 5 

K <- 5
set.seed(42 + K - 2) 
results_K5 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K5<-rbind(results_K5,case_results)
  }
}
results_by_K[["5"]] <- results_K5
all_results <- bind_rows(results_by_K)
cat("\n========== K = 5 completed ==========\n")
summary_K5 <- summarize_replications(results_K5)
print(as.data.frame(summary_K5), row.names = FALSE, max = 100000, digits = 7)

#  K = 6 
K <- 6
set.seed(42 + K - 2)  
results_K6 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K6<-rbind(results_K6,case_results)
  }
}
results_by_K[["6"]] <- results_K6
all_results <- bind_rows(results_by_K)
cat("\n========== K = 6 completed ==========\n")
summary_K6 <- summarize_replications(results_K6)
print(as.data.frame(summary_K6), row.names = FALSE, max = 100000, digits = 4)

#  K = 7 
K <- 7
set.seed(42 + K - 2)  
results_K7 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K7<-rbind(results_K7,case_results)
  }
}
results_by_K[["7"]] <- results_K7
all_results <- bind_rows(results_by_K)
cat("\n========== K = 7 completed ==========\n")
summary_K7 <- summarize_replications(results_K7)
print(as.data.frame(summary_K7), row.names = FALSE, max = 100000, digits = 4)

#  K = 8 

K <- 8
set.seed(42 + K - 2)  
results_K8 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K8<-rbind(results_K8,case_results)
  }
}
results_by_K[["8"]] <- results_K8
all_results <- bind_rows(results_by_K)
cat("\n========== K = 8 completed ==========\n")
summary_K8 <- summarize_replications(results_K8)
print(as.data.frame(summary_K8), row.names = FALSE, max = 100000, digits = 4)

#  K = 9 

K <- 9
set.seed(42 + K - 2) 
results_K9 <- data.frame()
for (rep_id in seq_len(n_rep)) {
  cat(sprintf("\n========== K = %d | Replication %02d / %02d ==========\n", K, rep_id, n_rep))
  for(c_name in names(cases)){cat(paste("\n",c_name,"\n"))
    n_actual<-floor(n/K)*K
    data<-cases[[c_name]](n_actual,p,K,sep)
    if(rep_id == 1) plot_data[[paste0(c_name,"_K",K)]]<-data
    case_results<-run_benchmark(data$X,data$y,c_name,sep,n_actual,K)
    case_results$Rep <- rep_id
    results_K9<-rbind(results_K9,case_results)
  }
}
results_by_K[["9"]] <- results_K9
all_results <- bind_rows(results_by_K)
cat("\n========== K = 9 completed ==========\n")
summary_K9 <- summarize_replications(results_K9)
print(as.data.frame(summary_K9), row.names = FALSE, max = 100000, digits = 4)

stopifnot(nrow(all_results) > 0)
summary_results <- summarize_replications(all_results)
print(as.data.frame(summary_results), row.names = FALSE, max = 100000, digits = 4)

gmm_results <- all_results %>%
  filter(Model=="GMM",Success) %>%
  select(Case,Design,K_test,Rep,Accuracy_GMM=Accuracy,ARI_GMM=ARI)
gmm_comparisons <- all_results %>%
  filter(Model!="GMM",Success) %>%
  inner_join(gmm_results,by=c("Case","Design","K_test","Rep")) %>%
  mutate(Accuracy_difference=Accuracy_GMM-Accuracy,
         ARI_difference=ARI_GMM-ARI) %>%
  group_by(Case,Design,K_test,Model) %>%
  summarise(Paired_replications=n(),
            Mean_Accuracy_difference=mean(Accuracy_difference),
            Mean_ARI_difference=mean(ARI_difference),
            Accuracy_wins=sum(Accuracy_difference>1e-12),
            Accuracy_ties=sum(abs(Accuracy_difference)<=1e-12),
            ARI_wins=sum(ARI_difference>1e-12),
            ARI_ties=sum(abs(ARI_difference)<=1e-12),
            .groups="drop") %>%
  arrange(Case,K_test,match(Model,c("tDist","MixGHD","ZCG","GZCG","MGMM")))
cat("\nSupplementary paired GMM-versus-comparator summaries\n")
print(as.data.frame(gmm_comparisons),row.names=FALSE,max=100000,digits=7)


# ACCURACY AND ARI LINE PLOTS

model_order <- c("GMM", "tDist", "MixGHD", "MGMM", "ZCG", "GZCG")
model_labels <- c("GMM", "TMM", "GHMM", "MGMM", "ZCG", "EZCG")

plot_summary <- summary_results %>%
  mutate(Model = factor(Model, levels = model_order))

model_colors <- c(
  GMM    = "#1F77B4",
  tDist  = "#FF7F00",
  MixGHD = "#984EA3",
  MGMM   = "#8C564B",
  ZCG    = "#2CA02C",
  GZCG   = "#D62728"
)

plot_theme <- theme_bw(base_size = 13) +
  theme(
    axis.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0.5, face = "bold", size = 12,
                                margin = margin(t = 8)),
    plot.caption.position = "panel",
    legend.title = element_text(face = "bold"),
    legend.position = "right",
    legend.direction = "vertical"
  )

p_acc <- ggplot(plot_summary,
                aes(x = K_test, y = Accuracy_mean, color = Model, group = Model)) +
  geom_line(linewidth = 1) +
  geom_errorbar(aes(ymin = Accuracy_mean - Accuracy_sd,
                    ymax = Accuracy_mean + Accuracy_sd),
                width = 0.15, linewidth = 0.5) +
  geom_point(size = 2.8) +
  scale_x_continuous(breaks = 2:9) +
  scale_color_manual(values = model_colors, breaks = model_order,
                     labels = model_labels, drop = FALSE) +
  guides(color = guide_legend(ncol = 1)) +
  labs(x = "Number of cluster (K)", y = "Accuracy", color = "Models",
       caption = "(a) Accuracy") +
  plot_theme

p_ari <- ggplot(plot_summary,
                aes(x = K_test, y = ARI_mean, color = Model, group = Model)) +
  geom_line(linewidth = 1) +
  geom_errorbar(aes(ymin = ARI_mean - ARI_sd,
                    ymax = ARI_mean + ARI_sd),
                width = 0.15, linewidth = 0.5) +
  geom_point(size = 2.8) +
  scale_x_continuous(breaks = 2:9) +
  scale_color_manual(values = model_colors, breaks = model_order,
                     labels = model_labels, drop = FALSE) +
  guides(color = guide_legend(ncol = 1)) +
  labs(x = "Number of cluster (k)", y = "ARI", color = "Models",
       caption = "(b) ARI") +
  plot_theme

p_combined <- (p_acc + p_ari + plot_layout(guides = "collect") +
                 plot_annotation(title = "Clustering Performance Across K for Gaussian Data")) &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right",
        legend.direction = "vertical")

print(p_combined)