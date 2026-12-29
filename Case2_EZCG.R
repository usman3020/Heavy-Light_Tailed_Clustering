# CASE 2 ONLY: EZCG matched-generator benchmark, 30 independent replications.
# All six original comparators and eight independent K loops retained.
#Note: GZCG is the same as the EZCG. (previously use 'Generalized' instead of 'Exponentiated')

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
  omega <- pmax(pmin(omega, 50), 0.1)
  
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
  omega <- pmax(pmin(omega, 50), 0.1)
  pz <- pZCG(q, psi, lambda, theta)
  pz <- pmin(pmax(pz, 0), 1)
  val <- pz^omega
  val[is.na(val) | is.infinite(val)] <- 0.5
  return(val)
}

rGZCG <- function(n, psi, lambda, theta, omega) {
  omega <- pmax(pmin(omega, 50), 0.1)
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


fit_ZCG_mixture <- function(X, K, max_iter = 5000, tol = 1e-6) {n <- nrow(X);p <- ncol(X)
X_safe <- log(pmax(X, 1e-5))
km <- kmeans(X_safe, centers = K, nstart = 50, iter.max = 5000)
labels <- km$cluster
pi_k <- table(labels) / n
if(length(pi_k) < K) pi_k <- rep(1/K, K)
params <- list()
for (k in 1:K) {params[[k]] <- list()
for (j in 1:p) {x_kj <- X[labels == k, j]
x_kj <- x_kj[x_kj > 0]
if (length(x_kj) < 3) x_kj <- X[, j]
m <- mean(x_kj)
v <- var(x_kj)
if (is.na(v) || v < 0.01) v <- 0.5
if (is.na(m) || m < 0.1) m <- 0.5
params[[k]][[j]] <- c(psi = m^2/(v+0.1), lambda = m/(v+0.1), theta = 3.0)}}
ll_old <- -Inf
for (iter in 1:max_iter) {gamma <- matrix(-1e10, n, K)

for (k in 1:K) {
  log_dens <- rep(log(max(pi_k[k], 1e-10)), n)
  for (j in 1:p) {
    p_kj <- params[[k]][[j]]
    ld <- tryCatch(dZCG(X[, j], p_kj[1], p_kj[2], p_kj[3], log = TRUE), error = function(e) rep(-1e10, n))
    ld[is.na(ld) | is.infinite(ld)] <- -1e10
    log_dens <- log_dens + ld
  }
  gamma[, k] <- log_dens
}

max_log <- apply(gamma, 1, max)
gamma_exp <- exp(gamma - max_log)
sum_gamma <- rowSums(gamma_exp)
sum_gamma[sum_gamma == 0] <- 1e-10

ll <- sum(log(sum_gamma) + max_log)
if (abs(ll - ll_old) < tol) break
ll_old <- ll

gamma <- gamma_exp / sum_gamma
N_k <- colSums(gamma)
pi_k <- pmax(N_k / n, 1e-4)
pi_k <- pi_k / sum(pi_k)

for (k in 1:K) {
  for (j in 1:p) {
    x_j <- X[, j]
    w_ik <- gamma[, k]
    
    obj <- function(p_vec) {
      res <- -sum(w_ik * dZCG(x_j, p_vec[1], p_vec[2], p_vec[3], log = TRUE))
      if (is.na(res) || is.infinite(res)) return(1e10)
      return(res)
    }
    
    try({
      opt <- optim(params[[k]][[j]], obj, method = "L-BFGS-B",
                   lower = c(0.0001, 0.0001, 0.0001), upper = c(60, 60, 50),
                   control = list(maxit = 30))
      params[[k]][[j]] <- opt$par
    }, silent = TRUE)}}}

final_labels <- apply(gamma, 1, which.max)
return(list(labels = final_labels, pi = pi_k, params = params, loglik = ll))}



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
  
  # Derivative of log Gamma CDF in log shape (central difference).
  # All other derivatives are analytic.
  h <- 1e-4
  dga <- (pgamma(x,shape=psi*exp(h),rate=rate,log.p=TRUE) -
            pgamma(x,shape=psi*exp(-h),rate=rate,log.p=TRUE))/(2*h)
  dgb <- exp(log(x)+lpdf-lg)       # d log G / d log rate
  rh <- a*sin(a)/exp(logh)
  rs <- a*cos(a)/sin(a)
  rh[tiny] <- 2; rs[tiny] <- 1
  # d log(expm1(A)) / d log(A)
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

# One GLOBAL omega is shared by every component and variable.
# Given component responsibilities tau and current (psi, lambda, theta),
# the conditional MLE is obtained by profiling the complete-data objective.
profile_global_omega <- function(X, par, tau) {
  K <- ncol(tau); P <- ncol(X); N <- nrow(X)
  numerator <- P * sum(tau)
  denominator <- 0
  for (k in seq_len(K)) {
    for (j in seq_len(P)) {
      b <- log_base(X[,j], par[k,j,])
      denominator <- denominator - sum(tau[,k] * b$lF)
    }
  }
  if (!is.finite(denominator) || denominator <= 1e-300)
    return(omega_bounds[2])
  clip(numerator / denominator, omega_bounds[1], omega_bounds[2])
}

# Optimize the three margin-specific base parameters with the shared omega
# held fixed. Omega is updated globally after all margins have been updated.
fit_margin_shared <- function(x,w,start,omega) {
  keep <- w > 0
  x <- x[keep]; w <- w[keep]
  if (sum(w) < 1e-8) return(start[1:3])
  ini <- clip(start[1:3], lo, hi)
  evaluate <- function(par) {
    b <- log_base(x,par,gradient=TRUE)
    val <- -sum(w * (log(omega) + b$ld + (omega-1)*b$lF))
    grad <- -colSums(w * (b$dd + (omega-1)*b$dF))
    if (!is.finite(val) || any(!is.finite(grad)))
      return(list(value=1e100,gradient=rep(0,3)))
    list(value=val,gradient=grad)
  }
  memo_par <- NULL; memo <- NULL
  cached <- function(par) {
    if (is.null(memo_par) || !identical(par,memo_par)) {
      memo <<- evaluate(par); memo_par <<- par
    }
    memo
  }
  old <- cached(ini)
  fit <- tryCatch(
    optim(ini,function(z) cached(z)$value,
          gr=function(z) cached(z)$gradient,
          method="L-BFGS-B",lower=lo,upper=hi,
          control=list(maxit=12L,factr=1e8,pgtol=1e-5)),
    error=function(e) NULL)
  if (is.null(fit)) return(ini)
  new <- cached(fit$par)
  if (is.finite(new$value) && new$value <= old$value + 1e-10)
    fit$par else ini
}

# Quantile-based initialization for the three base parameters.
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
  clip(log(c(psi_grid[idx],grid_median[idx]/med,2)),lo,hi)
}

# E-step: the same scalar omega is used in every component-variable margin.
estep <- function(X,par,pi_k,omega) {
  K <- length(pi_k)
  logd <- matrix(0,nrow(X),K)
  for (k in seq_len(K)) {
    logd[,k] <- log(pi_k[k])
    for (j in seq_len(ncol(X))) {
      b <- log_base(X[,j],par[k,j,])
      logd[,k] <- logd[,k] + log(omega) + b$ld + (omega-1)*b$lF
    }
  }
  maxlog <- apply(logd,1,max)
  if (any(!is.finite(maxlog))) stop("Non-finite mixture likelihood")
  ex <- exp(logd-maxlog)
  rs <- rowSums(ex)
  list(tau=ex/rs,ll=sum(maxlog+log(rs)))
}

fit_GZCG_start <- function(X,K,km,max_iter,tol) {
  N <- nrow(X); P <- ncol(X)
  par <- array(0,c(K,P,3))
  pi_k <- tabulate(km,nbins=K)/N
  if (any(pi_k<=0)) stop("Empty k-means component")
  for (k in seq_len(K)) for (j in seq_len(P)) {
    w <- as.numeric(km==k)
    par[k,j,] <- fit_margin_shared(
      X[,j],w,init_margin(X[km==k,j]),omega=1)
  }
  tau0 <- sapply(seq_len(K),function(k) as.numeric(km==k))
  omega <- profile_global_omega(X,par,tau0)
  E <- estep(X,par,pi_k,omega)
  reason <- "iteration_limit"; iter <- 0L
  for (iter in seq_len(max_iter)) {
    prev <- E; oldpar <- par; oldpi <- pi_k; oldomega <- omega
    nk <- colSums(E$tau)
    if (any(nk<1e-7)) {reason <- "empty_component";break}
    pi_k <- nk/N
   
     for (k in seq_len(K)) for (j in seq_len(P))
      par[k,j,] <- fit_margin_shared(
        X[,j],E$tau[,k],par[k,j,],omega)
 
       omega <- profile_global_omega(X,par,E$tau)
    E <- estep(X,par,pi_k,omega)
    delta <- E$ll-prev$ll
    if (delta < -1e-7*(1+abs(prev$ll))) {
      par <- oldpar; pi_k <- oldpi; omega <- oldomega; E <- prev
      reason <- "likelihood_decrease";break
    }
    if (abs(delta)/(1+abs(prev$ll))<tol) {
      reason <- "converged";break
    }
  }
  list(labels=max.col(E$tau,ties.method="first"),pi=pi_k,
       params=par,omega=omega,loglik=E$ll,
       iterations=iter,status=reason)
}

fit_GZCG_mixture <- function(X,K,max_iter=100L,tol=1e-5) {
  if (any(!is.finite(X)|X<=0))
    stop("GZCG fitting requires positive observations")
  init_raw <- tryCatch(kmeans(X,K,nstart=10,iter.max=100)$cluster,
                       error=function(e) NULL)
  init_log <- tryCatch(kmeans(log(X),K,nstart=10,iter.max=100)$cluster,
                       error=function(e) NULL)
  starts <- Filter(Negate(is.null),list(init_raw,init_log))
  if (length(starts)==2L &&
      all(rowSums(table(starts[[1]],starts[[2]])>0)==1) &&
      all(colSums(table(starts[[1]],starts[[2]])>0)==1)) starts <- starts[1]
  fits <- lapply(starts,function(km)
    tryCatch(fit_GZCG_start(X,K,km,max_iter,tol),error=function(e) NULL))
  fits <- Filter(function(f) !is.null(f)&&is.finite(f$loglik),fits)
  if (!length(fits)) stop("All GZCG starts failed")
  fits[[which.max(vapply(fits,function(f) f$loglik,numeric(1)))]]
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
  X <- pmax(X, 1e-10)                      # gamma support is positive
  
 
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



generate_case1 <- function(n,p,K,sep){cc <- floor(n / K)
n_actual <- cc * K
X <- matrix(rnorm(n_actual * p), n_actual, p)
y <- rep(1:K, each = cc)
for (k in 1:K){idx <- ((k-1)*cc + 1):(k*cc)
dim_to_shift<-((k-1) %% p) + 1  
X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep + rnorm(cc, 0, 0.5)}
list(X = X, y = y)}
case2_design <- "matched_shape"


generate_case2_original <- function(n, p, K, sep){cc <- floor(n / K);n_actual <- cc * K
X <- matrix(0, n_actual, p);y <- rep(1:K, each = cc)
for (j in 1:p){X[, j] <- rGZCG(n_actual,  psi = 0.7, lambda = 1.0, theta = 5.4, omega = 5)}
for (k in 1:K) {idx <- ((k-1)*cc + 1):(k*cc)
dim_to_shift <- ((k-1) %% p) + 1
X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep}
list(X = X, y = y)}


generate_case2 <- function(n,p,K,sep) {
  if(case2_design=="original_additive")
    return(generate_case2_original(n,p,K,sep))
  stopifnot(case2_design %in% c("matched_shape","matched_rate"),p>=2)
  cc <- floor(n/K); n_actual <- cc*K
  X <- matrix(0,n_actual,p); y <- rep(1:K,each=cc)
  pairs <- combn(p,2)
  if(K>ncol(pairs)) stop("Not enough unique coordinate patterns: increase p")
  chosen <- integer(0); counts <- integer(p)
  for(k in seq_len(K)) {
    available <- setdiff(seq_len(ncol(pairs)),chosen)
    load <- vapply(available,function(i) sum(counts[pairs[,i]]),numeric(1))
    pick <- available[which.min(load)]
    chosen <- c(chosen,pick)
    counts[pairs[,pick]] <- counts[pairs[,pick]]+1L
  }
  psi <- .7; theta <- 5.4; omega_ref <- 5
  median0 <- qGZCG(.5,psi,1,theta,omega_ref)
  for(k in seq_len(K)) {
    idx <- ((k-1)*cc+1):(k*cc)
    active <- pairs[,chosen[k]]
    for(j in seq_len(p)) {
      high <- j %in% active
      target_median <- median0+(if(high) sep else 0)
      omega <- if(case2_design=="matched_shape" && !high) .35 else omega_ref
      lambda <- qGZCG(.5,psi,1,theta,omega)/target_median
      X[idx,j] <- qGZCG(runif(cc),psi,lambda,theta,omega)
    }
  }
  list(X=X,y=y)}

generate_case3 <- function(n, p, K, sep){cc <- floor(n / K);n_actual <- cc * K
X <- matrix(0, n_actual, p);y <- rep(1:K, each = cc)
for (j in 1:p){X[, j] <- rZCG(n_actual, psi = 0.7, lambda = 1.2, theta = 5.33)}
for (k in 1:K) {idx <- ((k-1)*cc + 1):(k*cc)
dim_to_shift <- ((k-1) %% p) + 1
X[idx, dim_to_shift] <- X[idx, dim_to_shift]+sep}
list(X = X, y = y)}

run_benchmark <- function(X, y_true, case_name, sep_val,n,K){cat(paste("Running K=",K,"..."))
  results_case <- data.frame()
  pred_gmm <- tryCatch({mod<-Mclust(X,G=K,verbose=FALSE)
  if (is.null(mod))rep(NA_integer_,n) else mod$classification}, error = function(e) rep(NA_integer_,n))
  pred_t <- tryCatch({mod<-teigen(X, Gs=K, verbose = FALSE, models = "UUUU")
  if (is.null(mod)) rep(NA_integer_,n) else mod$classification}, error = function(e) rep(NA_integer_,n))
  pred_ghd <- tryCatch({mod <- MGHD(X, G = K,scale=TRUE, max.iter = 500, label = NULL,eps=1e-3)
  if(is.null(mod))rep(NA_integer_,n) else mod@map},error=function(e)rep(NA_integer_,n))
  pred_zcg<-tryCatch({mod<-fit_ZCG_mixture(X,K)
  mod$labels},error=function(e)rep(NA_integer_,n))
  pred_gzcg<-tryCatch({mod<-fit_GZCG_mixture(X,K)
  mod$labels},error=function(e)rep(NA_integer_,n))
  pred_mgmm<-tryCatch({mod<-fit_MGMM_mixture(X,K)
  mod$labels},error=function(e)rep(NA_integer_,n))
  
  models<-list(GMM=pred_gmm,tDist=pred_t,MixGHD=pred_ghd,ZCG=pred_zcg,GZCG=pred_gzcg,MGMM=pred_mgmm)
  for(m_name in names(models)){pred<-models[[m_name]]
  valid <- length(pred)==length(y_true) && !anyNA(pred) &&
    all(is.finite(pred)) && all(pred %in% seq_len(K))
  acc <- if(valid) Acc.label(pred,y_true) else NA_real_
  ari <- if(valid) adjustedRandIndex(pred,y_true) else NA_real_
  
  results_case<-rbind(results_case, data.frame(Case=case_name,K_test=K,Model=m_name,Accuracy=round(acc,4),ARI=round(ari,4),Success=valid,Design=case2_design))}
  return(results_case)}
n<-500
p<-5
test_Ks<-c(2,3,4,5,6,7,8,9)

sep=5
all_results<-data.frame()
plot_data<-list()
cases<-list(case2=generate_case2)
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



true_K <- 3

preview_rng_state <- .Random.seed
preview <- generate_case2(n, p, true_K, sep)

preview_df <- as.data.frame(preview$X)
names(preview_df) <- paste0("X", seq_len(ncol(preview$X)))
preview_df$Y <- preview$y

cat("\n========== GENERATED DATA: TRUE K = ", true_K, " ==========\n", sep = "")
print(preview_df, row.names = FALSE)


preview_gzcg_fit <- fit_GZCG_mixture(preview$X, true_K)
cat("\n========== GZCGMM GLOBAL OMEGA (PREVIEW DATA) ==========\n")
cat("Estimated shared omega:", format(preview_gzcg_fit$omega, digits = 4), "\n")
cat("Log-likelihood:", format(preview_gzcg_fit$loglik, digits = 8), "\n")
cat("Iterations:", preview_gzcg_fit$iterations, "\n")
cat("Status:", preview_gzcg_fit$status, "\n")


if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Package 'openxlsx' is required to export the preview data. ",
       "Please run install.packages('openxlsx') and rerun the script.")
}

excel_file <- file.path(getwd(), "Generated_Data_case2.xlsx")
openxlsx::write.xlsx(
  x = list(True_K3_Data = preview_df),
  file = excel_file,
  overwrite = TRUE,
  rowNames = FALSE
)

cat("\nGenerated data saved to Excel:\n", excel_file, "\n")
.Random.seed <- preview_rng_state
rm(preview_rng_state)


# K = 2 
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
print(as.data.frame(summary_K2), row.names = FALSE, max = 100000, digits = 4)

# K = 3 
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
print(as.data.frame(summary_K4), row.names = FALSE, max = 100000, digits = 4)

#K = 5 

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
print(as.data.frame(summary_K5), row.names = FALSE, max = 100000, digits = 4)

# K = 6 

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

# K = 7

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

# K = 8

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

# K = 9 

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


# COMBINED RESULTS

stopifnot(nrow(all_results) > 0)

summary_results <- summarize_replications(all_results)
print(as.data.frame(summary_results), row.names = FALSE, max = 100000, digits = 4)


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
  labs(x = "Number of cluster (K)", y = "ARI", color = "Models",
       caption = "(b) ARI") +
  plot_theme

p_combined <- (p_acc + p_ari + plot_layout(guides = "collect") +
                 plot_annotation(title = "Clustering Performance Accross K for Heavy-tailed Data")) &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right",
        legend.direction = "vertical")

print(p_combined)


