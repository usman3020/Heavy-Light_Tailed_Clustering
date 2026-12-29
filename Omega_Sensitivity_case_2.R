# ============================================================================
# CASE 2: GZCGMM=EZCGMM-ONLY CONDITIONAL OMEGA SENSITIVITY
# EXACT REFERENCE TO THE ORIGINAL CASE 2 BENCHMARK, K=3 AND K=7
# ============================================================================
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
  return(samples)
}

Acc.label <- function(kmc, y) {
  lvl <- sort(unique(c(kmc, y)))
  k_f <- factor(kmc, levels = lvl)
  y_f <- factor(y, levels = lvl)
  tab <- table(k_f, y_f)
  p1 <- solve_LSAP(tab, maximum = TRUE)
  map <- as.numeric(p1)
  kmc_mapped <- map[kmc]
  mean(kmc_mapped == y)
}

fit_ZCG_mixture <- function(X, K, max_iter = 5000, tol = 1e-6) {
  n <- nrow(X)
  p <- ncol(X)
  
  X_safe <- log(pmax(X, 1e-5))
  km <- kmeans(X_safe, centers = K, nstart = 50, iter.max = 5000)
  labels <- km$cluster
  pi_k <- table(labels) / n
  
  if (length(pi_k) < K) pi_k <- rep(1/K, K)
  
  params <- list()
  
  for (k in 1:K) {
    params[[k]] <- list()
    
    for (j in 1:p) {
      x_kj <- X[labels == k, j]
      x_kj <- x_kj[x_kj > 0]
      
      if (length(x_kj) < 3) x_kj <- X[, j]
      
      m <- mean(x_kj)
      v <- var(x_kj)
      
      if (is.na(v) || v < 0.01) v <- 0.5
      if (is.na(m) || m < 0.1) m <- 0.5
      
      params[[k]][[j]] <- c(
        psi = m^2/(v+0.1),
        lambda = m/(v+0.1),
        theta = 3.0
      )
    }
  }
  
  ll_old <- -Inf
  
  for (iter in 1:max_iter) {
    gamma <- matrix(-1e10, n, K)
    
  
      reference_params <- params
    reference_pi <- pi_k
    
    for (k in 1:K) {
      log_dens <- rep(log(max(pi_k[k], 1e-10)), n)
      
      for (j in 1:p) {
        p_kj <- params[[k]][[j]]
        
        ld <- tryCatch(
          dZCG(X[, j], p_kj[1], p_kj[2], p_kj[3], log = TRUE),
          error = function(e) rep(-1e10, n)
        )
        
        ld[is.na(ld) | is.infinite(ld)] <- -1e10
        log_dens <- log_dens + ld
      }
      
      gamma[, k] <- log_dens
    }
    
 
       reference_log_joint <- gamma
    reference_labels_on_log_scale <- TRUE
    
    max_log <- apply(gamma, 1, max)
    gamma_exp <- exp(gamma - max_log)
    sum_gamma <- rowSums(gamma_exp)
    sum_gamma[sum_gamma == 0] <- 1e-10
    
    ll <- sum(log(sum_gamma) + max_log)
    
    if (abs(ll - ll_old) < tol) break
    ll_old <- ll
    
    gamma <- gamma_exp / sum_gamma
    reference_labels_on_log_scale <- FALSE
    
    N_k <- colSums(gamma)
    pi_k <- pmax(N_k / n, 1e-4)
    pi_k <- pi_k / sum(pi_k)
    
    for (k in 1:K) {
      for (j in 1:p) {
        x_j <- X[, j]
        w_ik <- gamma[, k]
        
        obj <- function(p_vec) {
          res <- -sum(
            w_ik * dZCG(
              x_j, p_vec[1], p_vec[2], p_vec[3],
              log = TRUE
            )
          )
          
          if (is.na(res) || is.infinite(res)) return(1e10)
          return(res)
        }
        
        try({
          opt <- optim(
            params[[k]][[j]], obj,
            method = "L-BFGS-B",
            lower = c(0.0001, 0.0001, 0.0001),
            upper = c(60, 60, 50),
            control = list(maxit = 30)
          )
          
          params[[k]][[j]] <- opt$par
        }, silent = TRUE)
      }
    }
  }
  
  final_labels <- apply(gamma, 1, which.max)
  
  return(list(
    labels = final_labels,
    pi = pi_k,
    params = params,
    loglik = ll,
    reference_params = reference_params,
    reference_pi = reference_pi,
    reference_log_joint = reference_log_joint,
    reference_labels_on_log_scale = reference_labels_on_log_scale,
    iterations = iter
  ))
}

# CASE 2 

qGZCG <- function(u, psi, lambda, theta, omega = 1) {
  h <- sqrt(log1p(expm1(theta) * u^(1/omega))/theta)
  g <- (4/pi) * asin(sqrt(pmin(h, 1)/2))
  g[u == 0] <- 0
  g[u == 1] <- 1
  qgamma(g, shape = psi, rate = lambda)
}

qZCG <- function(u, psi, lambda, theta) {
  qGZCG(u, psi, lambda, theta, 1)
}

log_base <- function(x, par, gradient = FALSE) {
  psi <- exp(par[1])
  rate <- exp(par[2])
  theta <- exp(par[3])
  
  lg <- pgamma(x, shape = psi, rate = rate, log.p = TRUE)
  lpdf <- dgamma(x, shape = psi, rate = rate, log = TRUE)
  
  a <- (pi/2) * exp(lg)
  tiny <- lg < -15
  
  logh <- log(2) + 2 * log(sin(a/2))
  logs <- log(sin(a))
  
  logh[tiny] <- log(pi^2/8) + 2 * lg[tiny]
  logs[tiny] <- log(pi/2) + lg[tiny]
  
  logA <- log(theta) + 2 * logh
  A <- exp(logA)
  
  lognum <- log(expm1(A))
  lognum[logA < -30] <- logA[logA < -30]
  
  den <- log(expm1(theta))
  lf0 <- pmin(lognum - den, 0)
  
  ld0 <- A + log(theta) + log(pi) + logh + logs + lpdf - den
  
  out <- list(lF = lf0, ld = ld0)
  
  if (!gradient) return(out)
  
 
   h <- 1e-4
  
  dga <- (
    pgamma(x, shape = psi * exp(h), rate = rate, log.p = TRUE) -
      pgamma(x, shape = psi * exp(-h), rate = rate, log.p = TRUE)
  )/(2*h)
  
  dgb <- exp(log(x) + lpdf - lg)
  
  rh <- a * sin(a)/exp(logh)
  rs <- a * cos(a)/sin(a)
  
  rh[tiny] <- 2
  rs[tiny] <- 1
  
  # d log(expm1(A)) / d log(A)
  ra <- A/(-expm1(-A))
  ra[A < 1e-12] <- 1
  
  rt <- theta/(-expm1(-theta))
  
  out$dF <- cbind(
    ra * 2 * rh * dga,
    ra * 2 * rh * dgb,
    ra - rt
  )
  
  out$dd <- cbind(
    (2*A*rh + rh + rs)*dga +
      psi*(log(rate) + log(x) - digamma(psi)),
    (2*A*rh + rh + rs)*dgb + psi - rate*x,
    A + 1 - rt
  )
  
  out
}

lo <- log(c(.01, .01, .01))
hi <- log(c(60, 60, 50))
omega_bounds <- c(.1, 20)

clip <- function(x, l, u) {
  pmin(pmax(x, l), u)
}

profile_omega <- function(lF, w, generalized) {
  if (!generalized) return(1)
  
  clip(
    sum(w)/max(-sum(w*lF), 1e-300),
    omega_bounds[1],
    omega_bounds[2]
  )
}

fit_margin <- function(x, w, start, generalized) {

    keep <- w > 0
  x <- x[keep]
  w <- w[keep]
  
  if (sum(w) < 1e-8) return(start)
  
  w <- w/sum(w)
  ini <- clip(start[1:3], lo, hi)
  
  evaluate <- function(par) {
    b <- log_base(x, par, gradient = TRUE)
    omega <- profile_omega(b$lF, w, generalized)
    
    val <- -sum(w * (
      log(omega) + b$ld + (omega - 1)*b$lF
    ))
    
    grad <- -colSums(
      w * (b$dd + (omega - 1)*b$dF)
    )
    
    if (!is.finite(val) || any(!is.finite(grad))) {
      return(list(
        value = 1e100,
        gradient = rep(0, 3),
        omega = omega
      ))
    }
    
    list(value = val, gradient = grad, omega = omega)
  }
  

    memo_par <- NULL
  memo <- NULL
  
  cached <- function(par) {
    if (is.null(memo_par) || !identical(par, memo_par)) {
      memo <<- evaluate(par)
      memo_par <<- par
    }
    
    memo
  }
  
  old <- cached(ini)
  
  fit <- tryCatch(
    optim(
      ini,
      function(z) cached(z)$value,
      gr = function(z) cached(z)$gradient,
      method = "L-BFGS-B",
      lower = lo,
      upper = hi,
      control = list(maxit = 12L, factr = 1e8, pgtol = 1e-5)
    ),
    error = function(e) NULL
  )
  
  if (is.null(fit)) return(c(ini, log(old$omega)))
  
  new <- cached(fit$par)
  
 
   if (is.finite(new$value) && new$value <= old$value + 1e-10) {
    c(fit$par, log(new$omega))
  } else {
    c(ini, log(old$omega))
  }
}



psi_grid <- exp(seq(log(.02), log(55), length.out = 70))

grid_median <- vapply(
  psi_grid,
  function(a) qZCG(.5, a, 1, 2),
  numeric(1)
)

grid_spread <- vapply(seq_along(psi_grid), function(i) {
  q <- qZCG(c(.25, .75), psi_grid[i], 1, 2)
  diff(q)/grid_median[i]
}, numeric(1))

init_margin <- function(x) {
  qu <- as.numeric(quantile(x, c(.25, .5, .75), names = FALSE))
  med <- max(qu[2], 1e-10)
  
  idx <- which.min(abs(
    log(pmax(grid_spread, 1e-10)) -
      log(max((qu[3] - qu[1])/med, 1e-10))
  ))
  
  c(
    clip(log(c(psi_grid[idx], grid_median[idx]/med, 2)), lo, hi),
    0
  )
}

estep <- function(X, par, pi_k, K) {
  logd <- matrix(0, nrow(X), K)
  
  for (k in seq_len(K)) {
    logd[, k] <- log(pi_k[k])
    
    for (j in seq_len(ncol(X))) {
      b <- log_base(X[, j], par[k, j, 1:3])
      w <- exp(par[k, j, 4])
      
      logd[, k] <- logd[, k] +
        log(w) + b$ld + (w - 1)*b$lF
    }
  }
  
  maxlog <- apply(logd, 1, max)
  
  if (any(!is.finite(maxlog))) {
    stop("Non-finite mixture likelihood")
  }
  
  ex <- exp(logd - maxlog)
  rs <- rowSums(ex)
  
  list(tau = ex/rs, ll = sum(maxlog + log(rs)))
}

fit_GZCG_start <- function(X, K, km, max_iter, tol) {
  N <- nrow(X)
  P <- ncol(X)
  
  par <- array(0, c(K, P, 4))
  pi_k <- tabulate(km, nbins = K)/N
  
  if (any(pi_k <= 0)) stop("Empty k-means component")
  
  for (k in seq_len(K)) {
    for (j in seq_len(P)) {
      w <- as.numeric(km == k)
      
      par[k, j, ] <- fit_margin(
        X[, j],
        w,
        init_margin(X[km == k, j]),
        TRUE
      )
    }
  }
  
  E <- estep(X, par, pi_k, K)
  
  reason <- "iteration_limit"
  iter <- 0L
  
  for (iter in seq_len(max_iter)) {
    prev <- E
    oldpar <- par
    oldpi <- pi_k
    
    nk <- colSums(E$tau)
    
    if (any(nk < 1e-7)) {
      reason <- "empty_component"
      break
    }
    
    pi_k <- nk/N
    
    for (k in seq_len(K)) {
      for (j in seq_len(P)) {
        par[k, j, ] <- fit_margin(
          X[, j],
          E$tau[, k],
          par[k, j, ],
          TRUE
        )
      }
    }
    
    E <- estep(X, par, pi_k, K)
    delta <- E$ll - prev$ll
    
    if (delta < -1e-7*(1 + abs(prev$ll))) {
      par <- oldpar
      pi_k <- oldpi
      E <- prev
      reason <- "likelihood_decrease"
      break
    }
    
    if (abs(delta)/(1 + abs(prev$ll)) < tol) {
      reason <- "converged"
      break
    }
  }
  
 
   list(
    labels = max.col(E$tau, ties.method = "first"),
    pi = pi_k,
    params = par,
    loglik = E$ll,
    iterations = iter,
    status = reason
  )
}

fit_GZCG_mixture <- function(X, K, max_iter = 100L, tol = 1e-5) {
 
   if (any(!is.finite(X) | X <= 0)) {
    stop("GZCG fitting requires positive observations")
  }
  

    init_raw <- tryCatch(
    kmeans(X, K, nstart = 10, iter.max = 100)$cluster,
    error = function(e) NULL
  )
  
  init_log <- tryCatch(
    kmeans(log(X), K, nstart = 10, iter.max = 100)$cluster,
    error = function(e) NULL
  )
  
  starts <- Filter(Negate(is.null), list(init_raw, init_log))
  
  if (length(starts) == 2L &&
      all(rowSums(table(starts[[1]], starts[[2]]) > 0) == 1) &&
      all(colSums(table(starts[[1]], starts[[2]]) > 0) == 1)) {
    starts <- starts[1]
  }
  
  fits <- lapply(
    starts,
    function(km) {
      tryCatch(
        fit_GZCG_start(X, K, km, max_iter, tol),
        error = function(e) NULL
      )
    }
  )
  
  fits <- Filter(
    function(f) !is.null(f) && is.finite(f$loglik),
    fits
  )
  
  if (!length(fits)) stop("All GZCG starts failed")
  
  fits[[
    which.max(vapply(fits, function(f) f$loglik, numeric(1)))
  ]]
}

# MGMM

# log-density of component k for all rows of X
mgmm_comp_logdens <- function(X, psi, lambda, M) {
  n <- nrow(X)
  p <- ncol(X)
  
  Q <- matrix(0, n, p)
  log_marg <- rep(0, n)
  
  for (j in 1:p) {
    u <- pgamma(X[, j], shape = psi[j], rate = lambda[j])
    u <- pmin(pmax(u, 1e-10), 1 - 1e-10)
    
    Q[, j] <- qnorm(u)
    
    log_marg <- log_marg +
      dgamma(X[, j], shape = psi[j], rate = lambda[j], log = TRUE)
  }
  
  Minv <- solve(M)
  ldM <- as.numeric(determinant(M, logarithm = TRUE)$modulus)
  
  quad <- rowSums((Q %*% (Minv - diag(p))) * Q)
  ld <- -0.5 * ldM - 0.5 * quad + log_marg
  
  list(logdens = ld, Q = Q)
}

fit_MGMM_mixture <- function(X, K, max_iter = 500, tol = 1e-6) {
  n <- nrow(X)
  p <- ncol(X)
  
  X <- pmax(X, 1e-10)
  
  # ---- initialisation (same style as ZCG / GZCG) ----
  km <- kmeans(
    log(pmax(X, 1e-5)),
    centers = K,
    nstart = 50,
    iter.max = 5000
  )
  
  labels <- km$cluster
  pi_k <- as.numeric(table(factor(labels, levels = 1:K))) / n
  
  if (any(pi_k == 0)) pi_k <- rep(1/K, K)
  
  psi <- matrix(1, K, p)
  lambda <- matrix(1, K, p)
  M <- vector("list", K)
  
  for (k in 1:K) {
    for (j in 1:p) {
      x_kj <- X[labels == k, j]
      
      if (length(x_kj) < 3) x_kj <- X[, j]
      
      m <- mean(x_kj)
      v <- var(x_kj)
      
      if (is.na(v) || v < 0.01) v <- 0.5
      if (is.na(m) || m < 0.1) m <- 0.5
      
      psi[k, j] <- m^2 / v
      lambda[k, j] <- m / v
    }
    
    M[[k]] <- diag(p)
  }
  
  ll_old <- -Inf
  gam <- matrix(1/K, n, K)
  ll <- -Inf
  
  for (iter in 1:max_iter) {
    # ---- E-step ----
    logd <- matrix(-1e10, n, K)
    Qlist <- vector("list", K)
    
    for (k in 1:K) {
      res <- tryCatch(
        mgmm_comp_logdens(X, psi[k, ], lambda[k, ], M[[k]]),
        error = function(e) NULL
      )
      
      if (!is.null(res)) {
        ld <- res$logdens
        ld[is.na(ld) | is.infinite(ld)] <- -1e10
        
        logd[, k] <- log(max(pi_k[k], 1e-10)) + ld
        Qlist[[k]] <- res$Q
      }
    }
    
    max_log <- apply(logd, 1, max)
    g_exp <- exp(logd - max_log)
    
    s_g <- rowSums(g_exp)
    s_g[s_g == 0] <- 1e-10
    
    ll <- sum(log(s_g) + max_log)
    gam <- g_exp / s_g
    
    if (abs(ll - ll_old) < tol) break
    ll_old <- ll
    
    # ---- M-step ----
    N_k <- colSums(gam)
    pi_k <- pmax(N_k/n, 1e-4)
    pi_k <- pi_k/sum(pi_k)
    
    for (k in 1:K) {
      w <- gam[, k]
      
      # (a) marginal gamma parameters: weighted MLE
      for (j in 1:p) {
        x_j <- X[, j]
        
        obj <- function(par) {
          r <- -sum(
            w * dgamma(
              x_j,
              shape = par[1],
              rate = par[2],
              log = TRUE
            )
          )
          
          if (is.na(r) || is.infinite(r)) 1e10 else r
        }
        
        try({
          opt <- optim(
            c(psi[k, j], lambda[k, j]),
            obj,
            method = "L-BFGS-B",
            lower = c(1e-3, 1e-3),
            upper = c(100, 100),
            control = list(maxit = 30)
          )
          
          psi[k, j] <- opt$par[1]
          lambda[k, j] <- opt$par[2]
        }, silent = TRUE)
      }
      
      # (b) copula correlation matrix from weighted normal scores
      Qk <- tryCatch(
        mgmm_comp_logdens(
          X, psi[k, ], lambda[k, ], diag(p)
        )$Q,
        error = function(e) NULL
      )
      
      if (!is.null(Qk) && N_k[k] > p + 1) {
        Qc <- sweep(Qk, 2, colSums(w * Qk)/sum(w))
        S <- crossprod(Qc * sqrt(w))/sum(w)
        
        Mk <- tryCatch(cov2cor(S), error = function(e) diag(p))
        Mk[!is.finite(Mk)] <- 0
        
        Mk <- 0.98 * Mk + 0.02 * diag(p)
        
        if (all(eigen(
          Mk, symmetric = TRUE, only.values = TRUE
        )$values > 1e-6)) {
          M[[k]] <- Mk
        }
      }
    }
  }
  
  final_labels <- apply(gam, 1, which.max)
  
  list(
    labels = final_labels,
    pi = pi_k,
    psi = psi,
    lambda = lambda,
    M = M,
    loglik = ll
  )
}

# DATA GENERATORS

generate_case1 <- function(n, p, K, sep) {
  cc <- floor(n/K)
  n_actual <- cc*K
  
  X <- matrix(rnorm(n_actual*p), n_actual, p)
  y <- rep(1:K, each = cc)
  
  for (k in 1:K) {
    idx <- ((k - 1)*cc + 1):(k*cc)
    dim_to_shift <- ((k - 1) %% p) + 1
    
    X[idx, dim_to_shift] <- X[idx, dim_to_shift] +
      sep + rnorm(cc, 0, 0.5)
  }
  
  list(X = X, y = y)
}



case2_design <- "matched_shape"


generate_case2_original <- function(n, p, K, sep) {
  cc <- floor(n/K)
  n_actual <- cc*K
  
  X <- matrix(0, n_actual, p)
  y <- rep(1:K, each = cc)
  
  for (j in 1:p) {
    X[, j] <- rGZCG(
      n_actual,
      psi = 0.7,
      lambda = 1.0,
      theta = 5.4,
      omega = 5
    )
  }
  
  for (k in 1:K) {
    idx <- ((k - 1)*cc + 1):(k*cc)
    dim_to_shift <- ((k - 1) %% p) + 1
    X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep
  }
  
  list(X = X, y = y)
}

generate_case2 <- function(n, p, K, sep) {
  if (case2_design == "original_additive") {
    return(generate_case2_original(n, p, K, sep))
  }
  
  stopifnot(
    case2_design %in% c("matched_shape", "matched_rate"),
    p >= 2
  )
  
  cc <- floor(n/K)
  n_actual <- cc*K
  
  X <- matrix(0, n_actual, p)
  y <- rep(1:K, each = cc)
  
 
   pairs <- combn(p, 2)
  
  if (K > ncol(pairs)) {
    stop("Not enough unique coordinate patterns: increase p")
  }

    chosen <- integer(0)
  counts <- integer(p)
  
  for (k in seq_len(K)) {
    available <- setdiff(seq_len(ncol(pairs)), chosen)
    
    load <- vapply(
      available,
      function(i) sum(counts[pairs[, i]]),
      numeric(1)
    )
    
    pick <- available[which.min(load)]
    chosen <- c(chosen, pick)
    counts[pairs[, pick]] <- counts[pairs[, pick]] + 1L
  }
  
  psi <- .7
  theta <- 5.4
  omega_ref <- 5
  
  median0 <- qGZCG(.5, psi, 1, theta, omega_ref)
  
  for (k in seq_len(K)) {
    idx <- ((k - 1)*cc + 1):(k*cc)
    active <- pairs[, chosen[k]]
    
    for (j in seq_len(p)) {
      high <- j %in% active
      target_median <- median0 + (if (high) sep else 0)
      
      omega <- if (
        case2_design == "matched_shape" && !high
      ) .35 else omega_ref
      
      lambda <- qGZCG(.5, psi, 1, theta, omega)/target_median
      
      X[idx, j] <- qGZCG(
        runif(cc), psi, lambda, theta, omega
      )
    }
  }
  
  list(X = X, y = y)
}

generate_case3 <- function(n, p, K, sep) {
  cc <- floor(n/K)
  n_actual <- cc*K
  
  X <- matrix(0, n_actual, p)
  y <- rep(1:K, each = cc)
  
  for (j in 1:p) {
    X[, j] <- rZCG(
      n_actual,
      psi = 0.7,
      lambda = 1.2,
      theta = 5.33
    )
  }
  
  for (k in 1:K) {
    idx <- ((k - 1)*cc + 1):(k*cc)
    dim_to_shift <- ((k - 1) %% p) + 1
    
    X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep
  }
  
  list(X = X, y = y)
}

# ORIGINAL BENCHMARK REPLAY

replay_benchmark <- function(X, y_true, case_name, sep_val, n, K) {
  cat(paste("Running K=", K, "..."))
  
  results_case <- data.frame()
  
  pred_gmm <- tryCatch({
    mod <- Mclust(X, G = K, verbose = FALSE)
    if (is.null(mod)) rep(NA_integer_, n) else mod$classification
  }, error = function(e) rep(NA_integer_, n))
  
  pred_t <- tryCatch({
    mod <- teigen(X, Gs = K, verbose = FALSE, models = "UUUU")
    if (is.null(mod)) rep(NA_integer_, n) else mod$classification
  }, error = function(e) rep(NA_integer_, n))
  
  pred_ghd <- tryCatch({
    mod <- MGHD(
      X, G = K, scale = TRUE,
      max.iter = 500, label = NULL, eps = 1e-3
    )
    if (is.null(mod)) rep(NA_integer_, n) else mod@map
  }, error = function(e) rep(NA_integer_, n))
  
  zcg_fit <- NULL
  
  pred_zcg <- tryCatch({
    mod <- fit_ZCG_mixture(X, K)
    zcg_fit <- mod
    mod$labels
  }, error = function(e) rep(NA_integer_, n))
  
  pred_gzcg <- tryCatch({
    mod <- fit_GZCG_mixture(X, K)
    mod$labels
  }, error = function(e) rep(NA_integer_, n))
  
  pred_mgmm <- tryCatch({
    mod <- fit_MGMM_mixture(X, K)
    mod$labels
  }, error = function(e) rep(NA_integer_, n))
  
  models <- list(
    GMM = pred_gmm,
    tDist = pred_t,
    MixGHD = pred_ghd,
    ZCG = pred_zcg,
    GZCG = pred_gzcg,
    MGMM = pred_mgmm
  )
  
  for (m_name in names(models)) {
    pred <- models[[m_name]]
    
    valid <- length(pred) == length(y_true) &&
      !anyNA(pred) &&
      all(is.finite(pred)) &&
      all(pred %in% seq_len(K))
    
    acc <- if (valid) Acc.label(pred, y_true) else NA_real_
    ari <- if (valid) adjustedRandIndex(pred, y_true) else NA_real_
    
    results_case <- rbind(
      results_case,
      data.frame(
        Case = case_name,
        K_test = K,
        Model = m_name,
        Accuracy = round(acc, 4),
        ARI = round(ari, 4),
        Success = valid,
        Design = case2_design
      )
    )
  }
  
  return(list(
    results = results_case,
    reference_fit = zcg_fit
  ))
}

# SETTINGS

n <- 500
p <- 5
sep <- 10
n_rep <- 30L

test_Ks <- c(3L, 7L)

omega_grid <- c(0.25, 0.42, 1, 2.5, 5)
omega_reference_fit <- 1

stopifnot(
  identical(case2_design, "matched_shape"),
  sep == 10,
  p == 5,
  n == 500,
  all(omega_grid > 0),
  !anyDuplicated(omega_grid),
  omega_reference_fit %in% omega_grid
)

options(max.print = 100000)

results_by_K <- setNames(
  vector("list", length(test_Ks)),
  as.character(test_Ks)
)

# CONDITIONAL EZCGMM DENSITY

log_gamma_cdf <- function(x, psi, rate) {
  if (
    any(!is.finite(x) | x <= 0) ||
    !is.finite(psi) ||
    !is.finite(rate) ||
    psi <= 0 ||
    rate <= 0
  ) {
    stop("Invalid gamma arguments")
  }
  
  lg <- pgamma(x, shape = psi, rate = rate, log.p = TRUE)
  bad <- !is.finite(lg)
  
  if (any(bad)) {
    logz <- log(x[bad]) + log(rate)
    z <- exp(logz)
    
  
      if (any(!is.finite(logz) | !is.finite(z) | z > psi + 1)) {
      stop(
        "Gamma log CDF failed outside its reliable lower-tail series region"
      )
    }
    
    term <- rep(1, length(z))
    total <- term
    
    for (m in seq_len(500L)) {
      term <- term*z/(psi + m)
      total <- total + term
      
      if (all(term <= .Machine$double.eps*total)) break
    }
    
    if (any(term > .Machine$double.eps*total)) {
      stop("Lower-tail gamma series did not converge")
    }
    
    lg[bad] <- psi*logz - z - lgamma(psi + 1) + log(total)
  }
  
  if (any(!is.finite(lg))) stop("Non-finite gamma log CDF")
  
  pmin(lg, 0)
}

log_ZCG_cdf_reference <- function(x, par) {
 
   psi <- max(par[1], .01)
  rate <- max(par[2], .01)
  theta <- max(min(par[3], 50), .01)
  
  lg <- log_gamma_cdf(pmax(x, 1e-10), psi, rate)
  
 
   logh <- numeric(length(x))
  tiny <- lg < -15
  
  logh[tiny] <- log(pi^2/8) + 2*lg[tiny]
  logh[!tiny] <- log(2) +
    2*log(sin((pi/4)*exp(lg[!tiny])))
  
  logA <- log(theta) + 2*logh
  
  lognum <- logA
  regular <- logA >= -30
  
  lognum[regular] <- log(expm1(exp(logA[regular])))
  
  ans <- pmin(lognum - log(expm1(theta)), 0)
  
  if (any(!is.finite(ans))) {
    stop("Non-finite reference ZCG log CDF")
  }
  
  ans
}

reference_ZCG_log_cdf <- function(X, ref, K) {
  ans <- matrix(0, nrow(X), K)
  
  for (k in seq_len(K)) {
    for (j in seq_len(ncol(X))) {
      ans[, k] <- ans[, k] + log_ZCG_cdf_reference(
        X[, j],
        ref$reference_params[[k]][[j]]
      )
    }
  }
  
  ans
}


estep_nested <- function(X, ref, omega, log_cdf_sum = NULL) {
  stopifnot(length(omega) == 1L, is.finite(omega), omega > 0)
  
  logd <- ref$reference_log_joint
  
  if (omega != 1) {
    if (is.null(log_cdf_sum)) {
      stop("Missing ZCG reference log CDF")
    }
    
    logd <- logd + ncol(X)*log(omega) +
      (omega - 1)*log_cdf_sum
  }
  
  if (any(!is.finite(logd))) {
    stop("Invalid component log-joint scores")
  }
  
  maxlog <- apply(logd, 1, max)
  ex <- exp(logd - maxlog)
  rs <- rowSums(ex)
  tau <- ex/rs
  
  ll <- sum(maxlog + log(rs))
  
  if (!is.finite(ll) || any(!is.finite(tau))) {
    stop("Non-finite mixture likelihood")
  }
  
 
   scores <- if (ref$reference_labels_on_log_scale) logd else tau
  
  list(
    labels = apply(scores, 1, which.max),
    tau = tau,
    ll = ll
  )
}


run_fixed_omega_grid <- function(
    X, y_true, case_name, K, rep_id, reference_fit
) {
  had_seed <- exists(
    ".Random.seed",
    envir = .GlobalEnv,
    inherits = FALSE
  )
  
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  
 
   if (!is.null(reference_fit)) {
    E1 <- estep_nested(X, reference_fit, omega = 1)
    
    if (!identical(
      as.integer(E1$labels),
      as.integer(reference_fit$labels)
    )) {
      stop("Nested-model MAP labels differ from the original ZCGMM fit")
    }
    
  
      cdf_ref <- tryCatch(
      list(
        value = reference_ZCG_log_cdf(X, reference_fit, K),
        error = NULL
      ),
      error = function(e) {
        list(value = NULL, error = conditionMessage(e))
      }
    )
  } else {
    cdf_ref <- list(
      value = NULL,
      error = "Original ZCGMM fit failed"
    )
  }
  
  rows <- vector("list", length(omega_grid))
  partitions <- vector("list", length(omega_grid))
  posteriors <- vector("list", length(omega_grid))
  
  for (i in seq_along(omega_grid)) {
    omega <- omega_grid[i]
    
    cat(sprintf(
      "\n  EZCGMM | omega=%g | K=%d | Rep=%d\n",
      omega, K, rep_id
    ))
    
    fit <- tryCatch({
      if (is.null(reference_fit)) {
        stop("Original ZCGMM fit failed")
      }
      
      if (omega != 1 && !is.null(cdf_ref$error)) {
        stop(cdf_ref$error)
      }
      
   
         E <- estep_nested(
        X,
        reference_fit,
        omega,
        cdf_ref$value
      )
      
      list(
        labels = E$labels,
        tau = E$tau,
        status = if (omega == 1) {
          "shared_ZCGMM_reference"
        } else {
          "conditional_evaluation"
        },
        detail = "",
        loglik = E$ll,
        iterations = 0L
      )
    }, error = function(e) {
      cat("[failed]", conditionMessage(e), "\n")
      
      list(
        labels = NULL,
        tau = NULL,
        status = "failed",
        detail = conditionMessage(e),
        loglik = NA_real_,
        iterations = NA_integer_
      )
    })
    
    pred <- fit$labels
    
    valid <- length(pred) == length(y_true) &&
      !anyNA(pred) &&
      all(is.finite(pred)) &&
      all(pred %in% seq_len(K))
    
    acc <- if (valid) Acc.label(pred, y_true) else NA_real_
    ari <- if (valid) adjustedRandIndex(pred, y_true) else NA_real_
    
    partitions[[i]] <- if (valid) {
      as.integer(pred)
    } else {
      rep(NA_integer_, length(y_true))
    }
    
    posteriors[i] <- list(if (valid) fit$tau else NULL)
    
    cat(
      "  Status:", fit$status,
      " | Accuracy:", acc,
      " | ARI:", ari, "\n"
    )
    
    rows[[i]] <- data.frame(
      Case = case_name,
      K_test = K,
      Model = "EZCGMM",
      Accuracy = round(acc, 4),
      ARI = round(ari, 4),
      Success = valid,
      Design = case2_design,
      N_actual = length(y_true),
      Rep = rep_id,
      Omega = omega,
      Fit_status = if (valid) fit$status else "failed",
      Fit_detail = fit$detail,
      Fit_loglik = fit$loglik,
      Fit_iterations = fit$iterations
    )
  }
  
  out <- dplyr::bind_rows(rows)
  
 
   out$Partition_ARI_to_1 <- NA_real_
  out$Accuracy_difference_to_1 <- NA_real_
  out$ARI_difference_to_1 <- NA_real_
  out$Posterior_TV_to_1 <- NA_real_
  out$Label_change_fraction_to_1 <- NA_real_
  
  ref <- which(omega_grid == omega_reference_fit)
  
  if (length(ref) == 1L && out$Success[ref]) {
    for (i in seq_along(omega_grid)) {
      if (out$Success[i]) {
        out$Partition_ARI_to_1[i] <- adjustedRandIndex(
          partitions[[i]],
          partitions[[ref]]
        )
        
        out$Accuracy_difference_to_1[i] <-
          out$Accuracy[i] - out$Accuracy[ref]
        
        out$ARI_difference_to_1[i] <-
          out$ARI[i] - out$ARI[ref]
        
        out$Posterior_TV_to_1[i] <- mean(rowSums(
          abs(posteriors[[i]] - posteriors[[ref]])
        )/2)
        
        out$Label_change_fraction_to_1[i] <-
          mean(partitions[[i]] != partitions[[ref]])
      }
    }
  }
  
  out
}

# SUMMARY FUNCTIONS

safe_mean <- function(x) {
  if (any(is.finite(x))) {
    mean(x[is.finite(x)])
  } else {
    NA_real_
  }
}

safe_sd <- function(x) {
  if (sum(is.finite(x)) >= 2L) {
    sd(x[is.finite(x)])
  } else {
    NA_real_
  }
}

summarize_replications <- function(results) {
  results %>%
    dplyr::group_by(
      Case, Design, K_test, N_actual, Model, Omega
    ) %>%
    dplyr::summarise(
      Replications = dplyr::n_distinct(Rep),
      Successful = sum(Success),
      Failed = sum(!Success),
      Accuracy_mean = safe_mean(Accuracy),
      Accuracy_sd = safe_sd(Accuracy),
      ARI_mean = safe_mean(ARI),
      ARI_sd = safe_sd(ARI),
      .groups = "drop"
    ) %>%
    dplyr::arrange(K_test, Omega)
}

# STEP A: RECONSTRUCT AND CACHE ORIGINAL CASE 2 REFERENCES 


replay_case2_references <- function(K) {
  stopifnot(K %in% test_Ks)
  
  set.seed(42 + K - 2)  
  
  n_actual <- floor(n/K)*K
  entries <- vector("list", n_rep)
  
  for (rep_id in seq_len(n_rep)) {
    cat(sprintf(
      "\n==== ORIGINAL REPLAY: sep=%g | K=%d | Replication %02d / %02d ====\n",
      sep, K, rep_id, n_rep
    ))
    
    dat <- generate_case2(n_actual, p, K, sep)
    
    original <- replay_benchmark(
      dat$X, dat$y, "case2", sep, n_actual, K
    )
    
   
     z <- original$results[
      original$results$Model == "ZCG",
      ,
      drop = FALSE
    ]
    
    stopifnot(nrow(z) == 1L)
    
    z$Rep <- rep_id
    
    entries[[rep_id]] <- list(
      X = dat$X,
      y = dat$y,
      fit = original$reference_fit,
      zcg_score = z
    )
  }
  
  list(
    K = K,
    n = n,
    p = p,
    sep = sep,
    design = case2_design,
    n_rep = n_rep,
    entries = entries
  )
}

validate_reference_bank <- function(bank, K) {
  stopifnot(
    bank$K == K,
    bank$n == n,
    bank$p == p,
    bank$sep == sep,
    identical(bank$design, case2_design),
    bank$n_rep == n_rep,
    length(bank$entries) == n_rep
  )
  
  n_actual <- floor(n/K)*K
  
  for (i in seq_along(bank$entries)) {
    entry <- bank$entries[[i]]
    
    stopifnot(
      is.matrix(entry$X),
      nrow(entry$X) == n_actual,
      ncol(entry$X) == p,
      length(entry$y) == n_actual,
      all(entry$y %in% seq_len(K)),
      nrow(entry$zcg_score) == 1L,
      entry$zcg_score$Rep == i
    )
  }
}

# SENSITIVITY OF EZCGMM ONLY 

run_ezcgmm_only <- function(bank, K) {
  validate_reference_bank(bank, K)
  
  rows <- vector("list", n_rep)
  
  for (rep_id in seq_len(n_rep)) {
    cat(sprintf(
      "\n==== EZCGMM ONLY: K=%d | Replication %02d / %02d ====\n",
      K, rep_id, n_rep
    ))
    
    entry <- bank$entries[[rep_id]]
    
    extra <- run_fixed_omega_grid(
      entry$X,
      entry$y,
      "case2",
      K,
      rep_id,
      entry$fit
    )
    
    cols <- c("Accuracy", "ARI", "Success")
    
    z <- entry$zcg_score[, cols, drop = FALSE]
    e <- extra[extra$Omega == 1, cols, drop = FALSE]
    
    stopifnot(
      nrow(e) == 1L,
      isTRUE(all.equal(as.list(z), as.list(e), tolerance = 0))
    )
    
    extra$Reference_status <- if (is.null(entry$fit)) {
      "failed"
    } else {
      "returned"
    }
    
    rows[[rep_id]] <- extra
  }
  
  dplyr::bind_rows(rows)
}

# K=3 BLOCK 


K <- 3

if (!exists("case2_sep10_reference_K3", inherits = FALSE)) {
  case2_sep10_reference_K3 <- replay_case2_references(K)
}

results_K3 <- run_ezcgmm_only(case2_sep10_reference_K3, K)

stopifnot(nrow(results_K3) == n_rep * length(omega_grid))

results_by_K[["3"]] <- results_K3

summary_K3 <- summarize_replications(results_K3)

cat("\n========== K = 3 completed ==========\n")

print(
  as.data.frame(summary_K3),
  row.names = FALSE,
  max = 100000,
  digits = 4
)

# K=7 BLOCK 

K <- 7

if (!exists("case2_sep10_reference_K7", inherits = FALSE)) {
  case2_sep10_reference_K7 <- replay_case2_references(K)
}

results_K7 <- run_ezcgmm_only(case2_sep10_reference_K7, K)

stopifnot(nrow(results_K7) == n_rep * length(omega_grid))

results_by_K[["7"]] <- results_K7

summary_K7 <- summarize_replications(results_K7)

cat("\n========== K = 7 completed ==========\n")

print(
  as.data.frame(summary_K7),
  row.names = FALSE,
  max = 100000,
  digits = 7
)

# MERGE RESULTS 

all_results <- dplyr::bind_rows(results_by_K)

stopifnot(
  nrow(all_results) > 0L,
  all(all_results$Model == "EZCGMM"),
  !anyDuplicated(all_results[c("K_test", "Rep", "Omega")]),
  all(table(all_results$K_test, all_results$Omega) == n_rep)
)

sensitivity_results <- summarize_replications(all_results)
ezcg_summary <- sensitivity_results

cat("\n========== EZCGMM OMEGA SENSITIVITY RESULTS: CASE 2 ==========\n")

print(
  as.data.frame(sensitivity_results),
  row.names = FALSE,
  max = 100000,
  digits = 7
)



ezcg_effect <- all_results %>%
  dplyr::group_by(K_test, Omega) %>%
  dplyr::summarise(
    Successful = sum(Success),
    Loglik_per_observation_mean = safe_mean(Fit_loglik/N_actual),
    Mean_partition_ARI_to_1 = safe_mean(Partition_ARI_to_1),
    Mean_posterior_TV_to_1 = safe_mean(Posterior_TV_to_1),
    Mean_label_change_fraction_to_1 =
      safe_mean(Label_change_fraction_to_1),
    .groups = "drop"
  ) %>%
  dplyr::arrange(K_test, Omega)

cat("\n========== EZCGMM SENSITIVITY DIAGNOSTICS ==========\n")

print(
  as.data.frame(ezcg_effect),
  row.names = FALSE,
  max = 100000,
  digits = 7
)

cat("\n========== REFERENCE FIT STATUS ==========\n")

print(
  as.data.frame(
    all_results %>%
      dplyr::filter(Omega == 1) %>%
      dplyr::count(K_test, Reference_status)
  ),
  row.names = FALSE,
  max = 100000
)

# ACCURACY AND ARI LINE PLOTS 

plot_theme <- theme_bw(base_size = 13) +
  theme(
    axis.title = element_text(face = "bold"),
    plot.caption = element_text(
      hjust = 0.5,
      face = "bold",
      size = 12,
      margin = margin(t = 8)
    ),
    plot.caption.position = "panel",
    legend.title = element_text(face = "bold"),
    legend.position = "right",
    legend.direction = "vertical"
  )

make_omega_plot <- function(pd, metric, sd_metric, y_label, caption) {
  ggplot(
    pd,
    aes(
      x = Omega,
      y = .data[[metric]],
      color = Model,
      group = Model
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_errorbar(
      aes(
        ymin = .data[[metric]] - .data[[sd_metric]],
        ymax = .data[[metric]] + .data[[sd_metric]]
      ),
      width = 0.03,
      linewidth = 0.5
    ) +
    geom_point(size = 2.8) +
    scale_x_log10(
      breaks = omega_grid,
      labels = c("0.25", "0.46", "1", "2.5", "5")
    ) +
    scale_color_manual(values = c(EZCGMM = "#D62728")) +
    labs(
      x = expression(omega),
      y = y_label,
      color = "Model",
      caption = caption
    ) +
    plot_theme
}

sensitivity_plots <- list()

for (K_plot in sort(unique(sensitivity_results$K_test))) {
  pd <- sensitivity_results %>%
    dplyr::filter(K_test == K_plot)
  
  ps_acc <- make_omega_plot(
    pd,
    "Accuracy_mean",
    "Accuracy_sd",
    "Accuracy",
    "(a) Accuracy"
  )
  
  ps_ari <- make_omega_plot(
    pd,
    "ARI_mean",
    "ARI_sd",
    "ARI",
    "(b) ARI"
  )
  
  ps <- (
    ps_acc + ps_ari +
      plot_layout(guides = "collect") +
      plot_annotation(
        title = paste(
          "EZCGMM sensitivity: Heavy-tailed data, K =",
          K_plot
        )
      )
  ) &
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical"
    )
  
  sensitivity_plots[[as.character(K_plot)]] <- ps
  
  print(ps)
  
  ggsave(
    paste0(
      "Case2_EZCGMM_Sep10_Exact_Reference_K",
      K_plot,
      ".png"
    ),
    plot = ps,
    width = 10,
    height = 4.5,
    dpi = 300,
    bg = "white"
  )
}