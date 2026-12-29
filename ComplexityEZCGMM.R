

library(clue)
library(mclust)
library(teigen)
library(MixGHD)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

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
  n <- nrow(X); p <- ncol(X)
  X_safe <- log(pmax(X, 1e-5))
  km <- kmeans(X_safe, centers = K, nstart = 50, iter.max = 5000)
  labels <- km$cluster
  pi_k <- table(labels) / n
  if(length(pi_k) < K) pi_k <- rep(1/K, K)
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
      params[[k]][[j]] <- c(psi = m^2/(v+0.1), lambda = m/(v+0.1), theta = 3.0)
    }
  }
  
  ll_old <- -Inf
  for (iter in 1:max_iter) {
    gamma <- matrix(-1e10, n, K)
    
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
        }, silent = TRUE)
      }
    }
  }
  
  final_labels <- apply(gamma, 1, which.max)
  return(list(labels = final_labels, pi = pi_k, params = params, loglik = ll))
}

fit_GZCG_mixture <- function(X, K, max_iter = 5000, tol = 1e-6) {
  n <- nrow(X); p <- ncol(X)
  X_safe <- log(pmax(X, 1e-5))
  km <- kmeans(X_safe, centers = K, nstart = 50, iter.max = 5000)
  labels <- km$cluster
  pi_k <- table(labels) / n
  if(length(pi_k) < K) pi_k <- rep(1/K, K)
  params <- list()
  for (k in 1:K) {
    params[[k]] <- list()
    for (j in 1:p) {
      x_kj <- X[labels == k, j]
      x_kj <- x_kj[x_kj > 0]
      if (length(x_kj) < 3) x_kj <- X[, j]
      m <- mean(x_kj); v <- var(x_kj)
      if (is.na(v) || v < 0.01) v <- 0.5
      if (is.na(m) || m < 0.1) m <- 0.5
      params[[k]][[j]] <- c(psi = m^2/(v+0.1), lambda = m/(v+0.1), theta = 1.0, omega = 3.0)
    }
  }
  
  ll_old <- -Inf
  for (iter in 1:max_iter) {
    gamma <- matrix(-1e10, n, K)
    for (k in 1:K) {
      log_dens <- rep(log(max(pi_k[k], 1e-10)), n)
      for (j in 1:p) {
        p_kj <- params[[k]][[j]]
        ld <- tryCatch(dGZCG(X[, j], p_kj[1], p_kj[2], p_kj[3], p_kj[4], log = TRUE), error = function(e) rep(-1e10, n))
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
        x_j <- X[, j]; w_ik <- gamma[, k]
        
        obj <- function(p_vec) {
          res <- -sum(w_ik * dGZCG(x_j, p_vec[1], p_vec[2], p_vec[3], p_vec[4], log = TRUE))
          if (is.na(res) || is.infinite(res)) return(1e10)
          return(res)
        }
        try({
          opt <- optim(params[[k]][[j]], obj, method = "L-BFGS-B",
                       lower = c(0.0001, 0.0001, 0.0001, 0.01), upper = c(60, 60, 50, 30),
                       control = list(maxit = 30))
          params[[k]][[j]] <- opt$par
        }, silent = TRUE)
      }
    }
  }
  
  final_labels <- apply(gamma, 1, which.max)
  return(list(labels = final_labels, pi = pi_k, params = params, loglik = ll))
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
  
  km <- kmeans(log(pmax(X, 1e-5)), centers = K, nstart = 50, iter.max = 500)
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

generate_case2 <- function(n, p, K, sep) {
  cc <- floor(n / K)
  n_actual <- cc * K
  X <- matrix(0, n_actual, p)
  y <- rep(1:K, each = cc)
  for (j in 1:p) {
    X[, j] <- rGZCG(n_actual, psi = 0.7, lambda = 1.2, theta = 5, omega = 5)
  }
  for (k in 1:K) {
    idx <- ((k-1)*cc + 1):(k*cc)
    dim_to_shift <- ((k-1) %% p) + 1
    X[idx, dim_to_shift] <- X[idx, dim_to_shift] + sep
  }
  list(X = X, y = y)
}


# VARYING SAMPLE SIZE (N) 
cat("\n=== Computational Complexity: Varying N ===\n")

n_vals <- c(100, 500, 1000, 2000, 5000)
p_fixed <- 5
K_fixed <- 3
sep_fixed <- 2
n_rep_time <- 10  

time_N_results <- data.frame()

for (n_val in n_vals) {
  cat(paste("  N =", n_val, "\n"))
  n_actual <- floor(n_val / K_fixed) * K_fixed
  dat <- generate_case2(n_actual, p_fixed, K_fixed, sep_fixed)
  
  for (r in 1:n_rep_time) {
    # GMM
    t_gmm <- system.time({
      pred <- tryCatch(Mclust(dat$X, G=K_fixed, verbose=FALSE)$classification,
                       error=function(e) sample(1:K_fixed, n_actual, replace=TRUE))
    })["elapsed"]
    
    # TMM
    t_tmm <- system.time({
      pred <- tryCatch(teigen(dat$X, Gs=K_fixed, verbose=FALSE, models="UUUU")$classification,
                       error=function(e) sample(1:K_fixed, n_actual, replace=TRUE))
    })["elapsed"]
    
    # GHMM
    t_ghd <- system.time({
      pred <- tryCatch(MGHD(dat$X, G=K_fixed, scale=TRUE, max.iter=500, 
                            label=NULL, eps=1e-3)@map,
                       error=function(e) sample(1:K_fixed, n_actual, replace=TRUE))
    })["elapsed"]
    
    # ZCGMM
    t_zcg <- system.time({
      pred <- tryCatch(fit_ZCG_mixture(dat$X, K_fixed)$labels,
                       error=function(e) sample(1:K_fixed, n_actual, replace=TRUE))
    })["elapsed"]
    
    # GZCGMM
    t_gzcg <- system.time({
      pred <- tryCatch(fit_GZCG_mixture(dat$X, K_fixed)$labels,
                       error=function(e) sample(1:K_fixed, n_actual, replace=TRUE))
    })["elapsed"]
    
    # MGMM
    t_mgmm <- system.time({
      pred <- tryCatch(fit_MGMM_mixture(dat$X, K_fixed)$labels,
                       error=function(e) sample(1:K_fixed, n_actual, replace=TRUE))
    })["elapsed"]
    
    times <- c(GMM=t_gmm, TMM=t_tmm, GHMM=t_ghd, 
               ZCGMM=t_zcg, GZCGMM=t_gzcg, MGMM=t_mgmm)
    for (m in names(times)) {
      time_N_results <- rbind(time_N_results, data.frame(
        N = n_val, Rep = r, Model = m, Time_sec = times[m]
      ))
    }
  }
}

time_N_summary <- time_N_results %>%
  group_by(N, Model) %>%
  summarise(Time_mean = mean(Time_sec), Time_sd = sd(Time_sec), .groups = "drop")
print(time_N_summary,n=30)

