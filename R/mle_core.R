# R/mle_core.R
# 2-Parameter MLE Engine for Gamma, Weibull, and Normal distributions.

# --- Helper to select NLL and Score by distribution ---
.get_dist_fns <- function(dist) {
  if (dist == "gamma") {
    list(
      nll = nll_gamma_2p,
      score = score_gamma_2p,
      param_names = c("shape", "rate"),
      pos_only = TRUE,
      p1_positive = TRUE,
      p2_positive = TRUE
    )
  } else if (dist == "weibull") {
    list(
      nll = nll_weibull_2p,
      score = score_weibull_2p,
      param_names = c("shape", "scale"),
      pos_only = TRUE,
      p1_positive = TRUE,
      p2_positive = TRUE
    )
  } else {
    list(
      nll = nll_normal_2p,
      score = score_normal_2p,
      param_names = c("mean", "sd"),
      pos_only = FALSE,
      p1_positive = FALSE,
      p2_positive = TRUE
    )
  }
}

# --- Gamma (shape = alpha > 0, rate = beta > 0) ---
nll_gamma_2p <- function(params, x) {
  shape <- params[1]
  rate  <- params[2]
  if (!is.finite(shape) || !is.finite(rate) || shape <= 0 || rate <= 0 ||
      length(x) == 0L || any(!is.finite(x)) || any(x <= 0)) {
    return(1e12)
  }
  -sum(stats::dgamma(x, shape = shape, rate = rate, log = TRUE))
}

score_gamma_2p <- function(params, x) {
  shape <- params[1]
  rate  <- params[2]
  x <- x[is.finite(x) & x > 0]
  n <- length(x)
  c(
    shape = n * log(rate) - n * digamma(shape) + sum(log(x)),
    rate  = n * shape / rate - sum(x)
  )
}

# --- Weibull (shape = k > 0, scale = lambda > 0) ---
nll_weibull_2p <- function(params, x) {
  shape <- params[1]
  scale <- params[2]
  if (!is.finite(shape) || !is.finite(scale) || shape <= 0 || scale <= 0 ||
      length(x) == 0L || any(!is.finite(x)) || any(x <= 0)) {
    return(1e12)
  }
  -sum(stats::dweibull(x, shape = shape, scale = scale, log = TRUE))
}

score_weibull_2p <- function(params, x) {
  k <- params[1]
  lam <- params[2]
  x <- x[is.finite(x) & x > 0]
  n <- length(x)
  z <- x / lam
  log_z <- log(z)
  c(
    shape = n / k + sum(log_z) - sum((z^k) * log_z),
    scale = (k / lam) * sum((z^k) - 1)
  )
}

# --- Normal (mean = mu, sd = sigma > 0) ---
nll_normal_2p <- function(params, x) {
  mu    <- params[1]
  sigma <- params[2]
  if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0 ||
      length(x) == 0L || any(!is.finite(x))) {
    return(1e12)
  }
  -sum(stats::dnorm(x, mean = mu, sd = sigma, log = TRUE))
}

score_normal_2p <- function(params, x) {
  mu    <- params[1]
  sigma <- params[2]
  x <- x[is.finite(x)]
  n <- length(x)
  c(
    mean = sum(x - mu) / (sigma^2),
    sd   = -n / sigma + sum((x - mu)^2) / (sigma^3)
  )
}

# --- Main 2-Parameter MLE Function ---
fit_mle_2p <- function(x, dist = c("gamma", "weibull", "normal"), conf_level = 0.95) {
  dist <- match.arg(dist)
  spec <- .get_dist_fns(dist)
  
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  
  if (spec$pos_only) {
    x_use <- x[x > 0]
  } else {
    x_use <- x
  }
  
  if (length(x_use) < 2L) {
    stop("Need at least 2 valid observations to fit the ", dist, " distribution.")
  }
  
  m0 <- mean(x_use)
  v0 <- max(stats::var(x_use), 1e-6)
  
  if (dist == "gamma") {
    start <- c(max(m0^2 / v0, 0.2), max(m0 / v0, 0.02))
    opt <- stats::optim(
      par = start,
      fn = spec$nll,
      x = x_use,
      method = "L-BFGS-B",
      lower = c(1e-6, 1e-6),
      hessian = TRUE
    )
  } else if (dist == "weibull") {
    k_init <- max((stats::sd(log(x_use)) * pi / sqrt(6))^(-1), 0.2)
    lam_init <- max(m0, 0.1)
    start <- c(k_init, lam_init)
    opt <- stats::optim(
      par = start,
      fn = spec$nll,
      x = x_use,
      method = "L-BFGS-B",
      lower = c(1e-6, 1e-6),
      hessian = TRUE
    )
  } else {
    start <- c(m0, max(stats::sd(x_use), 1e-3))
    opt <- stats::optim(
      par = start,
      fn = spec$nll,
      x = x_use,
      method = "BFGS",
      hessian = TRUE
    )
  }
  
  est <- opt$par
  names(est) <- spec$param_names
  
  # Observed Fisher Information J(theta_hat) = -d^2 l / d theta^2 = Hessian of NLL
  obs_fisher <- opt$hessian
  rownames(obs_fisher) <- colnames(obs_fisher) <- spec$param_names
  
  cov_mat <- tryCatch(
    solve(obs_fisher),
    error = function(e) matrix(NA_real_, nrow = 2, ncol = 2, dimnames = dimnames(obs_fisher))
  )
  se <- sqrt(pmax(diag(cov_mat), 0))
  names(se) <- spec$param_names
  
  z_crit <- stats::qnorm(1 - (1 - conf_level) / 2)
  wald_ci <- cbind(
    lower = est - z_crit * se,
    upper = est + z_crit * se
  )
  rownames(wald_ci) <- spec$param_names
  
  score_vec <- spec$score(est, x_use)
  names(score_vec) <- spec$param_names
  
  list(
    dist = dist,
    conf_level = conf_level,
    n = length(x_use),
    n_excluded = length(x) - length(x_use),
    estimates = est,
    loglik = -opt$value,
    score_at_mle = score_vec,
    obs_fisher = obs_fisher,
    vcov = cov_mat,
    se = se,
    wald_ci = wald_ci,
    convergence = opt$convergence,
    data_used = x_use
  )
}

# --- Profile Likelihood Confidence Interval (Wilks' Theorem) ---
profile_ci_2p <- function(fit, param_idx = 1L, conf_level = 0.95) {
  param_idx <- as.integer(param_idx)
  stopifnot(param_idx %in% c(1L, 2L))
  
  spec <- .get_dist_fns(fit$dist)
  est <- fit$estimates
  x <- fit$data_used
  other_idx <- if (param_idx == 1L) 2L else 1L
  other_pos <- if (other_idx == 1L) spec$p1_positive else spec$p2_positive
  target_pos <- if (param_idx == 1L) spec$p1_positive else spec$p2_positive
  
  cutoff <- fit$loglik - 0.5 * stats::qchisq(conf_level, df = 1)
  
  prof_ll <- function(val) {
    if (target_pos && val <= 0) return(-Inf)
    
    interval_other <- if (other_pos) {
      c(1e-6, max(est[other_idx] * 10, 5))
    } else {
      c(est[1] - 10 * est[2], est[1] + 10 * est[2])
    }
    
    sub_opt <- stats::optimize(
      f = function(other_val) {
        p <- numeric(2)
        p[param_idx] <- val
        p[other_idx] <- other_val
        spec$nll(p, x)
      },
      interval = interval_other
    )
    -sub_opt$objective
  }
  
  step <- max(abs(est[param_idx]) * 0.05, 0.02)
  
  # Search upper bound
  hi <- est[param_idx]
  hi_limit <- if (!target_pos) est[1] + 5 * est[2] else est[param_idx] * 5 + 50
  while (prof_ll(hi + step) > cutoff && (hi + step) < hi_limit) {
    hi <- hi + step
  }
  upper_ci <- stats::uniroot(
    function(v) prof_ll(v) - cutoff,
    lower = est[param_idx],
    upper = hi + step
  )$root
  
  # Search lower bound
  lo <- est[param_idx]
  min_bound <- if (target_pos) 1e-6 else est[param_idx] - 5 * est[2]
  while (prof_ll(lo - step) > cutoff && (lo - step) > min_bound) {
    lo <- lo - step
  }
  lower_ci <- stats::uniroot(
    function(v) prof_ll(v) - cutoff,
    lower = max(lo - step, min_bound),
    upper = est[param_idx]
  )$root
  
  c(lower = lower_ci, upper = upper_ci)
}

# --- Profile Likelihood Curve & Interval Comparison for Plotting ---
profile_curve_2p <- function(fit, param_idx = 1L, conf_level = 0.95, n_pts = 40L) {
  ci <- tryCatch(
    profile_ci_2p(fit, param_idx = param_idx, conf_level = conf_level),
    error = function(e) fit$wald_ci[param_idx, ]
  )
  spec <- .get_dist_fns(fit$dist)
  est <- fit$estimates
  x <- fit$data_used
  other_idx <- if (param_idx == 1L) 2L else 1L
  other_pos <- if (other_idx == 1L) spec$p1_positive else spec$p2_positive
  target_pos <- if (param_idx == 1L) spec$p1_positive else spec$p2_positive
  
  span <- max(ci[2] - ci[1], 4 * fit$se[param_idx], na.rm = TRUE)
  lo <- if (target_pos) max(est[param_idx] - 0.75 * span, 1e-4) else est[param_idx] - 0.75 * span
  hi <- est[param_idx] + 0.75 * span
  grid <- sort(unique(c(seq(lo, hi, length.out = n_pts), est[param_idx])))
  
  interval_other <- if (other_pos) {
    c(1e-6, max(est[other_idx] * 10, 5))
  } else {
    c(est[1] - 10 * est[2], est[1] + 10 * est[2])
  }
  
  prof_vals <- vapply(grid, function(val) {
    sub_opt <- stats::optimize(
      f = function(other_val) {
        p <- numeric(2)
        p[param_idx] <- val
        p[other_idx] <- other_val
        spec$nll(p, x)
      },
      interval = interval_other
    )
    -sub_opt$objective
  }, numeric(1))
  
  list(
    grid = grid,
    prof_ll = prof_vals,
    cutoff = fit$loglik - 0.5 * stats::qchisq(conf_level, df = 1),
    profile_ci = ci,
    wald_ci = fit$wald_ci[param_idx, ],
    mle = est[param_idx],
    param_name = spec$param_names[param_idx]
  )
}

# --- 2D Log-Likelihood Surface Grid for Contour / Surface Plots ---
loglik_surface_2p <- function(fit, p1_seq = NULL, p2_seq = NULL, n_grid = 25L) {
  spec <- .get_dist_fns(fit$dist)
  est <- fit$estimates
  x <- fit$data_used
  
  if (is.null(p1_seq)) {
    span1 <- max(3 * fit$se[1], 0.2 * abs(est[1]), 0.05, na.rm = TRUE)
    lo1 <- if (spec$p1_positive) max(est[1] - span1, 1e-3) else est[1] - span1
    p1_seq <- seq(lo1, est[1] + span1, length.out = n_grid)
  }
  
  if (is.null(p2_seq)) {
    span2 <- max(3 * fit$se[2], 0.2 * abs(est[2]), 0.05, na.rm = TRUE)
    lo2 <- if (spec$p2_positive) max(est[2] - span2, 1e-3) else est[2] - span2
    p2_seq <- seq(lo2, est[2] + span2, length.out = n_grid)
  }
  
  z_mat <- outer(
    p1_seq,
    p2_seq,
    Vectorize(function(a, b) -spec$nll(c(a, b), x))
  )
  
  list(
    p1 = p1_seq,
    p2 = p2_seq,
    z = z_mat,
    mle = est,
    param_names = spec$param_names
  )
}

# --- Theoretical vs. Empirical Quantiles for Q-Q Goodness-of-Fit ---
qq_points_2p <- function(fit) {
  x_sorted <- sort(fit$data_used)
  n <- length(x_sorted)
  probs <- stats::ppoints(n)
  est <- fit$estimates
  
  theo_q <- if (fit$dist == "gamma") {
    stats::qgamma(probs, shape = est[1], rate = est[2])
  } else if (fit$dist == "weibull") {
    stats::qweibull(probs, shape = est[1], scale = est[2])
  } else {
    stats::qnorm(probs, mean = est[1], sd = est[2])
  }
  
  data.frame(
    theoretical = theo_q,
    empirical = x_sorted
  )
}