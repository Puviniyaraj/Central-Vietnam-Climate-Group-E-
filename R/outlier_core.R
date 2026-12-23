# 1. Univariate Outlier Detection (Z-score + IQR)
detect_univariate_outliers <- function(data, value_col, z_thresh = 3.0, iqr_mult = 1.5) {
  if (!value_col %in% names(data)) {
    stop("Missing column: ", value_col)
  }
  
  x <- as.numeric(data[[value_col]])
  valid <- is.finite(x)
  
  # Z-score method
  mu <- mean(x[valid], na.rm = TRUE)
  s  <- stats::sd(x[valid], na.rm = TRUE)
  z_score <- if (!is.na(s) && s > 0) (x - mu) / s else rep(NA_real_, length(x))
  flag_z <- valid & abs(z_score) > z_thresh
  
  # IQR (Tukey fence) method
  q1 <- stats::quantile(x[valid], 0.25, na.rm = TRUE)
  q3 <- stats::quantile(x[valid], 0.75, na.rm = TRUE)
  iqr_val <- q3 - q1
  lower_fence <- unname(q1 - iqr_mult * iqr_val)
  upper_fence <- unname(q3 + iqr_mult * iqr_val)
  flag_iqr <- valid & (x < lower_fence | x > upper_fence)
  
  out <- data.frame(
    Date = if ("Date" %in% names(data)) data$Date else seq_len(nrow(data)),
    Year = if ("Year" %in% names(data)) data$Year else NA_integer_,
    season_group = if ("season_group" %in% names(data)) as.character(data$season_group) else NA_character_,
    value = x,
    z_score = z_score,
    flag_z = flag_z,
    flag_iqr = flag_iqr,
    flag_both = flag_z & flag_iqr,
    stringsAsFactors = FALSE
  )
  
  list(
    data = out,
    summary = data.frame(
      Method = c(paste0("Z-Score (|z| > ", z_thresh, ")"), paste0("IQR (", iqr_mult, "×IQR)"), "Both Flagged"),
      Outlier_Count = c(sum(flag_z, na.rm = TRUE), sum(flag_iqr, na.rm = TRUE), sum(flag_z & flag_iqr, na.rm = TRUE)),
      Percent = sprintf("%.2f%%", 100 * c(
        mean(flag_z[valid], na.rm = TRUE),
        mean(flag_iqr[valid], na.rm = TRUE),
        mean((flag_z & flag_iqr)[valid], na.rm = TRUE)
      )),
      stringsAsFactors = FALSE
    ),
    fences = c(lower = lower_fence, upper = upper_fence, mean = mu, sd = s)
  )
}

# 2. Multivariate Outlier Detection (Mahalanobis Distance)
detect_mahalanobis_outliers <- function(
    data,
    cols = c("Temp_C", "wind_ms", "Solar_wm2"),
    alpha = 0.01
) {
  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing columns for Mahalanobis distance: ", paste(missing_cols, collapse = ", "))
  }
  
  sub_df <- data[, cols, drop = FALSE]
  for (col in cols) sub_df[[col]] <- as.numeric(sub_df[[col]])
  
  keep <- stats::complete.cases(sub_df) & apply(sub_df, 1, function(r) all(is.finite(r)))
  mat <- as.matrix(sub_df[keep, , drop = FALSE])
  
  center <- colMeans(mat)
  cov_mat <- stats::cov(mat)
  
  # Compute squared Mahalanobis distance D^2 ~ Chi-square(df = p)
  d2 <- tryCatch(
    stats::mahalanobis(mat, center = center, cov = cov_mat),
    error = function(e) stop("Covariance matrix is singular: ", e$message)
  )
  
  p <- ncol(mat)
  cutoff <- stats::qchisq(1 - alpha, df = p)
  is_outlier <- d2 > cutoff
  
  res <- data[keep, , drop = FALSE]
  res$mahal_d2 <- d2
  res$is_mahal_outlier <- is_outlier
  
  # Rank top extreme compound events for climatological cross-referencing
  top_events <- res[order(-res$mahal_d2), , drop = FALSE]
  keep_cols <- intersect(c("Date", "Year", "season_group", cols, "Precip_mm", "mahal_d2"), names(top_events))
  top_events <- utils::head(top_events[, keep_cols, drop = FALSE], 15)
  
  list(
    data = res,
    cutoff = cutoff,
    df = p,
    alpha = alpha,
    n_outliers = sum(is_outlier, na.rm = TRUE),
    pct_outliers = 100 * mean(is_outlier, na.rm = TRUE),
    top_events = top_events
  )
}

# 3. GLM Influence Diagnostics (Cook's Distance)
compute_cooks_diagnostics <- function(glm_fit) {
  mod <- glm_fit$model
  cd <- stats::cooks.distance(mod)
  n <- length(cd)
  p <- length(stats::coef(mod))
  thresh <- 4 / n
  
  out <- data.frame(
    obs_index = seq_len(n),
    fitted = stats::fitted(mod),
    resid_deviance = stats::residuals(mod, type = "deviance"),
    cooks_d = as.numeric(cd),
    is_influential = as.numeric(cd) > thresh,
    stringsAsFactors = FALSE
  )
  
  # Attach Date/Year if available in model frame row indices
  if (!is.null(mod$data) && nrow(mod$data) == n) {
    if ("Date" %in% names(mod$data)) out$Date <- mod$data$Date
    if ("Year" %in% names(mod$data)) out$Year <- mod$data$Year
  }
  
  list(
    data = out,
    threshold = thresh,
    n_influential = sum(out$is_influential, na.rm = TRUE),
    top_influential = utils::head(out[order(-out$cooks_d), , drop = FALSE], 10)
  )
}