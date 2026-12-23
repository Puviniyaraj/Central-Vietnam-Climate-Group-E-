# R/glm_core.R
# Generalized Linear Models for climate trends, positive rainfall, and extreme-day counts.

fit_climate_glm <- function(
    data,
    formula,
    family_name = c("gaussian", "Gamma", "poisson", "quasipoisson", "negbin")
) {
  family_name <- match.arg(family_name)
  
  if (family_name == "negbin") {
    if (!requireNamespace("MASS", quietly = TRUE)) {
      stop("Package 'MASS' is required for family_name = 'negbin'.")
    }
    mod <- MASS::glm.nb(formula = formula, data = data)
    sm <- summary(mod)
    aic_val <- stats::AIC(mod)
    disp_val <- mod$theta
  } else {
    fam <- switch(
      family_name,
      gaussian = stats::gaussian(link = "identity"),
      Gamma = stats::Gamma(link = "log"),
      poisson = stats::poisson(link = "log"),
      quasipoisson = stats::quasipoisson(link = "log")
    )
    mod <- stats::glm(formula = formula, data = data, family = fam)
    sm <- summary(mod)
    aic_val <- if (is.na(stats::AIC(mod))) NA_real_ else stats::AIC(mod)
    disp_val <- sm$dispersion
  }
  
  coef_tbl <- data.frame(
    term = rownames(sm$coefficients),
    estimate = sm$coefficients[, 1],
    std_error = sm$coefficients[, 2],
    stat = sm$coefficients[, 3],
    p_value = sm$coefficients[, 4],
    row.names = NULL
  )
  
  # Overdispersion ratio check (helpful for Poisson -> Negative Binomial justification)
  disp_ratio <- if (mod$df.residual > 0) {
    sum(stats::residuals(mod, type = "pearson")^2, na.rm = TRUE) / mod$df.residual
  } else {
    NA_real_
  }
  
  list(
    model = mod,
    family = family_name,
    coefficients = coef_tbl,
    aic = aic_val,
    deviance = mod$deviance,
    df_residual = mod$df.residual,
    dispersion = disp_val,
    pearson_dispersion_ratio = disp_ratio,
    cooks_d = stats::cooks.distance(mod),
    fitted = stats::fitted(mod),
    residuals_pearson = stats::residuals(mod, type = "pearson"),
    residuals_deviance = stats::residuals(mod, type = "deviance")
  )
}