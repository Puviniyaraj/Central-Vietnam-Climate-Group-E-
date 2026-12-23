# R/inference_core.R
# Hypothesis testing, One-Way/Two-Way ANOVA, non-parametric fallbacks, and post-hoc checks.

run_group_inference <- function(
    data,
    value_col,
    group_col,
    alpha = 0.05,
    method = c("auto", "parametric", "nonparametric"),
    sample_cap = 5000L
) {
  method <- match.arg(method)
  
  if (!value_col %in% names(data)) stop("Missing value_col: ", value_col)
  if (!group_col %in% names(data)) stop("Missing group_col: ", group_col)
  
  df <- data.frame(
    y = as.numeric(data[[value_col]]),
    g = as.factor(data[[group_col]]),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$y) & !is.na(df$g), , drop = FALSE]
  df$g <- droplevels(df$g)
  
  k <- nlevels(df$g)
  if (k < 2) stop("Need at least 2 non-empty groups for inference.")
  
  # Normality & variance diagnostics (capped sample for Shapiro-Wilk stability)
  sample_y <- if (nrow(df) > sample_cap) sample(df$y, sample_cap) else df$y
  shapiro_p <- tryCatch(stats::shapiro.test(sample_y)$p.value, error = function(e) NA_real_)
  bartlett_p <- tryCatch(stats::bartlett.test(y ~ g, data = df)$p.value, error = function(e) NA_real_)
  
  use_nonparam <- switch(
    method,
    nonparametric = TRUE,
    parametric = FALSE,
    auto = is.na(shapiro_p) || shapiro_p < alpha
  )
  
  posthoc_tbl <- NULL
  fit <- NULL
  
  if (k == 2) {
    if (!use_nonparam) {
      use_welch <- is.na(bartlett_p) || bartlett_p < alpha
      fit <- stats::t.test(y ~ g, data = df, var.equal = !use_welch)
      summary_tbl <- data.frame(
        test = if (use_welch) "Welch Two-Sample t-test" else "Student Two-Sample t-test",
        statistic = unname(fit$statistic),
        df_1 = unname(fit$parameter),
        df_2 = NA_real_,
        p_value = fit$p.value,
        reject_h0 = fit$p.value < alpha,
        stringsAsFactors = FALSE
      )
    } else {
      fit <- stats::wilcox.test(y ~ g, data = df)
      summary_tbl <- data.frame(
        test = "Wilcoxon Rank-Sum (Mann-Whitney)",
        statistic = unname(fit$statistic),
        df_1 = NA_real_,
        df_2 = NA_real_,
        p_value = fit$p.value,
        reject_h0 = fit$p.value < alpha,
        stringsAsFactors = FALSE
      )
    }
  } else {
    if (!use_nonparam) {
      use_welch_anova <- is.na(bartlett_p) || bartlett_p < alpha
      if (!use_welch_anova) {
        fit <- stats::aov(y ~ g, data = df)
        s <- summary(fit)[[1]]
        summary_tbl <- data.frame(
          test = "One-Way ANOVA",
          statistic = s$`F value`[1],
          df_1 = s$Df[1],
          df_2 = s$Df[2],
          p_value = s$`Pr(>F)`[1],
          reject_h0 = s$`Pr(>F)`[1] < alpha,
          stringsAsFactors = FALSE
        )
        tuk <- stats::TukeyHSD(fit, conf.level = 1 - alpha)$g
        posthoc_tbl <- data.frame(
          comparison = rownames(tuk),
          diff = tuk[, "diff"],
          lwr = tuk[, "lwr"],
          upr = tuk[, "upr"],
          p_adj = tuk[, "p adj"],
          row.names = NULL
        )
      } else {
        fit <- stats::oneway.test(y ~ g, data = df, var.equal = FALSE)
        summary_tbl <- data.frame(
          test = "Welch One-Way ANOVA",
          statistic = unname(fit$statistic),
          df_1 = unname(fit$parameter[1]),
          df_2 = unname(fit$parameter[2]),
          p_value = fit$p.value,
          reject_h0 = fit$p.value < alpha,
          stringsAsFactors = FALSE
        )
        pw <- stats::pairwise.t.test(df$y, df$g, pool.sd = FALSE, p.adjust.method = "holm")
        posthoc_tbl <- pw$p.value
      }
    } else {
      fit <- stats::kruskal.test(y ~ g, data = df)
      summary_tbl <- data.frame(
        test = "Kruskal-Wallis Test",
        statistic = unname(fit$statistic),
        df_1 = unname(fit$parameter),
        df_2 = NA_real_,
        p_value = fit$p.value,
        reject_h0 = fit$p.value < alpha,
        stringsAsFactors = FALSE
      )
      pw <- stats::pairwise.wilcox.test(df$y, df$g, p.adjust.method = "BH")
      posthoc_tbl <- pw$p.value
    }
  }
  
  group_means <- stats::aggregate(y ~ g, data = df, FUN = function(v) {
    c(n = length(v), mean = mean(v), sd = stats::sd(v), median = stats::median(v))
  })
  group_summary <- data.frame(
    group = group_means$g,
    n = group_means$y[, "n"],
    mean = group_means$y[, "mean"],
    sd = group_means$y[, "sd"],
    median = group_means$y[, "median"],
    row.names = NULL
  )
  
  list(
    summary = summary_tbl,
    diagnostics = list(shapiro_p_sample = shapiro_p, bartlett_p = bartlett_p),
    group_summary = group_summary,
    posthoc = posthoc_tbl,
    model = fit
  )
}

run_two_way_anova <- function(data, value_col, factor_a = "season_group", factor_b = "decade", interaction = TRUE) {
  df <- data
  df[[value_col]] <- as.numeric(df[[value_col]])
  df[[factor_a]] <- factor(df[[factor_a]])
  df[[factor_b]] <- factor(df[[factor_b]])
  
  rhs <- if (interaction) paste0(factor_a, " * ", factor_b) else paste0(factor_a, " + ", factor_b)
  fml <- stats::as.formula(paste0(value_col, " ~ ", rhs))
  
  fit <- stats::aov(fml, data = df)
  tbl <- broom_like_anova <- summary(fit)[[1]]
  out_tbl <- data.frame(
    term = trimws(rownames(tbl)),
    df = tbl$Df,
    sum_sq = tbl$`Sum Sq`,
    mean_sq = tbl$`Mean Sq`,
    f_value = tbl$`F value`,
    p_value = tbl$`Pr(>F)`,
    row.names = NULL
  )
  
  list(table = out_tbl, model = fit)
}