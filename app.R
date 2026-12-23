# app.R
# STS3409 Computational Statistics — ASEAN Climate MLE Studio (Central Vietnam, 1960–2014)

library(shiny)
library(bslib)
library(bsicons)
library(dplyr)
library(plotly)
library(ggplot2)

source("R/mle_core.R")

# Fallback guard in case R/mle_core.R was not re-sourced in the current session
if (!exists("profile_curve_2p", mode = "function")) {
  profile_curve_2p <- function(fit, param_idx = 1L, conf_level = 0.95, n_grid = 41L) {
    param_idx <- as.integer(param_idx)
    est <- fit$estimates[param_idx]
    se  <- fit$se[param_idx]
    z   <- stats::qnorm(1 - (1 - conf_level) / 2)
    grid <- seq(max(if (est > 0) 1e-4 else -Inf, est - 3 * se), est + 3 * se, length.out = n_grid)
    ci <- if (exists("profile_ci_2p", mode = "function")) {
      matrix(profile_ci_2p(fit, param_idx = param_idx, conf_level = conf_level), nrow = 1)
    } else {
      matrix(c(est - z * se, est + z * se), nrow = 1)
    }
    list(
      grid = grid,
      prof_ll = rep(fit$loglik, length(grid)),
      mle = unname(est),
      cutoff = fit$loglik - 0.5 * stats::qchisq(conf_level, df = 1),
      profile_ci = ci,
      wald_ci = as.numeric(fit$wald_ci[param_idx, ]),
      param_name = names(fit$estimates)[param_idx]
    )
  }
}

# Optional Assignment 2 modules (isolated in R/)
has_prep_ga2     <- file.exists("R/prep_ga2_data.R")
has_inf_core     <- file.exists("R/inference_core.R")
has_glm_core     <- file.exists("R/glm_core.R")
has_outlier_core <- file.exists("R/outlier_core.R")

if (has_prep_ga2)     source("R/prep_ga2_data.R")
if (has_inf_core)     source("R/inference_core.R")
if (has_glm_core)     source("R/glm_core.R")
if (has_outlier_core) source("R/outlier_core.R")

# --- 1. Load & Validate Dataset ---
climate_df <- read.csv("data/central_vietnam_clean.csv", stringsAsFactors = FALSE, check.names = FALSE)
climate_df$Date <- as.Date(climate_df$Date)
if (!"wind_ms" %in% names(climate_df) && "Wind_ms" %in% names(climate_df)) {
  names(climate_df)[names(climate_df) == "Wind_ms"] <- "wind_ms"
}
if (!"Solar_wm2" %in% names(climate_df) && "Solar_Wm2" %in% names(climate_df)) {
  climate_df$Solar_wm2 <- suppressWarnings(as.numeric(climate_df$Solar_Wm2))
}
climate_df$MonthName <- factor(month.abb[climate_df$Month], levels = month.abb)

build_ga2_frame <- function(df, extreme_quantile = 0.95) {
  if (exists("prep_ga2_climate_data", mode = "function")) {
    tmp_csv <- tempfile(fileext = ".csv")
    out <- tryCatch(
      prep_ga2_climate_data(
        clean_path = "data/central_vietnam_clean.csv",
        out_path = tmp_csv,
        extreme_quantile = extreme_quantile
      ),
      error = function(e) NULL
    )
    unlink(tmp_csv)
    if (!is.null(out)) {
      if (!"Solar_Wm2" %in% names(out) && "Solar_wm2" %in% names(out)) {
        out$Solar_Wm2 <- out$Solar_wm2
      }
      return(out)
    }
  }
  
  out <- df
  out$Year <- as.integer(out$Year)
  out$Month <- as.integer(out$Month)
  out$Precip_mm <- suppressWarnings(as.numeric(out$Precip_mm))
  out$Temp_C <- suppressWarnings(as.numeric(out$Temp_C))
  out$wind_ms <- suppressWarnings(as.numeric(out$wind_ms))
  if ("Solar_Wm2" %in% names(out) && !"Solar_wm2" %in% names(out)) {
    out$Solar_wm2 <- suppressWarnings(as.numeric(out$Solar_Wm2))
  }
  out$season_group <- if ("Season" %in% names(out) && any(!is.na(out$Season))) {
    factor(as.character(out$Season))
  } else {
    factor(ifelse(out$Month %in% 9:12, "Typhoon / Wet (Sep-Dec)", "Drier Season (Jan-Aug)"))
  }
  out$decade <- factor(paste0((out$Year %/% 10L) * 10L, "s"))
  if ("Era" %in% names(out)) out$Era <- factor(out$Era)
  if (!"is_wet_day" %in% names(out)) out$is_wet_day <- as.integer(out$Precip_mm > 0)
  out$precip_pos <- ifelse(out$Precip_mm > 0, out$Precip_mm, NA_real_)
  wet_vals <- out$Precip_mm[out$Precip_mm > 0 & is.finite(out$Precip_mm)]
  thresh <- stats::quantile(wet_vals, probs = extreme_quantile, na.rm = TRUE)
  out$extreme_rain_day <- as.integer(is.finite(out$Precip_mm) & out$Precip_mm >= thresh)
  out
}

ga2_df <- build_ga2_frame(climate_df)

VAR_CHOICES <- c(
  "Precipitation (mm/day)" = "Precip_mm",
  "Air Temperature (°C)"   = "Temp_C",
  "Wind Speed (m/s)"       = "wind_ms",
  "Solar Radiation (W/m²)" = "Solar_Wm2"
)

VAR_UNITS <- c(
  Precip_mm = "mm/day",
  Temp_C    = "°C",
  wind_ms   = "m/s",
  Solar_Wm2 = "W/m²"
)

DIST_CHOICES <- c(
  "Gamma (shape α, rate β)"    = "gamma",
  "Weibull (shape k, scale λ)" = "weibull",
  "Normal (mean μ, sd σ)"      = "normal"
)

# --- 2. Polished Scientific Theme & Custom CSS ---
app_theme <- bs_theme(
  version = 5,
  bootswatch = "zephyr",
  primary = "#0B3C5D",
  secondary = "#328CC1",
  success = "#1D8348",
  info = "#1F618D",
  warning = "#D9822B",
  danger = "#C0392B",
  base_font = font_google("Inter"),
  heading_font = font_google("Plus Jakarta Sans"),
  code_font = font_google("JetBrains Mono")
)

custom_css <- tags$head(tags$style(HTML("
  body { background-color: #F0F4F8; color: #102A43; }
  .navbar {
    background: linear-gradient(90deg, #092C48 0%, #0B3C5D 55%, #165B88 100%) !important;
    box-shadow: 0 3px 14px rgba(9, 44, 72, 0.22);
    padding-top: 0.6rem;
    padding-bottom: 0.6rem;
  }
  .navbar-brand { font-weight: 700; font-size: 1.08rem; letter-spacing: -0.01em; }
  .navbar-nav .nav-link { font-weight: 500; font-size: 0.92rem; padding-left: 0.85rem !important; padding-right: 0.85rem !important; }
  .sidebar {
    background: #FFFFFF !important;
    border-right: 1px solid #D9E2EC;
    box-shadow: 2px 0 10px rgba(16, 42, 67, 0.03);
  }
  .card {
    border: 1px solid #E2E8F0;
    border-radius: 14px;
    box-shadow: 0 4px 16px rgba(16, 42, 67, 0.05);
    margin-bottom: 16px;
    background: #FFFFFF;
    overflow: visible !important;
  }
  .card-body { overflow: visible !important; }
  .card-header {
    background: linear-gradient(180deg, #FFFFFF 0%, #F8FAFC 100%);
    border-bottom: 1px solid #E2E8F0;
    font-weight: 700;
    font-size: 0.94rem;
    color: #0B3C5D;
    border-radius: 14px 14px 0 0 !important;
    padding: 0.72rem 1.05rem;
  }
  .bslib-value-box {
    border-radius: 14px !important;
    border: 1px solid rgba(255,255,255,0.18);
    box-shadow: 0 6px 16px rgba(11, 60, 93, 0.10);
  }
  .hero-strip {
    background: linear-gradient(135deg, #FFFFFF 0%, #EBF4FA 100%);
    border-left: 5px solid #0B3C5D;
    border-radius: 12px;
    padding: 12px 18px;
    margin-bottom: 16px;
    box-shadow: 0 2px 8px rgba(16, 42, 67, 0.04);
  }
  .rationale-card {
    background: #F8FAFC;
    border-left: 4px solid #328CC1;
    border-radius: 8px;
    padding: 12px 15px;
    margin-bottom: 12px;
    font-size: 0.91rem;
    line-height: 1.55;
  }
  table.table { font-size: 0.89rem; margin-bottom: 0; }
  table.table thead th {
    background-color: #EBF2F7;
    color: #0B3C5D;
    font-weight: 700;
    border-bottom: 2px solid #BCCCDC;
  }
")))

ui <- page_navbar(
  title = tags$span(
    bs_icon("globe-asia-australia", class = "me-2"),
    "ASEAN Climate MLE Studio · Central Vietnam"
  ),
  theme = app_theme,
  header = custom_css,
  inverse = TRUE,
  fillable = FALSE,
  
  sidebar = sidebar(
    width = 300,
    title = tags$span(bs_icon("sliders2-vertical", class = "me-1"), " Experiment Controls"),
    selectInput("var", "1. Climate Variable (4 Available):", choices = VAR_CHOICES, selected = "Precip_mm"),
    selectInput("dist", "2. Candidate Distribution:", choices = DIST_CHOICES, selected = "gamma"),
    selectInput(
      "subset_mode", "3. Temporal Stratification (i.i.d. Control):",
      choices = c(
        "Typhoon / Wet Season (Sep–Dec)" = "Typhoon / Wet (Sep-Dec)",
        "Drier Season (Jan–Aug)"         = "Drier Season (Jan-Aug)",
        "Annual Block Maxima (1960–2014)" = "annual_max",
        "All Daily Observations (Raw)"   = "all"
      ),
      selected = "Typhoon / Wet (Sep-Dec)"
    ),
    selectInput(
      "era", "4. Multi-Decadal Climate Era:",
      choices = c(
        "Full 55-Year Record (1960–2014)" = "all",
        "Early Baseline (1960–1987)"      = "1960-1987 (Early)",
        "Recent Warming Era (1988–2014)"  = "1988-2014 (Recent)"
      ),
      selected = "all"
    ),
    sliderInput("conf_level", "5. Confidence Level (1 − α):", min = 0.90, max = 0.99, value = 0.95, step = 0.01),
    hr(),
    actionButton("about_btn", "About & Methodology", icon = icon("circle-info"), class = "btn-outline-primary btn-sm w-100 mb-3"),
    div(
      class = "small text-muted",
      tags$div(class = "mb-1", bs_icon("database-fill-check", class = "text-primary"), strong(" Source:"), " NASA Earthdata GLDAS-2.0"),
      tags$div(class = "mb-1", bs_icon("geo-alt-fill", class = "text-danger"), strong(" Region:"), " Central Vietnam (1960–2014)"),
      tags$div(class = "mb-2", bs_icon("calendar-range", class = "text-success"), strong(" Volume:"), " 55 Years (n = 20,089 days)"),
      tags$div(class = "p-2 rounded bg-light border",
               bs_icon("lightbulb-fill", class = "text-warning"),
               " Tip: Compare ", strong("Annual Block Maxima"), " vs. ", strong("Typhoon Season"), " on Tab 3 to observe asymmetric Profile Likelihood CIs.")
    )
  ),
  
  nav_panel(
    title = "1. Data Explorer",
    icon = bs_icon("graph-up-arrow"),
    div(
      class = "hero-strip d-flex justify-content-between align-items-center flex-wrap",
      div(
        tags$h5(class = "mb-1 fw-bold text-primary", "Exploratory Climatology & Temporal Dependency Check"),
        tags$span(class = "small text-muted", "Inspecting 55 years of daily NASA GLDAS records across Central Vietnam's monsoon regimes.")
      ),
      uiOutput("active_badge")
    ),
    layout_columns(
      fill = FALSE,
      value_box(title = "Sample Size (n)", value = textOutput("vb_n"), showcase = bs_icon("calendar3"), theme = "primary"),
      value_box(title = "Sample Mean ± SD", value = textOutput("vb_mean_sd"), showcase = bs_icon("bullseye"), theme = "info"),
      value_box(title = "Skewness / Wet-Day %", value = textOutput("vb_skew_wet"), showcase = bs_icon("droplet-half"), theme = "warning"),
      value_box(title = "Lag-1 Autocorrelation (ρ₁)", value = textOutput("vb_acf1"), showcase = bs_icon("activity"), theme = "secondary")
    ),
    layout_columns(
      col_widths = c(8, 4),
      card(min_height = "390px", card_header("Historical Time Series & Rolling Annual Trend (1960–2014)"), plotlyOutput("ts_plot", height = "330px")),
      card(min_height = "390px", card_header("Monsoon vs. Drier Regime Boxplot"), plotlyOutput("season_box", height = "330px"))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(min_height = "360px", card_header("Monthly Climatological Cycle (Mean & 90th Percentile Extremes)"), plotlyOutput("monthly_profile", height = "300px")),
      card(min_height = "360px", card_header("Sample Autocorrelation Function (ACF Lags 1–20: i.i.d. Check)"), plotlyOutput("acf_plot", height = "300px"))
    )
  ),
  
  nav_panel(
    title = "2. MLE Engine",
    icon = bs_icon("cpu-fill"),
    uiOutput("support_banner"),
    layout_columns(
      fill = FALSE,
      value_box(title = "Maximized Log-Likelihood l(θ̂)", value = textOutput("vb_ll"), showcase = bs_icon("reception-4"), theme = "primary"),
      value_box(title = "Numerical Optimizer", value = textOutput("vb_conv"), showcase = bs_icon("check-circle-fill"), theme = "success"),
      value_box(title = "Score Root Norm ||∇l(θ̂)||∞", value = textOutput("vb_score"), showcase = bs_icon("crosshair2"), theme = "info"),
      value_box(title = "Model Selection (AIC / BIC)", value = textOutput("vb_aic_bic"), showcase = bs_icon("trophy-fill"), theme = "warning")
    ),
    layout_columns(
      col_widths = c(7, 5),
      card(
        card_header("MLE Parameter Estimates, Score Roots & Interval Comparison"),
        tableOutput("mle_table"),
        tags$hr(class = "my-2"),
        tags$div(
          class = "small text-muted px-2 pb-1",
          bs_icon("info-circle"), " ",
          strong("Score Root Verification: "),
          "Analytical gradient ∇l(θ̂) ≈ 0 confirms a true stationary maximum. Compare symmetric Wald CIs against asymmetric Profile Likelihood CIs."
        )
      ),
      card(card_header("Climatological & Statistical Justification"), uiOutput("clim_notes"))
    ),
    card(
      card_header("Candidate Distribution Benchmark — Ranked by AIC, BIC & Kolmogorov–Smirnov Fit"),
      tableOutput("model_comp_table")
    )
  ),
  
  nav_panel(
    title = "3. Likelihood Surfaces",
    icon = bs_icon("layers-fill"),
    layout_columns(
      col_widths = c(6, 6),
      card(
        min_height = "510px",
        card_header(
          class = "d-flex justify-content-between align-items-center",
          tags$span(bs_icon("compass-fill"), " Joint Log-Likelihood Surface l(θ₁, θ₂)"),
          radioButtons("surf_type", NULL, choices = c("2D Contour + Wilks Region" = "contour", "3D Surface" = "surface"), inline = TRUE)
        ),
        plotlyOutput("ll_surface_plot", height = "440px")
      ),
      card(
        min_height = "510px",
        card_header(
          class = "d-flex justify-content-between align-items-center",
          tags$span(bs_icon("bounding-box-circles"), " Profile Log-Likelihood Curve (Asymmetry Check)"),
          radioButtons("prof_param", NULL, choices = c("Parameter 1" = 1, "Parameter 2" = 2), inline = TRUE)
        ),
        plotlyOutput("prof_plot", height = "440px")
      )
    )
  ),
  
  nav_panel(
    title = "4. Inference & Diagnostics",
    icon = bs_icon("clipboard2-pulse-fill"),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Observed Fisher Information Matrix I(θ̂) = −∇²l(θ̂)"), tableOutput("fisher_table")),
      card(card_header("Asymptotic Covariance Matrix Cov(θ̂) = I(θ̂)⁻¹"), tableOutput("vcov_table"))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(min_height = "380px", card_header("1. Empirical Histogram + Fitted MLE Density Overlay"), plotlyOutput("pdf_overlay_plot", height = "320px")),
      card(min_height = "380px", card_header("2. Empirical vs. Theoretical CDF Overlay"), plotlyOutput("cdf_plot", height = "320px"))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(min_height = "380px", card_header("3. Theoretical vs. Empirical Q-Q Goodness-of-Fit Plot"), plotlyOutput("qq_plot", height = "320px")),
      card(min_height = "380px", card_header("4. PIT Residual Uniformity Check U = F̂(X) ~ Uniform(0,1)"), plotlyOutput("pit_plot", height = "320px"))
    )
  ),
  
  nav_panel(
    title = "5. Group Inference",
    icon = bs_icon("bar-chart-steps"),
    layout_sidebar(
      sidebar = sidebar(
        width = 280,
        selectInput("inf_response", "Response Variable:", choices = c("Temp_C", "Precip_mm", "wind_ms", "Solar_wm2"), selected = "Temp_C"),
        selectInput("inf_group", "Grouping Factor:", choices = c("season_group", "decade", "Era"), selected = "season_group"),
        radioButtons("inf_method", "Test Family:", choices = c("parametric", "nonparametric"), selected = "parametric"),
        actionButton("run_inf_btn", "Run Inference", class = "btn-primary w-100 mt-2")
      ),
      card(card_header("Group Summary Statistics"), tableOutput("inf_summary_tbl")),
      card(card_header("Primary Test Output (t / ANOVA / Wilcoxon / Kruskal)"), verbatimTextOutput("inf_test_out")),
      card(card_header("Post-Hoc Comparisons"), verbatimTextOutput("inf_posthoc_out")),
      card(card_header("Two-Way ANOVA (season_group × decade on Temp_C)"), verbatimTextOutput("inf_2way_out"))
    )
  ),
  
  nav_panel(
    title = "6. GLMs (GA2)",
    icon = bs_icon("diagram-3-fill"),
    layout_sidebar(
      sidebar = sidebar(
        width = 280,
        selectInput(
          "glm_preset", "GLM Model Preset:",
          choices = c(
            "Gaussian (Temp_C ~ Year + season_group + wind_ms + Solar_wm2)" = "gaussian",
            "Gamma log-link (precip_pos ~ Year + season_group + Temp_C)" = "Gamma",
            "Poisson (annual extreme_days ~ Year + season_group + wind_ms)" = "poisson",
            "Quasi-Poisson (annual extreme_days)" = "quasipoisson",
            "Negative Binomial (annual extreme_days)" = "negbin"
          ),
          selected = "gaussian"
        ),
        actionButton("run_glm_btn", "Fit GLM", class = "btn-primary w-100 mt-2")
      ),
      layout_columns(
        fill = FALSE,
        value_box(title = "Dispersion Ratio", value = textOutput("vb_glm_disp"), showcase = bs_icon("speedometer2"), theme = "primary"),
        value_box(title = "AIC", value = textOutput("vb_glm_aic"), showcase = bs_icon("award"), theme = "info")
      ),
      uiOutput("glm_disp_note"),
      card(card_header("Coefficient Table"), tableOutput("glm_coef_tbl")),
      card(card_header("Model Summary & Diagnostics"), verbatimTextOutput("glm_summary_out"))
    )
  ),
  
  nav_panel(
    title = "7. Outliers & Anomalies",
    icon = bs_icon("exclamation-triangle-fill"),
    layout_sidebar(
      sidebar = sidebar(
        width = 290,
        selectInput(
          "out_var", "Univariate Variable:",
          choices = c("Precipitation (mm/day)" = "Precip_mm",
                      "Air Temperature (°C)"   = "Temp_C",
                      "Wind Speed (m/s)"       = "wind_ms",
                      "Solar Radiation (W/m²)" = "Solar_wm2"),
          selected = "Temp_C"
        ),
        sliderInput("out_z", "Z-Score Threshold (|z|):", min = 2.0, max = 4.5, value = 3.0, step = 0.5),
        sliderInput("out_iqr", "IQR Multiplier:", min = 1.5, max = 3.0, value = 1.5, step = 0.5),
        hr(),
        checkboxGroupInput(
          "mahal_vars", "Mahalanobis Variables (p ≥ 2):",
          choices = c("Temp_C", "wind_ms", "Solar_wm2", "Precip_mm"),
          selected = c("Temp_C", "wind_ms", "Solar_wm2")
        ),
        selectInput(
          "mahal_alpha", "Mahalanobis α (Chi-Square Cutoff):",
          choices = c("α = 0.01 (99%)" = 0.01, "α = 0.001 (99.9%)" = 0.001, "α = 0.05 (95%)" = 0.05),
          selected = 0.01
        )
      ),
      layout_columns(
        fill = FALSE,
        value_box(title = "Univariate Z-Score Outliers", value = textOutput("vb_out_z"), showcase = bs_icon("rulers"), theme = "warning"),
        value_box(title = "Multivariate (Mahalanobis) Outliers", value = textOutput("vb_out_mahal"), showcase = bs_icon("bullseye"), theme = "danger"),
        value_box(title = "GLM Influential Points (Cook's D > 4/n)", value = textOutput("vb_out_cooks"), showcase = bs_icon("shield-exclamation"), theme = "primary")
      ),
      layout_columns(
        col_widths = c(6, 6),
        card(min_height = "400px", card_header("Univariate Boxplot by Season (Colorblind-Safe Viridis)"), plotlyOutput("out_box_plot", height = "340px")),
        card(min_height = "400px", card_header("Mahalanobis Distance D² Over Time (Compound Extremes)"), plotlyOutput("mahal_plot", height = "340px"))
      ),
      layout_columns(
        col_widths = c(6, 6),
        card(min_height = "380px", card_header("GLM Cook's Distance Influence Plot (Active Tab 6 Model)"), plotlyOutput("cooks_plot", height = "320px")),
        card(card_header("Univariate Outlier Summary"), tableOutput("out_uni_tbl"))
      ),
      card(
        card_header("Top 15 Compound Climate Anomalies (Cross-Reference with Historical Events)"),
        tableOutput("mahal_top_tbl")
      )
    )
  )
)

server <- function(input, output, session) {
  
  observeEvent(input$about_btn, {
    showModal(modalDialog(
      title = "STS3409 Group Assignment 2 — Methodology & Data",
      tags$p(strong("Dataset:"), " NASA Earthdata GLDAS-2.0 daily climate records for Central Vietnam (1960–2014, n = 20,089 days)."),
      tags$p(strong("Variables:"), " Precipitation (mm/day), Air Temperature (°C), Wind Speed (m/s), Solar Radiation (W/m²)."),
      tags$p(strong("Wilks Likelihood Cutoff:"), " Profile CIs use l(θ̂) − ½ χ²₁,₁₋α; 2D joint contour regions use df = 2."),
      tags$p(strong("Anomaly Detection:"), " Univariate Z-score/IQR, multivariate Mahalanobis D² against χ²ₚ,₁₋α, and GLM Cook's Distance > 4/n."),
      easyClose = TRUE,
      footer = modalButton("Close")
    ))
  })
  
  filtered_data <- reactive({
    df <- climate_df
    if (input$era != "all") df <- df[df$Era == input$era, , drop = FALSE]
    if (input$subset_mode %in% c("Typhoon / Wet (Sep-Dec)", "Drier Season (Jan-Aug)")) {
      df <- df[df$Season == input$subset_mode, , drop = FALSE]
    } else if (input$subset_mode == "annual_max") {
      df <- df %>%
        group_by(Year) %>%
        summarise(
          Date      = max(Date),
          Season    = first(Season),
          Era       = first(Era),
          Precip_mm = max(Precip_mm, na.rm = TRUE),
          Temp_C    = max(Temp_C, na.rm = TRUE),
          wind_ms   = max(wind_ms, na.rm = TRUE),
          Solar_Wm2 = max(Solar_Wm2, na.rm = TRUE),
          .groups   = "drop"
        )
    }
    validate(need(nrow(df) >= 10, "Not enough observations for this filter combination."))
    df
  })
  
  mle_results <- reactive({
    df <- filtered_data()
    x <- df[[input$var]]
    fit <- tryCatch(
      fit_mle_2p(x, dist = input$dist, conf_level = input$conf_level),
      error = function(e) validate(need(FALSE, paste("MLE optimization failed:", e$message)))
    )
    prof1 <- profile_curve_2p(fit, param_idx = 1L, conf_level = input$conf_level)
    prof2 <- profile_curve_2p(fit, param_idx = 2L, conf_level = input$conf_level)
    list(fit = fit, prof1 = prof1, prof2 = prof2)
  })
  
  all_models_fit <- reactive({
    x <- filtered_data()[[input$var]]
    dists <- c("gamma", "weibull", "normal")
    lapply(dists, function(d) {
      tryCatch(fit_mle_2p(x, dist = d, conf_level = input$conf_level), error = function(e) NULL)
    })
  })
  
  observe({
    fit <- mle_results()$fit
    pnames <- names(fit$estimates)
    choices <- setNames(c(1, 2), c(paste0("Param 1 (", pnames[1], ")"), paste0("Param 2 (", pnames[2], ")")))
    updateRadioButtons(session, "prof_param", choices = choices, selected = input$prof_param, inline = TRUE)
  })
  
  # Tabs 1–4 outputs
  output$active_badge <- renderUI({
    tags$span(class = "badge bg-primary fs-6 px-3 py-2", paste0(names(VAR_CHOICES)[VAR_CHOICES == input$var], " · ", input$subset_mode))
  })
  output$vb_n <- renderText(format(nrow(filtered_data()), big.mark = ","))
  output$vb_mean_sd <- renderText({
    x <- filtered_data()[[input$var]]
    sprintf("%.2f ± %.2f %s", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), VAR_UNITS[input$var])
  })
  output$vb_skew_wet <- renderText({
    df <- filtered_data()
    x <- df[[input$var]]
    skew <- mean((x - mean(x))^3) / (sd(x)^3)
    wet_pct <- 100 * mean(df$Precip_mm > 0, na.rm = TRUE)
    sprintf("%.2f / %.1f%%", skew, wet_pct)
  })
  output$vb_acf1 <- renderText({
    x <- filtered_data()[[input$var]]
    sprintf("%.3f", acf(x, lag.max = 1, plot = FALSE)$acf[2])
  })
  
  output$ts_plot <- renderPlotly({
    df <- filtered_data()
    ann_df <- df %>% group_by(Year) %>% summarise(Date = as.Date(paste0(first(Year), "-07-01")), AnnMean = mean(.data[[input$var]], na.rm = TRUE), .groups = "drop")
    if (nrow(df) > 4500) df <- df[seq(1, nrow(df), by = 3), ]
    plot_ly() %>%
      add_lines(data = df, x = ~Date, y = df[[input$var]], name = "Daily / Block Series", line = list(width = 0.8, color = "rgba(11, 60, 93, 0.45)")) %>%
      add_lines(data = ann_df, x = ~Date, y = ~AnnMean, name = "Annual Mean Trend", line = list(width = 2.4, color = "#D9822B")) %>%
      layout(margin = list(t = 35, b = 45, l = 55, r = 15), legend = list(orientation = "h", y = 1.12), plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF")
  })
  
  output$season_box <- renderPlotly({
    plot_ly(climate_df, x = ~Season, y = climate_df[[input$var]], color = ~Season, colors = c("#328CC1", "#D9822B"), type = "box") %>%
      layout(margin = list(t = 25, b = 55, l = 55, r = 15), showlegend = FALSE, plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF")
  })
  
  output$monthly_profile <- renderPlotly({
    monthly_df <- climate_df %>% group_by(MonthName) %>% summarise(MeanVal = mean(.data[[input$var]], na.rm = TRUE), Q90Val = quantile(.data[[input$var]], 0.90, na.rm = TRUE), .groups = "drop")
    plot_ly(monthly_df, x = ~MonthName) %>%
      add_bars(y = ~MeanVal, name = "Monthly Mean", marker = list(color = "#0B3C5D")) %>%
      add_lines(y = ~Q90Val, name = "90th Percentile", line = list(color = "#C0392B", width = 2.5)) %>%
      layout(margin = list(t = 35, b = 45, l = 55, r = 15), legend = list(orientation = "h", y = 1.14), plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF")
  })
  
  output$acf_plot <- renderPlotly({
    x <- filtered_data()[[input$var]]
    max_lag <- min(20L, length(x) - 2L)
    acf_obj <- acf(x, lag.max = max_lag, plot = FALSE)
    lags <- as.numeric(acf_obj$lag)[-1]
    vals <- as.numeric(acf_obj$acf)[-1]
    ci_bound <- 1.96 / sqrt(length(x))
    plot_ly(x = lags, y = vals, type = "bar", name = "Sample ACF", marker = list(color = "#328CC1")) %>%
      add_segments(x = 0.5, xend = max_lag + 0.5, y = ci_bound, yend = ci_bound, line = list(dash = "dash", color = "#C0392B", width = 1.5), name = "95% White Noise Bound") %>%
      add_segments(x = 0.5, xend = max_lag + 0.5, y = -ci_bound, yend = -ci_bound, line = list(dash = "dash", color = "#C0392B", width = 1.5), showlegend = FALSE) %>%
      layout(margin = list(t = 35, b = 45, l = 55, r = 15), legend = list(orientation = "h", y = 1.14), plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF")
  })
  
  output$support_banner <- renderUI({
    fit <- mle_results()$fit
    if (fit$n_excluded > 0) {
      div(class = "alert alert-info d-flex align-items-center py-2 mb-3 shadow-sm", bs_icon("funnel-fill", class = "me-2 fs-5"),
          sprintf("Strict Support Filter: Excluded %s zero/non-positive observations because %s requires x > 0 (active sample n = %s).",
                  format(fit$n_excluded, big.mark = ","), toupper(fit$dist), format(fit$n, big.mark = ",")))
    }
  })
  output$vb_ll <- renderText(sprintf("%.2f", mle_results()$fit$loglik))
  output$vb_conv <- renderText(ifelse(mle_results()$fit$convergence == 0, "Converged (Code 0)", "Check Fit"))
  output$vb_score <- renderText(sprintf("%.2e", max(abs(mle_results()$fit$score_at_mle))))
  output$vb_aic_bic <- renderText({
    fit <- mle_results()$fit
    sprintf("%.1f / %.1f", 4 - 2 * fit$loglik, 2 * log(fit$n) - 2 * fit$loglik)
  })
  output$mle_table <- renderTable({
    res <- mle_results(); fit <- res$fit
    p_ci <- rbind(res$prof1$profile_ci, res$prof2$profile_ci)
    pct_lbl <- sprintf("%.0f%%", input$conf_level * 100)
    out <- data.frame(
      Parameter = names(fit$estimates), `MLE (θ̂)` = sprintf("%.4f", fit$estimates),
      `Std. Error` = sprintf("%.4f", fit$se), `Score ∇l(θ̂)` = sprintf("%.2e", fit$score_at_mle),
      Wald = sprintf("[%.4f, %.4f]", fit$wald_ci[, 1], fit$wald_ci[, 2]),
      Profile = sprintf("[%.4f, %.4f]", p_ci[, 1], p_ci[, 2]), check.names = FALSE
    )
    names(out)[5:6] <- c(paste0(pct_lbl, " Wald CI"), paste0(pct_lbl, " Profile CI"))
    out
  }, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")
  output$clim_notes <- renderUI({
    var_txt <- switch(
      input$var,
      Precip_mm = "Central Vietnam receives intense autumn rainfall (Sep–Dec) from Northeast Monsoon–Annamite Range orographic lift and South China Sea typhoons.",
      Temp_C    = "Near-surface air temperature is governed by tropical monsoon radiative balance.",
      wind_ms   = "Near-surface wind speed is a non-negative vector magnitude skewed upward during tropical cyclone surges.",
      Solar_Wm2 = "Downward shortwave solar radiation reflects seasonal cloud-cover shifts between typhoon and drier regimes."
    )
    tagList(
      div(class = "rationale-card", strong("1. Climatological Justification: "), var_txt),
      div(class = "rationale-card", strong("2. Mitigating Serial Correlation: "), "Conditioning on season or annual maxima restores approximate i.i.d. validity.")
    )
  })
  output$model_comp_table <- renderTable({
    fits <- Filter(Negate(is.null), all_models_fit())
    rows <- lapply(fits, function(f) {
      ks <- suppressWarnings(
        if (f$dist == "gamma") ks.test(f$data_used, "pgamma", f$estimates[1], f$estimates[2])$statistic
        else if (f$dist == "weibull") ks.test(f$data_used, "pweibull", f$estimates[1], f$estimates[2])$statistic
        else ks.test(f$data_used, "pnorm", f$estimates[1], f$estimates[2])$statistic
      )
      data.frame(Distribution = toupper(f$dist), `n Used` = format(f$n, big.mark = ","),
                 `Log-Likelihood` = sprintf("%.2f", f$loglik), AIC = 4 - 2 * f$loglik,
                 BIC = 2 * log(f$n) - 2 * f$loglik, `KS Stat (D)` = sprintf("%.4f", as.numeric(ks)), check.names = FALSE)
    })
    df_comp <- do.call(rbind, rows)
    df_comp <- df_comp[order(df_comp$AIC), ]
    df_comp$Rank <- paste0("#", seq_len(nrow(df_comp)))
    df_comp$AIC <- sprintf("%.2f", df_comp$AIC); df_comp$BIC <- sprintf("%.2f", df_comp$BIC)
    df_comp[, c("Rank", "Distribution", "n Used", "Log-Likelihood", "AIC", "BIC", "KS Stat (D)")]
  }, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")
  
  output$ll_surface_plot <- renderPlotly({
    fit <- mle_results()$fit; surf <- loglik_surface_2p(fit, n_grid = 32L)
    cutoff_2d <- fit$loglik - 0.5 * qchisq(input$conf_level, df = 2)
    if (input$surf_type == "contour") {
      plot_ly(x = surf$p1, y = surf$p2, z = t(surf$z), type = "contour", colorscale = "Viridis", contours = list(showlabels = TRUE)) %>%
        add_contour(x = surf$p1, y = surf$p2, z = t(surf$z), contours = list(start = cutoff_2d, end = cutoff_2d, size = 1, coloring = "none"),
                    line = list(color = "#C0392B", width = 3, dash = "dash"), showscale = FALSE, name = "Wilks Joint Region") %>%
        add_markers(x = surf$mle[1], y = surf$mle[2], name = "MLE Peak (θ̂)", marker = list(color = "#C0392B", size = 11, symbol = "x"))
    } else {
      plot_ly(x = surf$p1, y = surf$p2, z = t(surf$z), type = "surface", colorscale = "Viridis") %>%
        add_markers(x = surf$mle[1], y = surf$mle[2], z = fit$loglik, name = "MLE Peak", marker = list(color = "#C0392B", size = 6))
    }
  })
  
  output$prof_plot <- renderPlotly({
    res <- mle_results(); prof <- if (as.integer(input$prof_param) == 1L) res$prof1 else res$prof2
    offset <- max((max(prof$prof_ll) - min(prof$prof_ll)) * 0.04, 0.15)
    plot_ly(x = prof$grid, y = prof$prof_ll, type = "scatter", mode = "lines", line = list(color = "#0B3C5D", width = 2.6), name = "Profile Log-Lik") %>%
      add_markers(x = prof$mle, y = res$fit$loglik, name = "MLE (θ̂)", marker = list(color = "#0B3C5D", size = 9)) %>%
      add_segments(x = min(prof$grid), xend = max(prof$grid), y = prof$cutoff, yend = prof$cutoff, line = list(dash = "dash", color = "#C0392B", width = 1.5), name = "Wilks Cutoff") %>%
      add_segments(x = prof$profile_ci[1], xend = prof$profile_ci[2], y = prof$cutoff, yend = prof$cutoff, line = list(color = "#1D8348", width = 5), name = "Profile CI") %>%
      add_segments(x = prof$wald_ci[1], xend = prof$wald_ci[2], y = prof$cutoff - offset, yend = prof$cutoff - offset, line = list(color = "#D9822B", width = 5), name = "Wald CI")
  })
  
  output$fisher_table <- renderTable(as.data.frame(round(mle_results()$fit$obs_fisher, 4)), rownames = TRUE, bordered = TRUE, width = "100%")
  output$vcov_table   <- renderTable(as.data.frame(round(mle_results()$fit$vcov, 6)), rownames = TRUE, bordered = TRUE, width = "100%")
  
  output$pdf_overlay_plot <- renderPlotly({
    fit <- mle_results()$fit; x <- fit$data_used; est <- fit$estimates
    grid <- seq(min(x), max(x), length.out = 250)
    dens <- if (fit$dist == "gamma") dgamma(grid, est[1], est[2]) else if (fit$dist == "weibull") dweibull(grid, est[1], est[2]) else dnorm(grid, est[1], est[2])
    plot_ly() %>%
      add_histogram(x = x, histnorm = "probability density", marker = list(color = "#9FB3C8")) %>%
      add_lines(x = grid, y = dens, line = list(color = "#C0392B", width = 2.8)) %>%
      layout(
        xaxis = list(title = paste0(input$var, " (", VAR_UNITS[input$var], ")")),
        yaxis = list(title = "Density"),
        showlegend = FALSE
      )
  })
  output$cdf_plot <- renderPlotly({
    fit <- mle_results()$fit; x_s <- sort(fit$data_used)
    if (length(x_s) > 2000) x_s <- x_s[round(seq(1, length(x_s), length.out = 2000))]
    emp_cdf <- ecdf(fit$data_used)(x_s); est <- fit$estimates
    theo_cdf <- if (fit$dist == "gamma") pgamma(x_s, est[1], est[2]) else if (fit$dist == "weibull") pweibull(x_s, est[1], est[2]) else pnorm(x_s, est[1], est[2])
    plot_ly(x = x_s) %>%
      add_lines(y = emp_cdf, name = "Empirical") %>%
      add_lines(y = theo_cdf, name = "Theoretical", line = list(dash = "dash")) %>%
      layout(
        xaxis = list(title = paste0(input$var, " (", VAR_UNITS[input$var], ")")),
        yaxis = list(title = "Cumulative Probability F(x)")
      )
  })
  output$qq_plot <- renderPlotly({
    qq <- qq_points_2p(mle_results()$fit)
    if (nrow(qq) > 2000) qq <- qq[round(seq(1, nrow(qq), length.out = 2000)), ]
    rng <- range(c(qq$theoretical, qq$empirical))
    plot_ly(qq, x = ~theoretical, y = ~empirical, type = "scatter", mode = "markers") %>%
      add_segments(x = rng[1], xend = rng[2], y = rng[1], yend = rng[2], line = list(color = "#C0392B", dash = "dash")) %>%
      layout(
        xaxis = list(title = "Theoretical Quantiles"),
        yaxis = list(title = "Empirical Quantiles")
      )
  })
  output$pit_plot <- renderPlotly({
    fit <- mle_results()$fit; x <- fit$data_used; est <- fit$estimates
    u <- if (fit$dist == "gamma") pgamma(x, est[1], est[2]) else if (fit$dist == "weibull") pweibull(x, est[1], est[2]) else pnorm(x, est[1], est[2])
    plot_ly(x = u, type = "histogram", histnorm = "probability density", nbinsx = 20) %>%
      add_segments(x = 0, xend = 1, y = 1, yend = 1, line = list(color = "#C0392B", dash = "dash")) %>%
      layout(
        xaxis = list(title = "U = F̂(X)"),
        yaxis = list(title = "Density")
      )
  })
  
  # Tab 5: Group Inference (GA2)
  inf_obj <- eventReactive(input$run_inf_btn, {
    validate(need(exists("run_group_inference", mode = "function"), "R/inference_core.R not loaded."))
    run_group_inference(
      data = ga2_df,
      value_col = input$inf_response,
      group_col = input$inf_group,
      alpha = 1 - input$conf_level,
      method = input$inf_method
    )
  }, ignoreNULL = FALSE)
  
  output$inf_summary_tbl <- renderTable(inf_obj()$summary, striped = TRUE, bordered = TRUE, width = "100%")
  output$inf_test_out    <- renderPrint(inf_obj()$model)
  output$inf_posthoc_out <- renderPrint(inf_obj()$posthoc)
  output$inf_2way_out    <- renderPrint({
    validate(need(exists("run_two_way_anova", mode = "function"), "run_two_way_anova() not found."))
    run_two_way_anova(ga2_df, "Temp_C", "season_group", "decade")
  })
  
  # Tab 6: GLMs (GA2)
  ga2_annual_counts <- reactive({
    cnt <- stats::aggregate(extreme_rain_day ~ Year + season_group, data = ga2_df, FUN = sum)
    wnd <- stats::aggregate(wind_ms ~ Year + season_group, data = ga2_df, FUN = mean, na.rm = TRUE)
    m <- merge(cnt, wnd, by = c("Year", "season_group"))
    names(m)[names(m) == "extreme_rain_day"] <- "extreme_days"
    m
  })
  
  glm_obj <- eventReactive(input$run_glm_btn, {
    validate(need(exists("fit_climate_glm", mode = "function"), "R/glm_core.R not loaded."))
    fam <- input$glm_preset
    if (fam == "gaussian") {
      fit_climate_glm(ga2_df, Temp_C ~ Year + season_group + wind_ms + Solar_wm2, "gaussian")
    } else if (fam == "Gamma") {
      fit_climate_glm(subset(ga2_df, is_wet_day == 1L & is.finite(precip_pos) & precip_pos > 0), precip_pos ~ Year + season_group + Temp_C, "Gamma")
    } else {
      fit_climate_glm(ga2_annual_counts(), extreme_days ~ Year + season_group + wind_ms, fam)
    }
  }, ignoreNULL = FALSE)
  
  output$vb_glm_disp     <- renderText(sprintf("%.3f", glm_obj()$pearson_dispersion_ratio))
  output$vb_glm_aic      <- renderText({
    a <- glm_obj()$aic
    if (is.na(a)) "N/A (Quasi)" else sprintf("%.1f", a)
  })
  output$glm_disp_note <- renderUI({
    ratio <- glm_obj()$pearson_dispersion_ratio
    if (is.na(ratio) || !is.finite(ratio)) return(NULL)
    if (ratio > 1.5 && input$glm_preset == "poisson") {
      div(class = "alert alert-warning py-2 mb-3",
          bs_icon("exclamation-circle-fill", class = "me-2"),
          sprintf("Overdispersion detected (ratio = %.2f > 1.5). Switch preset to Quasi-Poisson or Negative Binomial for reliable standard errors.", ratio))
    } else if (ratio > 1.5) {
      div(class = "alert alert-info py-2 mb-3",
          bs_icon("info-circle-fill", class = "me-2"),
          sprintf("Dispersion ratio is %.2f; current family accounts for extra-Poisson/non-unit variance.", ratio))
    } else {
      div(class = "alert alert-success py-2 mb-3",
          bs_icon("check-circle-fill", class = "me-2"),
          sprintf("Dispersion looks well-calibrated (ratio = %.2f).", ratio))
    }
  })
  output$glm_coef_tbl    <- renderTable(glm_obj()$coefficients, striped = TRUE, bordered = TRUE, width = "100%")
  output$glm_summary_out <- renderPrint(summary(glm_obj()$model))
  
  # Tab 7: Outlier & Anomaly Detection (GA2) — Native Plotly
  uni_out <- reactive({
    validate(need(exists("detect_univariate_outliers", mode = "function"), "R/outlier_core.R not loaded."))
    detect_univariate_outliers(ga2_df, input$out_var, z_thresh = input$out_z, iqr_mult = input$out_iqr)
  })
  
  mahal_out <- reactive({
    validate(
      need(exists("detect_mahalanobis_outliers", mode = "function"), "R/outlier_core.R not loaded."),
      need(length(input$mahal_vars) >= 2, "Select at least 2 variables for Mahalanobis distance.")
    )
    detect_mahalanobis_outliers(ga2_df, cols = input$mahal_vars, alpha = as.numeric(input$mahal_alpha))
  })
  
  cooks_out <- reactive({
    validate(need(exists("compute_cooks_diagnostics", mode = "function"), "R/outlier_core.R not loaded."))
    compute_cooks_diagnostics(glm_obj())
  })
  
  output$vb_out_z     <- renderText(format(uni_out()$summary$Outlier_Count[1], big.mark = ","))
  output$vb_out_mahal <- renderText(sprintf("%s (%.2f%%)", format(mahal_out()$n_outliers, big.mark = ","), mahal_out()$pct_outliers))
  output$vb_out_cooks <- renderText(format(cooks_out()$n_influential, big.mark = ","))
  
  output$out_uni_tbl  <- renderTable(uni_out()$summary, striped = TRUE, bordered = TRUE, width = "100%")
  
  output$out_box_plot <- renderPlotly({
    df_p <- uni_out()$data
    plot_ly(
      df_p,
      x = ~season_group,
      y = ~value,
      color = ~season_group,
      colors = c("#21918C", "#440154"),
      type = "box",
      boxpoints = "outliers",
      marker = list(color = "#D55E00", opacity = 0.6, size = 4)
    ) %>%
      layout(
        xaxis = list(title = "Season"),
        yaxis = list(title = input$out_var),
        showlegend = FALSE,
        plot_bgcolor = "#FFFFFF",
        paper_bgcolor = "#FFFFFF"
      )
  })
  
  output$mahal_plot <- renderPlotly({
    res <- mahal_out()
    df_m <- res$data
    df_norm <- df_m[!df_m$is_mahal_outlier, , drop = FALSE]
    if (nrow(df_norm) > 2500) {
      df_norm <- df_norm[round(seq(1, nrow(df_norm), length.out = 2500)), , drop = FALSE]
    }
    df_anom <- df_m[df_m$is_mahal_outlier, , drop = FALSE]
    
    plot_ly() %>%
      add_markers(
        data = df_norm,
        x = ~Date, y = ~mahal_d2,
        name = "Normal",
        marker = list(color = "#3B528B", opacity = 0.55, size = 4),
        text = ~paste("Date:", Date, "<br>D²:", round(mahal_d2, 2)),
        hoverinfo = "text"
      ) %>%
      add_markers(
        data = df_anom,
        x = ~Date, y = ~mahal_d2,
        name = "Anomaly",
        marker = list(color = "#FDE725", line = list(color = "#C0392B", width = 1), opacity = 0.9, size = 6),
        text = ~paste("Date:", Date, "<br>D²:", round(mahal_d2, 2)),
        hoverinfo = "text"
      ) %>%
      add_segments(
        x = min(df_m$Date, na.rm = TRUE), xend = max(df_m$Date, na.rm = TRUE),
        y = res$cutoff, yend = res$cutoff,
        name = sprintf("Cutoff (%.2f)", res$cutoff),
        line = list(color = "#C0392B", dash = "dash", width = 1.8)
      ) %>%
      layout(
        xaxis = list(title = "Date"),
        yaxis = list(title = "Mahalanobis D²"),
        legend = list(orientation = "h", y = 1.12),
        plot_bgcolor = "#FFFFFF",
        paper_bgcolor = "#FFFFFF"
      )
  })
  
  output$cooks_plot <- renderPlotly({
    res <- cooks_out()
    df_c <- res$data
    if (nrow(df_c) > 3000) {
      top_idx <- order(-df_c$cooks_d)[1:min(500, nrow(df_c))]
      keep_idx <- sort(unique(c(top_idx, round(seq(1, nrow(df_c), length.out = 1500)))))
      df_c <- df_c[keep_idx, , drop = FALSE]
    }
    df_norm <- df_c[!df_c$is_influential, , drop = FALSE]
    df_infl <- df_c[df_c$is_influential, , drop = FALSE]
    
    plot_ly() %>%
      add_markers(
        data = df_norm,
        x = ~obs_index, y = ~cooks_d,
        name = "Normal",
        marker = list(color = "#21918C", opacity = 0.6, size = 4)
      ) %>%
      add_markers(
        data = df_infl,
        x = ~obs_index, y = ~cooks_d,
        name = "Influential",
        marker = list(color = "#D55E00", opacity = 0.9, size = 6)
      ) %>%
      add_segments(
        x = min(df_c$obs_index, na.rm = TRUE), xend = max(df_c$obs_index, na.rm = TRUE),
        y = res$threshold, yend = res$threshold,
        name = sprintf("Threshold (4/n = %.4f)", res$threshold),
        line = list(color = "#C0392B", dash = "dash", width = 1.8)
      ) %>%
      layout(
        xaxis = list(title = "Observation Index"),
        yaxis = list(title = "Cook's Distance"),
        legend = list(orientation = "h", y = 1.12),
        plot_bgcolor = "#FFFFFF",
        paper_bgcolor = "#FFFFFF"
      )
  })
  
  output$mahal_top_tbl <- renderTable({
    tbl <- mahal_out()$top_events
    if ("Date" %in% names(tbl)) tbl$Date <- as.character(tbl$Date)
    tbl
  }, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")
}

shinyApp(ui, server)