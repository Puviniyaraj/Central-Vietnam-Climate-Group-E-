# ASEAN Climate MLE Studio — Central Vietnam (1960–2014)

**STS3409 Computational Statistics — Group E**
  
  An interactive 7-tab R Shiny dashboard built with `bslib` (Zephyr theme) and native `plotly` to analyze 55 years of daily NASA Earthdata GLDAS-2.0 climate records for Central Vietnam (`n = 20,089` days).

## Live Dashboard
- **Shiny App:** https://puviniya06.shinyapps.io/Central_Vietnam_Climate_Group_E/
  
  ## Key Features
  1. **Data Explorer** — Time series with annual mean trends, seasonal boxplots, monthly climatology (mean & 90th percentile), and ACF checks for temporal dependence.
2. **MLE Engine** — Two-parameter MLE fitting (Gamma, Weibull, Normal) with analytical score verification, Wald vs. Profile Likelihood confidence intervals, and AIC/BIC/KS model benchmarking.
3. **Likelihood Surfaces** — Interactive 2D contour (with Wilks joint confidence region) and 3D joint log-likelihood surfaces, plus profile log-likelihood curves.
4. **Inference & Diagnostics** — Observed Fisher information and asymptotic covariance matrices, alongside PDF overlay, CDF overlay, Q-Q plot, and PIT residual uniformity checks (with unit-labeled axes).
5. **Group Inference** — Parametric (t-test / ANOVA) and non-parametric (Wilcoxon / Kruskal–Wallis) group comparisons, post-hoc pairwise tests (for 3+ groups such as `decade`), and two-way ANOVA.
6. **GLMs (GA2)** — Preset Generalized Linear Models across Gaussian, Gamma (log-link), Poisson, Quasi-Poisson, and Negative Binomial families with automated dispersion interpretation.
7. **Outliers & Anomalies** — Univariate Z-score/IQR outlier detection, multivariate Mahalanobis $D^2$ compound anomaly detection over time, and Cook's distance influence diagnostics.

## Repository Structure
```text
├── app.R                           # Main 7-tab Shiny dashboard
├── R/
│   ├── mle_core.R                  # Core MLE estimation, surfaces, and diagnostics
│   ├── prep_ga2_data.R             # GA2 feature engineering helper
│   ├── inference_core.R            # Parametric / non-parametric group tests
│   ├── glm_core.R                  # GLM fitting and dispersion diagnostics
│   ├── outlier_core.R              # Z-score, IQR, Mahalanobis D², and Cook's D
│   └── clean_data.R                # Reproducible data cleaning script
├── data/
  │   └── central_vietnam_clean.csv   # Cleaned daily climate dataset (1960–2014)
├── .gitignore
└── README.md