# R/prep_ga2_data.R
# Assignment 2 data preparation on top of Assignment 1 cleaned Central Vietnam data.

prep_ga2_climate_data <- function(
    clean_path = "data/central_vietnam_clean.csv",
    out_path = "data/central_vietnam_ga2.csv",
    extreme_quantile = 0.95
) {
  if (!file.exists(clean_path)) {
    stop("Cleaned climate file not found at: ", clean_path)
  }
  
  df <- utils::read.csv(clean_path, stringsAsFactors = FALSE, check.names = FALSE)
  df$Date <- as.Date(df$Date)
  if (any(is.na(df$Date))) {
    stop("Date parsing failed in prep_ga2_climate_data().")
  }
  
  df <- df[order(df$Date), , drop = FALSE]
  rownames(df) <- NULL
  
  df$Year <- as.integer(df$Year)
  df$Month <- as.integer(df$Month)
  
  # Standardize column casing to match repo conventions
  if (!"wind_ms" %in% names(df) && "Wind_ms" %in% names(df)) {
    names(df)[names(df) == "Wind_ms"] <- "wind_ms"
  }
  if (!"Solar_wm2" %in% names(df) && "Solar_Wm2" %in% names(df)) {
    names(df)[names(df) == "Solar_Wm2"] <- "Solar_wm2"
  }
  
  required_num <- c("Precip_mm", "Temp_C", "wind_ms", "Solar_wm2")
  missing_num <- setdiff(required_num, names(df))
  if (length(missing_num) > 0) {
    stop("Missing required numeric columns in CSV: ", paste(missing_num, collapse = ", "))
  }
  
  for (col in required_num) {
    df[[col]] <- suppressWarnings(as.numeric(df[[col]]))
  }
  
  season_levels <- c("Drier Season (Jan-Aug)", "Typhoon / Wet Season (Sep-Dec)")
  if ("Season" %in% names(df) && any(!is.na(df$Season) & nzchar(as.character(df$Season)))) {
    df$season_group <- factor(as.character(df$Season))
  } else {
    df$season_group <- factor(
      ifelse(df$Month %in% 9:12, "Typhoon / Wet Season (Sep-Dec)", "Drier Season (Jan-Aug)"),
      levels = season_levels
    )
  }
  
  df$decade <- factor(paste0((df$Year %/% 10L) * 10L, "s"))
  
  if ("Era" %in% names(df)) {
    df$Era <- factor(df$Era)
  }
  
  if (!"is_wet_day" %in% names(df)) {
    df$is_wet_day <- as.integer(df$Precip_mm > 0)
  }
  df$precip_pos <- ifelse(df$Precip_mm > 0, df$Precip_mm, NA_real_)
  
  wet_vals <- df$Precip_mm[df$Precip_mm > 0 & is.finite(df$Precip_mm)]
  if (length(wet_vals) == 0) {
    stop("No positive precipitation values found to compute extreme threshold.")
  }
  thresh <- stats::quantile(wet_vals, probs = extreme_quantile, na.rm = TRUE)
  df$extreme_rain_day <- as.integer(is.finite(df$Precip_mm) & df$Precip_mm >= thresh)
  
  safe_z <- function(v) {
    v <- as.numeric(v)
    s <- stats::sd(v, na.rm = TRUE)
    if (is.na(s) || s == 0) rep(NA_real_, length(v)) else as.numeric((v - mean(v, na.rm = TRUE)) / s)
  }
  
  df$temp_z  <- safe_z(df$Temp_C)
  df$wind_z  <- safe_z(df$wind_ms)
  df$solar_z <- safe_z(df$Solar_wm2)
  
  if (!is.null(out_path) && nzchar(out_path)) {
    out_dir <- dirname(out_path)
    if (!dir.exists(out_dir) && out_dir != ".") {
      dir.create(out_dir, recursive = TRUE)
    }
    utils::write.csv(df, out_path, row.names = FALSE)
  }
  
  attr(df, "ga2_prep_summary") <- list(
    n_rows = nrow(df),
    date_range = range(df$Date),
    season_levels = levels(df$season_group),
    decade_levels = levels(df$decade),
    extreme_quantile = extreme_quantile,
    extreme_threshold_mm = unname(thresh),
    extreme_days = sum(df$extreme_rain_day == 1L, na.rm = TRUE)
  )
  
  df
}