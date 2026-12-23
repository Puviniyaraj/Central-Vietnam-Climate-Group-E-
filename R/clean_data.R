# R/clean_data.R
# Member 1 Deliverable: Reproducible data cleaning and validation for climate data.

clean_climate_data <- function(
    raw_path = "data/central_vietnam_clean.csv",
    out_path = "data/central_vietnam_clean.csv"
) {
  if (!file.exists(raw_path)) {
    stop("Raw climate file not found at: ", raw_path)
  }
  
  df <- utils::read.csv(raw_path, stringsAsFactors = FALSE)
  
  # Standardize column naming if Wind_ms appears instead of wind_ms
  if (!"wind_ms" %in% names(df) && "Wind_ms" %in% names(df)) {
    names(df)[names(df) == "Wind_ms"] <- "wind_ms"
  }
  
  required_cols <- c(
    "Date", "Year", "Month", "Season", "Era",
    "Precip_mm", "Temp_C", "wind_ms", "Solar_Wm2"
  )
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  # Parse dates, sort chronologically, and enforce types
  df$Date <- as.Date(df$Date)
  if (any(is.na(df$Date))) {
    stop("Date parsing failed; NA values found in Date.")
  }
  df <- df[order(df$Date), , drop = FALSE]
  rownames(df) <- NULL
  
  df$Year <- as.integer(df$Year)
  df$Month <- as.integer(df$Month)
  df$Season <- factor(df$Season)
  df$Era <- factor(df$Era)
  
  num_cols <- c("Precip_mm", "Temp_C", "wind_ms", "Solar_Wm2")
  for (col in num_cols) {
    df[[col]] <- as.numeric(df[[col]])
  }
  
  # Remove rows with missing or non-finite values so optim() never encounters NA/NaN
  non_finite_mat <- vapply(df[, num_cols], function(v) !is.finite(v), 
                           logical(nrow(df)))
  keep_rows <- stats::complete.cases(df[, num_cols]) & 
    (rowSums(non_finite_mat) == 0L)
  df <- df[keep_rows, , drop = FALSE]
  rownames(df) <- NULL
  
  if (nrow(df) == 0L) {
    stop("No valid observations remaining after cleaning.")
  }
  
  if (any(df$Precip_mm < 0)) {
    stop("Invalid negative values found in Precip_mm.")
  }
  
  # Track wet vs. dry days for zero-inflation awareness in precipitation
  df$is_wet_day <- as.integer(df$Precip_mm > 0)
  
  if (!is.null(out_path) && nzchar(out_path)) {
    out_dir <- dirname(out_path)
    if (!dir.exists(out_dir) && out_dir != ".") {
      dir.create(out_dir, recursive = TRUE)
    }
    utils::write.csv(df, out_path, row.names = FALSE)
  }
  
  attr(df, "validation_summary") <- list(
    n_rows = nrow(df),
    n_cols = ncol(df),
    date_range = range(df$Date),
    wet_days = sum(df$is_wet_day == 1L),
    dry_days = sum(df$is_wet_day == 0L)
  )
  
  df
}