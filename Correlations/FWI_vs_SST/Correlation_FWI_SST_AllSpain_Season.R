# ==============================================================================
# Fire-season FWI vs regional SST (ERSSTv6 and NOAA OISST): several seasons and
# statistics
# ==============================================================================
#
# WHAT THIS SCRIPT DOES
#   1. Reads the Spain-wide DAILY FWI series (CSV).
#   2. Reads the regional SST CSV files and converts them to monthly series
#      (NOAA OISST is daily -> monthly means; ERSSTv6 is already monthly), then
#      computes standardized anomalies and removes the linear trend ONCE.
#   3. Runs the same analysis for every combination of
#         season (e.g. June-Sep, July-Aug)  x  statistic (mean, max, p90)
#      For each combination it:
#        - summarises the daily FWI of the season into one value per year
#        - builds predictors from the months BEFORE the season starts
#          (single months and multi-month windows)
#        - correlates predictors with the seasonal FWI across years
#        - saves tables and heatmaps
#   4. Saves one combined table with all results.
#
# LAG CONVENTION
#   Lags are counted from the START of each season (day 1 of its first month).
#   lag 1 = the month before the season starts, ..., lag 6 = six months before.
#   Lag 0 is not used (it would be inside the season, so not a predictor).
#     June-Sep season : lag 1 = May,  ..., lag 6 = December (previous year)
#     July-Aug season : lag 1 = June, ..., lag 6 = January
#
# NOTE ON "max" AND "p90"
#   They are computed on the Spain-wide DAILY MEAN FWI (one number per day), not
#   on individual grid cells. So "max" = the day with the highest Spain-wide
#   mean FWI of the season.
#
# SAMPLE SIZE WARNING
#   One value per year -> n is about 40-65 for ERSSTv6 and the Mediterranean
#   OISST, and only ~25 for the North Atlantic OISST (starts in 2000). Only
#   |r| > ~0.3 (ERSST) or |r| > ~0.4 (short series) can be significant, and
#   running many configurations multiplies the chances of false positives.
#   Do not pick the configuration with the best-looking result without
#   accounting for this.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0) Libraries, paths and parameters
# ------------------------------------------------------------------------------
library(dplyr)      # data manipulation
library(tidyr)      # reshaping (pivot_longer, crossing, expand_grid)
library(tibble)     # tibbles
library(lubridate)  # dates
library(readr)      # fast CSV reading / writing
library(purrr)      # map_dfr / pmap
library(ggplot2)    # plots

# Input / output paths (edit)
path_fwi <- # Path to fwi_daily_spain_mean_months_6-7-8-9.csv
path_SST <- # folder with the 4 SST CSVs
out_dir  <- file.path("~/Escritorio/UCM_Madrid", "Correlations", "Correlations_Seasonal_SST")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# SST files: label used in the index name + file name
sst_files <- tribble(
  ~label,       ~file,
  "ERSST-MED",  "ERSSTv6_Mediterranean_1960-01_to_2026-10.csv",
  "ERSST-NATL", "ERSSTv6_NorthAtlantic_1960-01_to_2026-10.csv",
  "OISST-MED",  "NOAA_OISST_Mediterranean_1981-09-01_to_2025-12-31.csv",
  "OISST-NATL", "NOAA_OISST_North_Atlantic_2000-01-01_to_2025-12-31.csv"
)

# Which columns of the SST CSVs are used: "anomaly" ("Anomalía SST <region>")
# or "sst" ("SST <region>"). After standardizing by calendar month both give
# the same result.
sst_variable <- "anomaly"

# --- Daily Spain-wide FWI ------------------------------------------------------
fwi_daily <- read_csv(path_fwi, show_col_types = FALSE) %>%
  mutate(date = as.Date(date))

# --- Configurations to run -----------------------------------------------------
season_options <- list(6:9, 7:8)               # June-Sep and July-Aug
stat_options   <- c("mean", "max", "p90")      # daily FWI -> one value per season

# --- Analysis parameters ---------------------------------------------------------
min_coverage        <- 0.9   # minimum fraction of season days with FWI data per year
min_daily_coverage  <- 0.8   # daily SST only: minimum fraction of days with data
                             # needed to compute a monthly mean
analysis_start_year <- 1961
analysis_end_year   <- 2025
analysis_start_date <- as.Date("1961-01-01")
analysis_end_date   <- as.Date("2025-12-31")
max_lag        <- 6          # maximum lag in months before the season starts
detrend        <- TRUE       # remove the linear trend from all series
min_pairs      <- 20         # minimum number of years to compute a correlation
cor_method     <- "spearman" # "pearson" or "spearman"

# Pre-season windows for the multi-month predictors, defined by lags
# (months before the season starts). Their labels (e.g. "Dec-Feb") are built
# automatically for each season.
predictor_windows <- list(c(6, 5, 4),   # lags 6-4 (June-Sep season: Dec-Feb)
                          c(3, 2, 1),   # lags 3-1 (June-Sep season: Mar-May)
                          c(2, 1),      # lags 2-1 (June-Sep season: Apr-May)
                          6:1)          # lags 6-1 (June-Sep season: Dec-May)

# ------------------------------------------------------------------------------
# 2) SST series -> one long data frame with columns: date, index, value
# ------------------------------------------------------------------------------

# Column-name pattern of the SST variable to use
sst_col_pattern <- if (sst_variable == "anomaly") "^Anomal.*SST " else "^SST "

# Dates in the SST CSVs are dd/mm/YYYY; ISO dates (YYYY-mm-dd) also accepted.
parse_sst_date <- function(x) {
  x   <- as.character(x)
  iso <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", x)
  out <- as.Date(rep(NA_character_, length(x)))
  out[iso]  <- as.Date(substr(x[iso], 1, 10))
  out[!iso] <- as.Date(x[!iso], format = "%d/%m/%Y")
  out
}

# Read one SST CSV (daily or monthly) and return MONTHLY values in long
# format: date (day 1 of the month), index, value.
read_sst_source <- function(label, file_name) {
  raw <- read_csv(file.path(path_SST, file_name), show_col_types = FALSE)
  names(raw)[1] <- "date"
  raw$date <- parse_sst_date(raw$date)
  if (anyNA(raw$date)) {
    message(file_name, ": ", sum(is.na(raw$date)), " rows with unreadable date removed")
    raw <- filter(raw, !is.na(date))
  }
  
  value_cols <- grep(sst_col_pattern, names(raw), value = TRUE)
  if (length(value_cols) == 0) stop("No SST columns found in ", file_name)
  
  # Daily file? (more than one row in some month)
  is_daily <- anyDuplicated(format(raw$date, "%Y-%m")) > 0
  message(file_name, ": ", if (is_daily) "daily data -> monthly means" else "monthly data")
  
  raw %>%
    select(date, all_of(value_cols)) %>%
    pivot_longer(-date, names_to = "region", values_to = "value") %>%
    mutate(index = paste(label, sub(sst_col_pattern, "", region)),
           date  = floor_date(date, "month")) %>%
    group_by(index, date) %>%
    summarise(n_obs = sum(is.finite(value)),
              value = if (n_obs == 0) NA_real_ else mean(value, na.rm = TRUE),
              .groups = "drop") %>%
    # Daily data: a month needs enough valid days; otherwise it is set to NA
    mutate(value = if (is_daily) {
      ifelse(n_obs < min_daily_coverage * days_in_month(date), NA_real_, value)
    } else value) %>%
    select(date, index, value)
}

indices_raw <- map2_dfr(sst_files$label, sst_files$file, read_sst_source) %>%
  mutate(value = ifelse(is.finite(value) & value > -900, value, NA_real_)) %>%
  # Restrict all predictors to the common reference period BEFORE
  # standardizing by calendar month and estimating their linear trends.
  filter(date >= analysis_start_date, date <= analysis_end_date)

index_order <- unique(indices_raw$index)   # order used in the plots

# Sanity check: valid period of each SST series
print(indices_raw %>%
        group_by(index) %>%
        summarise(first_month = min(date[!is.na(value)]),
                  last_month  = max(date[!is.na(value)]),
                  n_valid     = sum(!is.na(value)),
                  .groups = "drop"), n = Inf)

# ------------------------------------------------------------------------------
# 3) SST anomalies: standardized by calendar month (+ optional detrending)
# ------------------------------------------------------------------------------
# Linear detrending: fit x ~ time and keep the residuals.
# Series with fewer than 10 valid values are returned unchanged.
remove_trend <- function(x, time_numeric) {
  valid <- !is.na(x)
  if (sum(valid) < 10) return(x)
  x[valid] <- resid(lm(x[valid] ~ time_numeric[valid]))
  x
}

# Standardized anomaly by calendar month: for each month (all Januaries, all
# Februaries, ...) subtract that month's mean and divide by its standard
# deviation. This removes the seasonal cycle of the series.
remove_seasonality <- function(df, col) {
  df %>%
    mutate(cal_month = month(date)) %>%
    group_by(cal_month) %>%
    mutate("{col}" := (.data[[col]] - mean(.data[[col]], na.rm = TRUE)) /
             sd(.data[[col]], na.rm = TRUE)) %>%
    ungroup() %>%
    select(-cal_month)
}

indices_anom <- indices_raw %>%
  group_by(index) %>%
  group_split() %>%
  map_dfr(function(d) {
    d <- remove_seasonality(d, "value")
    if (detrend) d$value <- remove_trend(d$value, as.numeric(d$date))
    d
  })

# ------------------------------------------------------------------------------
# 4) Helper functions used by every configuration
# ------------------------------------------------------------------------------

# Season label from its months, e.g. 6:9 -> "JJAS", 7:8 -> "JA"
make_season_label <- function(months) {
  paste0(substr(month.abb[months], 1, 1), collapse = "")
}

# Summarise the daily FWI of one season into one number
summarise_season <- function(x, stat) {
  switch(stat,
         mean = mean(x, na.rm = TRUE),
         p90  = unname(quantile(x, 0.9, na.rm = TRUE)),
         max  = max(x, na.rm = TRUE),
         stop("stat must be 'mean', 'p90' or 'max'"))
}

# Correlation between two vectors using only complete pairs.
# Returns r (correlation), p (p-value) and n (number of years used).
correlate_pairs <- function(x, y) {
  complete <- complete.cases(x, y)
  n <- sum(complete)
  if (n < min_pairs) return(tibble(r = NA_real_, p = NA_real_, n = n))
  test <- suppressWarnings(
    cor.test(x[complete], y[complete], method = cor_method, exact = FALSE)
  )
  tibble(r = unname(test$estimate), p = test$p.value, n = n)
}

# Multiple-testing correction (Benjamini-Hochberg) and significance labels.
# NOTE: the correction is applied within one configuration only.
add_significance <- function(df) {
  df %>%
    mutate(p_fdr = p.adjust(p, "BH"),
           signif_label = case_when(p_fdr < 0.05 ~ "**",   # significant after correction
                                    p     < 0.05 ~ "*",    # significant before correction
                                    TRUE          ~ ""))
}

# Number of days in each calendar month (non-leap year)
days_per_month <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)

# ------------------------------------------------------------------------------
# 5) Analysis for ONE configuration (season months + statistic)
# ------------------------------------------------------------------------------
run_analysis <- function(season_months, season_stat) {
  
  season_label  <- make_season_label(season_months)
  config_label  <- paste0(season_label, "_", season_stat)
  season_start  <- min(season_months)               # first month of the season
  n_season_days <- sum(days_per_month[season_months])
  message("\n=== Configuration: ", config_label, " ===")
  
  # --- 5.1 Target: seasonal FWI, one value per year ----------------------------
  fwi_season <- fwi_daily %>%
    filter(month(date) %in% season_months) %>%
    mutate(target_year = year(date)) %>%
    filter(target_year >= analysis_start_year,
           target_year <= analysis_end_year) %>%
    group_by(target_year) %>%
    summarise(n_days = sum(!is.na(fwi)),
              fwi    = summarise_season(fwi, season_stat),
              .groups = "drop") %>%
    filter(n_days >= min_coverage * n_season_days)   # drop incomplete seasons
  
  # Restrict the target to 1961-2025, then standardize and detrend over
  # exactly this common year range.
  fwi_season_anom <- fwi_season %>%
    mutate(fwi = (fwi - mean(fwi)) / sd(fwi))
  if (detrend) {
    fwi_season_anom$fwi <- remove_trend(fwi_season_anom$fwi,
                                        fwi_season_anom$target_year)
  }
  
  # Sanity check: raw seasonal series
  plot_target <- ggplot(fwi_season, aes(target_year, fwi)) +
    geom_line() + geom_point() +
    labs(title = paste0("Spain-wide ", season_label, " FWI (", season_stat, "), raw values"),
         x = "Year", y = "FWI") +
    theme_bw()
  ggsave(file.path(out_dir, paste0("fwi_series_", config_label, ".png")),
         plot_target, width = 8, height = 4, dpi = 150)
  
  # --- 5.2 Single-month predictors ---------------------------------------------
  # Each SST value at month 'date' is shifted forward by 'lag' months; we keep
  # only the rows that land exactly on day 1 of the season's first month, so
  # lag = number of months before the season starts.
  predictors_month <- indices_anom %>%
    crossing(lag = 1:max_lag) %>%
    mutate(date_season_start = date %m+% months(lag)) %>%
    filter(month(date_season_start) == season_start) %>%
    mutate(target_year = year(date_season_start)) %>%
    select(index, lag, target_year, value)
  
  # Readable labels for the lags (e.g. June-Sep season: 1 = May, ..., 6 = Dec)
  lag_labels <- month.abb[((season_start - 1 - 1:max_lag) %% 12) + 1]
  names(lag_labels) <- 1:max_lag
  
  predictors_month <- predictors_month %>%
    mutate(predictor = factor(lag_labels[as.character(lag)], levels = lag_labels))
  
  # --- 5.3 Multi-month predictors (window means) --------------------------------
  # Label of a window from its lags, e.g. lags 6:4 -> "Dec-Feb"
  window_name <- function(lags) {
    paste0(lag_labels[as.character(max(lags))], "-",
           lag_labels[as.character(min(lags))])
  }
  
  predictors_window <- map_dfr(predictor_windows, function(window_lags) {
    predictors_month %>%
      filter(lag %in% window_lags) %>%
      group_by(index, target_year) %>%
      # mean over the window; NA if any month of the window is missing
      summarise(value = if (n() == length(window_lags)) mean(value) else NA_real_,
                .groups = "drop") %>%
      mutate(predictor = window_name(window_lags))
  }) %>%
    mutate(predictor = factor(predictor,
                              levels = map_chr(predictor_windows, window_name)))
  
  # Attach the target (seasonal FWI anomaly) of the same year
  paired_month  <- inner_join(predictors_month,  fwi_season_anom, by = "target_year")
  paired_window <- inner_join(predictors_window, fwi_season_anom, by = "target_year")
  
  # --- 5.4 Correlations across years --------------------------------------------
  cor_month <- paired_month %>%
    group_by(index, lag, predictor) %>%
    reframe(correlate_pairs(value, fwi)) %>%
    add_significance()
  
  cor_window <- paired_window %>%
    group_by(index, predictor) %>%
    reframe(correlate_pairs(value, fwi)) %>%
    add_significance()
  
  write_csv(cor_month,  file.path(out_dir, paste0("cor_single_month_", config_label, ".csv")))
  write_csv(cor_window, file.path(out_dir, paste0("cor_window_",       config_label, ".csv")))
  
  # --- 5.5 Heatmaps -------------------------------------------------------------
  plot_subtitle <- paste0(tools::toTitleCase(cor_method),
                          " correlation of standardized anomalies",
                          if (detrend) " (detrended)" else "",
                          "; * p < 0.05, ** p < 0.05 after FDR correction")
  
  plot_month <- ggplot(cor_month,
                       aes(predictor, factor(index, levels = rev(index_order)), fill = r)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f%s", r, signif_label)), size = 3) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         limits = c(-0.6, 0.6), oob = scales::squish, name = "r") +
    labs(title = paste0(season_label, " FWI (", season_stat,
                        ") vs regional SST in the months before the season"),
         subtitle = plot_subtitle,
         x = "Month of the SST (before the season)", y = NULL) +
    theme_bw()
  ggsave(file.path(out_dir, paste0("heatmap_single_month_", config_label, ".png")),
         plot_month, width = 9, height = 8, dpi = 150)
  
  plot_window <- ggplot(cor_window,
                        aes(predictor, factor(index, levels = rev(index_order)), fill = r)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f%s", r, signif_label)), size = 3) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         limits = c(-0.6, 0.6), oob = scales::squish, name = "r") +
    labs(title = paste0(season_label, " FWI (", season_stat,
                        ") vs pre-season mean of regional SST"),
         subtitle = plot_subtitle,
         x = "Pre-season window", y = NULL) +
    theme_bw()
  ggsave(file.path(out_dir, paste0("heatmap_window_", config_label, ".png")),
         plot_window, width = 7, height = 8, dpi = 150)
  
  # --- 5.6 Return results with the configuration attached -----------------------
  bind_rows(
    cor_month  %>% mutate(type = "single month") %>% select(-lag),
    cor_window %>% mutate(type = "window")
  ) %>%
    mutate(season = season_label, stat = season_stat, .before = 1)
}

# ------------------------------------------------------------------------------
# 6) Run every combination: seasons x statistics
# ------------------------------------------------------------------------------
configs <- expand_grid(season_months = season_options, season_stat = stat_options)

# Safety check: the daily FWI file must contain every month needed
needed_months <- sort(unique(unlist(season_options)))
if (!all(needed_months %in% unique(month(fwi_daily$date)))) {
  stop("The daily FWI file does not contain all the months needed by 'season_options'.")
}

all_results <- pmap_dfr(configs, function(season_months, season_stat) {
  run_analysis(season_months, season_stat)
})

# Combined table with every configuration
write_csv(all_results, file.path(out_dir, "cor_ALL_configurations.csv"))

# ------------------------------------------------------------------------------
# 7) Summary across configurations
# ------------------------------------------------------------------------------
# Strongest predictors overall
best_overall <- all_results %>%
  filter(!is.na(r)) %>%
  arrange(desc(abs(r))) %>%
  select(season, stat, type, index, predictor, r, p, p_fdr, n)
print(head(best_overall, 25))

# Number of significant results per configuration (to compare configurations)
summary_by_config <- all_results %>%
  filter(!is.na(r)) %>%
  group_by(season, stat) %>%
  summarise(n_tests      = n(),
            n_p05        = sum(p < 0.05),
            n_fdr05      = sum(p_fdr < 0.05),
            expected_p05 = round(0.05 * n(), 1),   # false positives expected by chance
            max_abs_r    = round(max(abs(r)), 2),
            .groups = "drop")
print(summary_by_config)

