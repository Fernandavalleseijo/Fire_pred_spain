# ==============================================================================
# Lagged correlation between the Spain-wide monthly FWI and regional sea
# surface temperature (SST) series (ERSSTv6 and NOAA OISST; lags of 0 to 6 months)
# ==============================================================================
#
# WHAT THIS SCRIPT DOES
#   1. Builds one monthly time series of the Fire Weather Index (FWI) for Spain
#      (monthly mean of the Spain-wide daily FWI CSV).
#   2. Reads the regional SST CSV files (Mediterranean and North Atlantic boxes,
#      from ERSSTv6 and NOAA OISST) and puts them in one common "long" table:
#      date, index, value. NOAA OISST is DAILY, so it is averaged to monthly
#      values first (a month needs enough valid days, see min_daily_coverage).
#      ERSSTv6 is already monthly.
#   3. Removes the seasonal cycle (standardized monthly anomalies) and,
#      optionally, the linear trend, so that only interannual variability is
#      correlated.
#   4. Pairs each SST value at month t with the FWI at month t + lag
#      (lag = 0, 1, ..., 6). The SST always LEADS the FWI.
#   5. Computes correlations:
#        A) all calendar months pooled together, for each index and lag
#        B) separately for each target month of the FWI, for each index and lag
#   6. Saves the results as CSV files and as heatmaps.
#
# LAG CONVENTION
#   lag = 2 and target month = July means: SST of May vs FWI of July.
#
# PERIODS
#   Everything is cut to 1961-01-01 / 2025-12-31 (same as the FWI).
#   ERSSTv6 covers the whole period, NOAA OISST only starts in Sep-1981
#   (Mediterranean) or Jan-2000 (North Atlantic), so those series have fewer
#   valid pairs. Compare their correlations with care.
#
# INDEX NAMES
#   "<dataset> <region>", e.g. "ERSST-MED Sole", "OISST-NATL Krüger".
# ==============================================================================

# ------------------------------------------------------------------------------
# 0) Libraries, paths and parameters
# ------------------------------------------------------------------------------
library(dplyr)      # data manipulation
library(tidyr)      # reshaping (pivot_longer, crossing)
library(tibble)     # tibbles
library(lubridate)  # dates (floor_date, month, %m+%)
library(readr)      # fast CSV reading / writing
library(purrr)      # map_dfr
library(ggplot2)    # plots

# Input / output paths (edit)
path_fwi <- "" # Path to fwi_daily_spain_mean_months_6-7-8-9.csv"
path_SST <- ""      # folder with the 4 SST CSVs
out_dir  <- file.path("~/Escritorio/UCM_Madrid", "Correlations", "Correlations_SST")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# SST files: label used in the index name + file name
sst_files <- tribble(
  ~label,       ~file,
  "ERSST-MED",  "ERSSTv6_Mediterranean_1960-01_to_2026-10.csv",
  "ERSST-NATL", "ERSSTv6_NorthAtlantic_1960-01_to_2026-10.csv",
  "OISST-MED",  "NOAA_OISST_Mediterranean_1981-09-01_to_2025-12-31.csv",
  "OISST-NATL", "NOAA_OISST_North_Atlantic_2000-01-01_to_2025-12-31.csv"
)

# Which columns of the SST CSVs are used:
#   "anomaly" -> columns "Anomalía SST <region>"
#   "sst"     -> columns "SST <region>"
# After standardizing by calendar month both give the same result (the
# climatology is removed anyway); "anomaly" is the default.
sst_variable <- "anomaly"

# Analysis parameters
analysis_start <- as.Date("1961-01-01")
analysis_end   <- as.Date("2025-12-31")
max_lag        <- 6          # maximum lag in months
detrend        <- TRUE       # remove the linear trend (avoids spurious
                             # correlations caused by shared warming trends)
min_pairs      <- 20         # minimum number of valid pairs to compute a correlation
min_daily_coverage <- 0.8    # daily data only: minimum fraction of days with data
                             # needed to compute a monthly mean
cor_method     <- "spearman" # "pearson" or "spearman"

# ------------------------------------------------------------------------------
# 1) FWI: monthly Spain-wide mean series
# ------------------------------------------------------------------------------

fwi_daily <- read_csv(path_fwi, show_col_types = FALSE) %>%
  mutate(date = as.Date(date))

# The input is a daily Spain-wide mean. Aggregate to monthly means because
# the correlation below pairs one SST month with one FWI month.
fwi <- fwi_daily %>%
  mutate(date = floor_date(date, unit = "month")) %>%
  group_by(date) %>%
  summarise(fwi = if (all(is.na(fwi))) NA_real_ else mean(fwi, na.rm = TRUE),
            .groups = "drop") %>%
  filter(date >= analysis_start, date <= analysis_end)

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
  # Same reference period for every predictor before detrending.
  filter(date >= analysis_start, date <= analysis_end)

index_order <- unique(indices_raw$index)   # order used in the plots

# Sanity check: valid period of each SST series
print(indices_raw %>%
        group_by(index) %>%
        summarise(first_month = min(date[!is.na(value)]),
                  last_month  = max(date[!is.na(value)]),
                  n_valid     = sum(!is.na(value)),
                  .groups = "drop"), n = Inf)

# Save the monthly SST series actually used (useful to check the daily -> monthly step)
write_csv(pivot_wider(indices_raw, names_from = index, values_from = value),
          file.path(out_dir, "SST_monthly_series_used.csv"))

# ------------------------------------------------------------------------------
# 3) Standardized anomalies by calendar month (+ optional detrending)
# ------------------------------------------------------------------------------

# Standardized anomaly by calendar month:
# for each month (all Januaries, all Februaries, ...) subtract that month's mean
# and divide by its standard deviation. This removes the seasonal cycle.
remove_seasonality <- function(df, col) {
  df %>%
    mutate(cal_month = month(date)) %>%
    group_by(cal_month) %>%
    mutate("{col}" := (.data[[col]] - mean(.data[[col]], na.rm = TRUE)) /
             sd(.data[[col]], na.rm = TRUE)) %>%
    ungroup() %>%
    select(-cal_month)
}

# Linear detrending: fit x ~ time and keep the residuals.
# Series with fewer than 10 valid values are returned unchanged.
remove_trend <- function(x, time_numeric) {
  valid <- !is.na(x)
  if (sum(valid) < 10) return(x)
  x[valid] <- resid(lm(x[valid] ~ time_numeric[valid]))
  x
}

# FWI anomalies
fwi_anom <- remove_seasonality(fwi, "fwi")
if (detrend) {
  fwi_anom$fwi <- remove_trend(fwi_anom$fwi, as.numeric(fwi_anom$date))
}

# SST anomalies (each series is processed separately).
# Standardization and detrending use only the valid months of each series
# within 1961-2025.
indices_anom <- indices_raw %>%
  group_by(index) %>%
  group_split() %>%
  map_dfr(function(d) {
    d <- remove_seasonality(d, "value")
    if (detrend) d$value <- remove_trend(d$value, as.numeric(d$date))
    d
  })

# ------------------------------------------------------------------------------
# 4) Lagged pairs: SST(t) vs FWI(t + lag)
# ------------------------------------------------------------------------------
# Each row of 'paired' is one (SST, FWI) pair:
#   date        : month of the SST
#   value       : SST anomaly at 'date'
#   lag         : months by which the SST leads the FWI
#   date_fwi    : month of the FWI = date + lag
#   fwi         : FWI anomaly at 'date_fwi'
#   target_month: calendar month (1-12) of the FWI
paired <- indices_anom %>%
  crossing(lag = 0:max_lag) %>%                      # repeat every row for each lag
  mutate(date_fwi = date %m+% months(lag)) %>%       # shift the date forward
  inner_join(fwi_anom, by = c("date_fwi" = "date")) %>%
  mutate(target_month = month(date_fwi))

# ------------------------------------------------------------------------------
# 5) Correlations
# ------------------------------------------------------------------------------

# Correlation between two vectors using only complete pairs.
# Returns r (correlation), p (p-value) and n (number of pairs used).
correlate_pairs <- function(x, y) {
  complete <- complete.cases(x, y)
  n <- sum(complete)
  if (n < min_pairs) return(tibble(r = NA_real_, p = NA_real_, n = n))
  test <- suppressWarnings(
    cor.test(x[complete], y[complete], method = cor_method, exact = FALSE)
  )
  tibble(r = unname(test$estimate), p = test$p.value, n = n)
}

# A) All calendar months pooled: one correlation per index and lag.
#    Question: "Is there a general relationship, regardless of the season?"
cor_all_months <- paired %>%
  group_by(index, lag) %>%
  reframe(correlate_pairs(value, fwi)) %>%
  mutate(p_fdr = p.adjust(p, "BH"))   # multiple-testing correction (Benjamini-Hochberg)

# B) By target month of the FWI: one correlation per index, lag and month.
#    Question: "Is the SST L months earlier related to the FWI of a given month?"
#    The relationship is often seasonal and can have opposite signs in different
#    months, which would cancel out in (A).
cor_by_month <- paired %>%
  group_by(index, lag, target_month) %>%
  reframe(correlate_pairs(value, fwi)) %>%
  mutate(p_fdr = p.adjust(p, "BH"),
         signif_label = case_when(p_fdr < 0.05 ~ "**",   # significant after FDR correction
                                  p     < 0.05 ~ "*",    # significant before correction
                                  TRUE          ~ ""))

# Save results
write_csv(cor_all_months, file.path(out_dir, "cor_FWI_SST_all_months.csv"))
write_csv(cor_by_month,   file.path(out_dir, "cor_FWI_SST_by_target_month.csv"))

# Strongest correlation (largest |r|) for each index and target month
best_lags <- cor_by_month %>%
  filter(!is.na(r)) %>%
  group_by(index, target_month) %>%
  slice_max(abs(r), n = 1) %>%
  ungroup() %>%
  arrange(desc(abs(r)))
print(head(best_lags, 20))

# ------------------------------------------------------------------------------
# 6) Plots
# ------------------------------------------------------------------------------

# A) Heatmap: SST series x lag (all months pooled). The number in each tile is r.
plot_all_months <- ggplot(cor_all_months,
                          aes(factor(lag), factor(index, levels = rev(index_order)),
                              fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       limits = c(-0.5, 0.5), oob = scales::squish,
                       name = "r") +
  labs(title    = "Spain-wide FWI vs regional SST: all months pooled",
       subtitle = paste0(tools::toTitleCase(cor_method),
                         " correlation of anomalies",
                         if (detrend) " (detrended)" else ""),
       x = "Lag (months; SST leads FWI)", y = NULL) +
  theme_bw()

plot_all_months

ggsave(file.path(out_dir, "heatmap_SST_all_months.png"),
       plot_all_months, width = 8, height = 8, dpi = 150)

# B) Heatmap: one panel per SST series; y axis = FWI target month, x axis = lag.
n_panel_rows <- ceiling(length(index_order) / 4)

plot_by_month <- ggplot(cor_by_month,
                        aes(factor(lag), factor(target_month, levels = 1:12, labels = month.abb),
                            fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = signif_label), size = 4) +
  facet_wrap(~ factor(index, levels = index_order), ncol = 4) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       limits = c(-0.6, 0.6), oob = scales::squish,
                       name = "r") +
  labs(title    = "FWI by target month vs regional SST (lags 0-6 months)",
       subtitle = "* p < 0.05 uncorrected; ** p < 0.05 after FDR (Benjamini-Hochberg) correction",
       x = "Lag (months; SST leads FWI)", y = "FWI target month") +
  theme_bw()

plot_by_month

ggsave(file.path(out_dir, "heatmap_SST_by_target_month.png"),
       plot_by_month, width = 14, height = 3 * n_panel_rows + 2, dpi = 150)
