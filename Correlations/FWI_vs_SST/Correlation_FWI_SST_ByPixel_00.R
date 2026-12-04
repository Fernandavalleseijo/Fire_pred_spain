# =============================================================================
# Pixel-wise monthly FWI vs regional SST correlations (Spain)
# Period: Jan-1961 to Dec-2025 (780 monthly layers)
# Outputs: RDS files containing SpatRaster objects (r, p, n, r_FDR05)
# Method follows the national monthly script: calendar-month standardized
# anomalies, linear detrending, Spearman correlation, SST leads FWI (lag 0:6).
# =============================================================================
#
# WHAT THIS SCRIPT DOES
#   1. Reads the gridded monthly FWI (one raster layer per month, 1961-2025).
#   2. Reads the regional SST CSV files (ERSSTv6 and NOAA OISST; Mediterranean
#      and North Atlantic boxes) and puts them in one common "long" table:
#      date, index, value. NOAA OISST is DAILY, so it is averaged to monthly
#      values first; ERSSTv6 is already monthly.
#   3. Removes the seasonal cycle (standardized monthly anomalies) and the
#      linear trend, both for the FWI of EACH PIXEL and for each SST series.
#   4. Shifts each SST series forward in time (lag = 0, 1, ..., 6 months) so
#      that the SST at month t is paired with the FWI at month t + lag.
#   5. For every pixel, computes the correlation between its FWI anomaly series
#      and the lagged SST, producing a map of r, p-value and n (number of
#      valid pairs). This is done:
#        A) with all calendar months pooled together
#        B) separately for each target month of the FWI (optional)
#   6. Applies a False Discovery Rate (FDR) correction across pixels and saves
#      each map as an RDS file (SpatRaster with r, p, n and r_FDR05).
#
# LAG CONVENTION
#   lag = 2 and target month = July means: SST of May vs FWI of July.
#
# SHORT SERIES
#   NOAA OISST starts in Sep-1981 (Mediterranean) and Jan-2000 (North
#   Atlantic), so those maps use fewer months than the ERSSTv6 maps (check
#   the 'n' layer). Pixels with fewer than min_pairs valid pairs stay NA.
#
# FILE NAMES CREATED
#   sst_monthly_<index>_lag<k>_allMonths.rds
#   sst_monthly_<index>_lag<k>_targetMonth<MM>.rds
#   where <index> is the cleaned name, e.g. ERSST_MED_Sole, OISST_NATL_Kruger
# =============================================================================

# ------------------------------------------------------------------------------
# 0) Libraries, paths and parameters
# ------------------------------------------------------------------------------
library(terra)      # read the NetCDF raster (FWI) and apply functions per pixel
library(dplyr)      # data manipulation
library(tidyr)      # reshaping (pivot_longer)
library(tibble)     # tibbles
library(lubridate)  # dates (month, floor_date)
library(readr)      # fast CSV reading / writing
library(purrr)      # map2_dfr

# ------------------------------- USER SETTINGS -------------------------------

# Input / output paths
path_fwi <- "" # Path to fwi_month_Iberia.nc
path_SST <- "" # folder with the 4 SST CSVs
out_dir  <- ""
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

# Analysis period: 1961-2025 = 65 years x 12 months = 780 monthly layers
years <- 1961:2025
analysis_start <- as.Date("1961-01-01")
analysis_end   <- as.Date("2025-12-31")
# Monthly calendar of the analysis (first day of each month). Position i of
# this vector corresponds to layer i of the FWI raster.
analysis_dates <- seq(as.Date("1961-01-01"), as.Date("2025-12-01"), by = "month")

# Analysis parameters
max_lag   <- 6              # maximum lag in months
min_pairs <- 20             # minimum number of valid pairs to compute a correlation
min_daily_coverage <- 0.8   # daily SST only: minimum fraction of days with data
                            # needed to compute a monthly mean
cor_method <- "spearman"    # "pearson" or "spearman"
fdr_alpha  <- 0.05          # significance level used after the FDR correction

# TRUE: create maps pooled across all target months AND month-specific maps.
# FALSE: only the pooled maps (much faster: 1 map per index and lag instead of 13).
make_target_month_maps <- TRUE


# ------------------------------------------------------------------------------
# 1) fwi
# ------------------------------------------------------------------------------

# Read the gridded FWI: one layer per month, so each pixel is a time series.
fwi <- rast(path_fwi)

# Safety check: the number of layers must match the analysis calendar,
# otherwise dates and layers would be misaligned.
if (nlyr(fwi) != length(analysis_dates)) {
  stop(paste0("The FWI raster has ", nlyr(fwi), " layers; expected ",
              length(analysis_dates), " (65 years x 12 months)."))
}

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
  # Use the same reference period for every predictor before detrending.
  filter(date >= analysis_start, date <= analysis_end)

# Safety check: the table must have the three expected columns.
if (!all(c("date", "index", "value") %in% names(indices_raw))) {
  stop("The SST table must contain columns named date, index, value.")
}

# Keep only one value per index and month.
# If a series has two values for the same month, the alignment with the FWI
# calendar would be ambiguous, so the script stops.
if (anyDuplicated(indices_raw[c("index", "date")])) {
  stop("Duplicate index-date rows found in the SST table.")
}

# Safe names for files (no spaces / accents): "ERSST-MED Sole" -> "ERSST_MED_Sole"
clean_name <- function(x) gsub("[^A-Za-z0-9]+", "_", iconv(x, to = "ASCII//TRANSLIT"))
index_names <- unique(indices_raw$index)
if (anyDuplicated(clean_name(index_names))) {
  stop("Two SST series have the same cleaned name; rename the regions.")
}

# Sanity check: valid period of each SST series
print(indices_raw %>%
        group_by(index) %>%
        summarise(first_month = min(date[!is.na(value)]),
                  last_month  = max(date[!is.na(value)]),
                  n_valid     = sum(!is.na(value)),
                  .groups = "drop"), n = Inf)


# --------------------------- HELPER FUNCTIONS -------------------------------

# Standardized anomaly for each calendar month, followed by linear detrending.
# Missing values remain NA. The trend is fitted against the numeric date.
#   x     : numeric vector with the monthly series (one value per month)
#   dates : dates of x (same length), used to know the calendar month
standardize_detrend <- function(x, dates) {
  # Calendar month (1-12) of every value
  m <- month(dates)
  # Output vector, initially all NA (months that cannot be standardized stay NA)
  z <- rep(NA_real_, length(x))
  # Step 1: standardized anomaly by calendar month. For each month (all
  # Januaries, all Februaries, ...) subtract that month's mean and divide by
  # its standard deviation. This removes the seasonal cycle.
  for (mm in 1:12) {
    # Positions of this calendar month with a valid (finite) value
    ii <- which(m == mm & is.finite(x))
    # At least 2 values are needed to compute a standard deviation
    if (length(ii) >= 2) {
      s <- sd(x[ii])
      # Skip months with zero variance (would divide by 0)
      if (is.finite(s) && s > 0) z[ii] <- (x[ii] - mean(x[ii])) / s
    }
  }
  # Step 2: linear detrending. Fit z ~ time and keep the residuals, so shared
  # long-term trends do not create spurious correlations. Series with fewer
  # than 10 valid values are returned without detrending.
  ok <- is.finite(z)
  if (sum(ok) >= 10) {
    fit <- lm(z[ok] ~ as.numeric(dates[ok]))
    z[ok] <- residuals(fit)
  }
  z
}

# Pixel-wise FWI anomaly + detrending. Terra applies this to each pixel's
# 780-value time series. Returns one value per month.
# (Same processing as for the SST series, so both sides are comparable.)
fwi_anomaly_fun <- function(v) {
  standardize_detrend(v, analysis_dates)
}

# Return r, p and n for one pixel, given its FWI series and the predictor series.
#   v         : FWI anomaly series of ONE pixel (780 values)
#   predictor : lagged SST anomaly series (780 values; NA where not used)
# The Spearman correlation is computed as the Pearson correlation of the ranks,
# and the p-value comes from the t approximation. This is exactly what
# cor.test(..., exact = FALSE) does, but much faster, which matters because
# this function runs for every pixel x SST series x lag x target month.
pixel_cor_fun <- function(v, predictor) {
  # Keep only the months where both series have a valid value
  ok <- is.finite(v) & is.finite(predictor)
  nn <- sum(ok)
  # Not enough valid pairs: no correlation (r and p are NA, n is still reported)
  if (nn < min_pairs) return(c(NA_real_, NA_real_, nn))
  x <- v[ok]
  y <- predictor[ok]
  if (cor_method == "spearman") {
    x <- rank(x)
    y <- rank(y)
  }
  # A constant series has no variance and the correlation is undefined
  # (e.g. pixels over the sea or with FWI always 0)
  if (sd(x) == 0 || sd(y) == 0) return(c(NA_real_, NA_real_, nn))
  r <- cor(x, y)
  tstat <- r * sqrt((nn - 2) / (1 - r^2))
  p <- 2 * pt(-abs(tstat), df = nn - 2)
  # Returned in this order: r, p-value, number of pairs
  c(r, p, nn)
}

# Apply correlation function to each raster cell. p-values are then corrected
# across the valid spatial pixels for this series/lag/map using Benjamini-Hochberg.
#   fwi_anom   : SpatRaster with the FWI anomalies (780 layers)
#   predictor  : lagged SST anomaly (vector of 780 values)
#   dates_keep : logical vector (780); TRUE = month is used in the correlation
#   name_tag   : name of the output file (without extension)
make_correlation_maps <- function(fwi_anom, predictor, dates_keep, name_tag) {
  # Set predictor values outside the requested target dates to NA.
  # Those months are then ignored by pixel_cor_fun (this is how a single
  # target month, e.g. only Julys, is selected).
  pred <- predictor
  pred[!dates_keep] <- NA_real_
  
  # Run pixel_cor_fun on the time series of every pixel. The result has 3
  # layers: r, p and n.
  res <- app(fwi_anom, fun = function(v) pixel_cor_fun(v, pred),
             cores = 1, filename = "", overwrite = TRUE)
  names(res) <- c("r", "p", "n")
  
  # FDR correction (Benjamini-Hochberg). A map has thousands of pixels, so some
  # would be "significant" just by chance; the correction controls the
  # proportion of false positives among the significant pixels.
  pvals <- values(res[[2]], mat = FALSE)
  valid <- is.finite(pvals)
  p_fdr <- rep(NA_real_, length(pvals))
  if (any(valid)) p_fdr[valid] <- p.adjust(pvals[valid], method = "BH")
  # Layer with r only where the FDR-corrected p-value is below fdr_alpha;
  # non-significant pixels are set to NA.
  fdr_r <- res[[1]]
  values(fdr_r) <- ifelse(is.finite(p_fdr) & p_fdr < fdr_alpha,
                          values(res[[1]], mat = FALSE), NA_real_)
  names(fdr_r) <- "r_FDR05"
  
  # Final raster with 4 layers: r, p, n and r_FDR05; saved as RDS
  # (wrap() makes the SpatRaster safe to save/read with saveRDS/readRDS)
  out <- c(res, fdr_r)
  names(out) <- c("r", "p", "n", "r_FDR05")
  saveRDS(wrap(out), file.path(out_dir, paste0(name_tag, ".rds")))
  invisible(out)
}

# ----------------------- PREPARE FWI ANOMALIES -------------------------------
# Convert the FWI of every pixel into detrended standardized anomalies.
# This is done only once; the result is reused for all SST series and lags.
message("Calculating monthly FWI anomalies and detrending each pixel...")
fwi_anom <- app(fwi, fun = fwi_anomaly_fun, cores = 1,
                filename = "", overwrite = TRUE)
# Generic layer names: m1 (Jan-1961) ... m780 (Dec-2025)
names(fwi_anom) <- paste0("m", seq_len(nlyr(fwi_anom)))

# ------------------------ PREPARE SST SERIES ---------------------------------
# For each series: align it to the full monthly calendar and compute its
# detrended standardized anomaly (same processing as the FWI).
indices_anom <- indices_raw %>%
  group_by(index) %>%
  group_modify(~ {
    d <- .x %>% arrange(date)
    # Align each series to the full 780-month calendar; missing months are NA.
    # This guarantees that position i of the series = layer i of the FWI.
    aligned <- tibble(date = analysis_dates) %>%
      left_join(d %>% select(date, value), by = "date")
    aligned$value_anom <- standardize_detrend(aligned$value, aligned$date)
    aligned
  }) %>%
  ungroup()

# ---------------------------- CORRELATIONS ----------------------------------
# Loop over: every SST series -> every lag (0 to max_lag) -> pooled map and,
# optionally, one map per target month (Jan ... Dec).
for (ind in unique(indices_anom$index)) {
  message("Processing SST series: ", ind)
  ind_tag <- clean_name(ind)
  # Anomaly series of this SST index, in chronological order
  d <- indices_anom %>% filter(index == ind) %>% arrange(date)
  x <- d$value_anom
  
  for (lag_m in 0:max_lag) {
    # Predictor at t is paired with FWI at t + lag.
    # For each FWI target month, use the predictor shifted by lag months.
    # Example with lag = 2: position 3 of the new vector (March) holds the
    # SST of position 1 (January); the first 'lag' positions stay NA because
    # there is no earlier SST value available.
    pred_for_fwi <- rep(NA_real_, length(analysis_dates))
    if (lag_m == 0) {
      pred_for_fwi <- x
    } else {
      pred_for_fwi[(lag_m + 1):length(x)] <- x[1:(length(x) - lag_m)]
    }
    
    # Pooled map across all target months.
    # All 780 months are used (A: general relationship regardless of season).
    all_dates <- rep(TRUE, length(analysis_dates))
    tag <- paste0("sst_monthly_", ind_tag, "_lag", lag_m, "_allMonths")
    make_correlation_maps(fwi_anom, pred_for_fwi, all_dates, tag)
    
    # Optional separate map for each FWI target month (Jan ... Dec).
    # Only the months equal to target_month are used (e.g. only the 65 Julys),
    # because the relationship is often seasonal and can have opposite signs in
    # different months, which would cancel out in the pooled map.
    if (make_target_month_maps) {
      for (target_month in 1:12) {
        keep <- month(analysis_dates) == target_month
        tag_m <- paste0("sst_monthly_", ind_tag, "_lag", lag_m,
                        "_targetMonth", sprintf("%02d", target_month))
        make_correlation_maps(fwi_anom, pred_for_fwi, keep, tag_m)
      }
    }
  }
}

      # Save processed SST series and analysis metadata for reproducibility.
# The CSV has the anomalies of all SST series; the metadata RDS stores the
# parameters used, so the maps can be traced back to their settings.
write_csv(indices_anom,
          file.path(out_dir, "SST_anomalies_detrended_1961_2025.csv"))
saveRDS(list(period = range(analysis_dates), dates = analysis_dates,
             max_lag = max_lag, min_pairs = min_pairs,
             cor_method = cor_method, fdr_alpha = fdr_alpha,
             sst_variable = sst_variable,
             min_daily_coverage = min_daily_coverage,
             fwi_source = path_fwi, sst_source = file.path(path_SST, sst_files$file)),
        file.path(out_dir, "analysis_metadata.rds"))

message("Finished. RDS raster outputs saved in: ", out_dir)
