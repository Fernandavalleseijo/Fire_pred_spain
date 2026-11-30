# =============================================================================
# Pixel-wise monthly FWI vs climate-index correlations (Spain)
# Period: Jan-1961 to Dec-2025 (780 monthly layers)
# Outputs: RDS files containing SpatRaster objects (r, p, p_FDR, n)
# Method follows the national monthly script: calendar-month standardized
# anomalies, linear detrending, Spearman correlation, index leads FWI (lag 0:6).
# =============================================================================
#
# WHAT THIS SCRIPT DOES
#   1. Reads the gridded monthly FWI (one raster layer per month, 1961-2025).
#   2. Reads the climate indices (NAO, AMO, ENSO indices, etc.) from CSV files
#      and puts them in one common "long" table: date, index, value.
#   3. Removes the seasonal cycle (standardized monthly anomalies) and the
#      linear trend, both for the FWI of EACH PIXEL and for each index.
#   4. Shifts each index forward in time (lag = 0, 1, ..., 6 months) so that
#      the index at month t is paired with the FWI at month t + lag. 
#   5. For every pixel, computes the correlation between its FWI anomaly series
#      and the lagged index, producing a map of r, p-value and n (number of
#      valid pairs). This is done:
#        A) with all calendar months pooled together
#        B) separately for each target month of the FWI (optional)
#   6. Applies a False Discovery Rate (FDR) correction across pixels and saves
#      each map as an RDS file (SpatRaster with r, p, n and r_FDR05).
#
# LAG CONVENTION
#   lag = 2 and target month = July means: index of May vs FWI of July.
#
# DIFFERENCE WITH THE NATIONAL SCRIPT
#   The national script correlates ONE Spain-wide FWI series. Here the same
#   method is repeated independently for every pixel, so the result is a map
#   instead of a single number.
# =============================================================================

# ------------------------------------------------------------------------------
# 0) Libraries, paths and parameters
# ------------------------------------------------------------------------------
library(terra)      # read the NetCDF raster (FWI) and apply functions per pixel
library(dplyr)      # data manipulation
library(lubridate)  # dates (month)
library(readr)      # fast CSV reading / writing

# ------------------------------- USER SETTINGS -------------------------------

# Input / output paths
path_fwi <- "" # path to fwi_month_Iberia.nc
# CSV with exactly these columns: date,index,value
# One row per index and month; date should be YYYY-MM-01.
path_CliIdx <- ""      # path to fwi_month_Iberia.nc
out_dir <- "" 

# Analysis period: 1961-2025 = 65 years x 12 months = 780 monthly layers
years <- 1961:2025
analysis_start <- as.Date("1961-01-01")
analysis_end   <- as.Date("2025-12-31")
# Monthly calendar of the analysis (first day of each month). Position i of
# this vector corresponds to layer i of the FWI raster.
analysis_dates <- seq(as.Date("1961-01-01"), as.Date("2025-12-01"), by = "month")

# Analysis parameters
max_lag <- 6              # maximum lag in months
min_pairs <- 20           # minimum number of valid pairs to compute a correlation
cor_method <- "spearman"  # as in the national analysis
fdr_alpha <- 0.05         # significance level used after the FDR correction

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
# 2) Climate indices -> one long data frame with columns: date, index, value
# ------------------------------------------------------------------------------

# Helper: read a CSV from path_CliIdx
read_index_csv <- function(file_name) {
  read_csv(file.path(path_CliIdx, file_name), show_col_types = FALSE)
}

# Helper: for CSVs with columns (year, month, <value column>), return a
# standardized table with columns year, month, index, value
read_monthly_index <- function(file_name, value_col, index_name) {
  read_index_csv(file_name) %>%
    transmute(year, month, index = index_name, value = .data[[value_col]])
}

# --- SST indices (Nino regions): anomaly columns only -------------------------
# After read.table() + write.csv() the repeated "ANOM" columns are renamed:
#   NINO1.2, ANOM, NINO3, ANOM.1, NINO4, ANOM.2, NINO3.4, ANOM.3
sst_raw <- read_index_csv("sst_NOAA_1982_2026.csv")
print(names(sst_raw))   # check that the column names are the expected ones

# Keep only the anomaly of each Nino region and reshape from wide (one column
# per region) to long (one row per region and month).
sst_indices <- sst_raw %>%
  transmute(year, month,
            `NINO1+2_anom` = ANOM,
            NINO3_anom     = ANOM.1,
            NINO4_anom     = ANOM.2,
            `NINO3.4_anom` = ANOM.3) %>%
  pivot_longer(-c(year, month), names_to = "index", values_to = "value")

# --- RONI (seasonal, 3-month running mean) ------------------------------------
# Each season is assigned to its central month (DJF -> 1, JFM -> 2, ..., NDJ -> 12)
season_to_month <- c(DJF = 1, JFM = 2, FMA = 3, MAM = 4, AMJ = 5, MJJ = 6,
                     JJA = 7, JAS = 8, ASO = 9, SON = 10, OND = 11, NDJ = 12)

# Replace the season label by its month number so RONI can be treated like
# any other monthly index.
roni <- read_index_csv("RONI_NOAA_1950_2026.csv") %>%
  transmute(year,
            month = unname(season_to_month[season]),
            index = "RONI",
            value = roni)

# --- MEI.v2 (bimonthly) --------------------------------------------------------
# Same convention as the plotting script (DJ -> 1, JF -> 2, ..., ND -> 12)
bimonth_to_month <- c(DJ = 1, JF = 2, FM = 3, MA = 4, AM = 5, MJ = 6,
                      JJ = 7, JA = 8, AS = 9, SO = 10, ON = 11, ND = 12)

# Replace the two-month label by its month number (same idea as RONI).
mei <- read_index_csv("MEI_NOAA_1950_2026.csv") %>%
  transmute(year,
            month = unname(bimonth_to_month[months]),
            index = "MEI",
            value = mei)

# --- WeMOi (Western Mediterranean Oscillation index) ---------------------------
# The file has metadata lines starting with "#" and a 'date' column instead of
# separate year / month columns.
wemoi <- read_csv(file.path(path_CliIdx, "wemoi_1821_2026.csv"),
                  comment = "#", show_col_types = FALSE)
# Clean the column names (lower case, no spaces)
names(wemoi) <- tolower(trimws(names(wemoi)))

# Split the date into year and month, as in the other indices
wemoi <- wemoi %>%
  mutate(date  = as.Date(date),
         year  = as.integer(format(date, "%Y")),
         month = as.integer(format(date, "%m")))

# Keep only observed values if requested (extended values are model estimates)
if (wemoi_obs_only) wemoi <- filter(wemoi, source == "observed")

# Same standard table as the other indices: year, month, index, value
wemoi <- wemoi %>%
  transmute(year, month, index = "WeMOi", value = wemoi)

# --- Combine all indices -------------------------------------------------------
# Stack all indices one below the other (long format) and build a proper date.
indices_raw <- bind_rows(
  read_monthly_index("aao_NOAA_1979_2026.csv",   "aao",    "AAO"),
  read_monthly_index("nao_NOAA_1950_2026.csv",   "nao",    "NAO"),
  read_monthly_index("ea_NOAA_1950_2026.csv",    "ea",     "EA"),
  read_monthly_index("scand_NOAA_1850_2026.csv", "scand",  "SCAND"),
  read_monthly_index("amo_NOAA_1856_2022.csv",   "amo",    "AMO"),
  read_monthly_index("soi_NOAA_1951_2026.csv",   "soi_st", "SOI"),   # standardized SOI only
  read_monthly_index("olr_NOAA_1974_2026.csv",   "olr_st", "OLR"),   # standardized OLR only
  sst_indices, roni, mei, wemoi
) %>%
  mutate(value = ifelse(value < -900, NA, value),   # missing codes (-999.9, -9999) -> NA
         date  = make_date(year, month, 1)) %>%
  select(date, index, value) %>%
  # Use the same reference period for every predictor before detrending.
  filter(date >= analysis_start, date <= analysis_end)


# Safety check: the table must have the three expected columns.
if (!all(c("date", "index", "value") %in% names(indices_raw))) {
  stop("The index CSV must contain columns named date, index, value.")
}

# Keep only one value per index and month.
# If an index has two values for the same month, the alignment with the FWI
# calendar would be ambiguous, so the script stops.
if (anyDuplicated(indices_raw[c("index", "date")])) {
  stop("Duplicate index-date rows found in the climate-index CSV.")
}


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
# (Same processing as for the indices, so both sides are comparable.)
fwi_anomaly_fun <- function(v) {
  standardize_detrend(v, analysis_dates)
}

# Return r, p and n for one pixel, given its FWI series and the predictor series.
#   v         : FWI anomaly series of ONE pixel (780 values)
#   predictor : lagged index anomaly series (780 values; NA where not used)
pixel_cor_fun <- function(v, predictor) {
  # Keep only the months where both series have a valid value
  ok <- is.finite(v) & is.finite(predictor)
  nn <- sum(ok)
  # Not enough valid pairs: no correlation (r and p are NA, n is still reported)
  if (nn < min_pairs) return(c(NA_real_, NA_real_, nn))
  # A constant series has no variance and the correlation is undefined
  # (e.g. pixels over the sea or with FWI always 0)
  if (sd(v[ok]) == 0 || sd(predictor[ok]) == 0)
    return(c(NA_real_, NA_real_, nn))
  # Correlation test (Spearman by default). exact = FALSE avoids the warning
  # about ties; suppressWarnings keeps the console clean.
  tt <- suppressWarnings(cor.test(v[ok], predictor[ok],
                                  method = cor_method, exact = FALSE))
  # Returned in this order: r, p-value, number of pairs
  c(unname(tt$estimate), tt$p.value, nn)
}

# Apply correlation function to each raster cell. p-values are then corrected
# across the valid spatial pixels for this index/lag/map using Benjamini-Hochberg.
#   fwi_anom   : SpatRaster with the FWI anomalies (780 layers)
#   predictor  : lagged index anomaly (vector of 780 values)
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
  out <- c(res, fdr_r)
  names(out) <- c("r", "p", "n", "r_FDR05")
  saveRDS(out, file.path(out_dir, paste0(name_tag, ".rds")))
  invisible(out)
}

# ----------------------- PREPARE FWI ANOMALIES -------------------------------
# Convert the FWI of every pixel into detrended standardized anomalies.
# This is done only once; the result is reused for all indices and lags.
message("Calculating monthly FWI anomalies and detrending each pixel...")
fwi_anom <- app(fwi, fun = fwi_anomaly_fun, cores = 1,
                filename = "", overwrite = TRUE)
# Generic layer names: m1 (Jan-1961) ... m780 (Dec-2025)
names(fwi_anom) <- paste0("m", seq_len(nlyr(fwi_anom)))

# ------------------------ PREPARE INDEX SERIES -------------------------------
# For each index: align it to the full monthly calendar and compute its
# detrended standardized anomaly (same processing as the FWI).
indices_anom <- indices_raw %>%
  group_by(index) %>%
  group_modify(~ {
    d <- .x %>% arrange(date)
    # Align each index to the full 780-month calendar; missing months are NA.
    # This guarantees that position i of the index = layer i of the FWI.
    aligned <- tibble(date = analysis_dates) %>%
      left_join(d %>% select(date, value), by = "date")
    aligned$value_anom <- standardize_detrend(aligned$value, aligned$date)
    aligned
  }) %>%
  ungroup()

# ---------------------------- CORRELATIONS ----------------------------------
# Loop over: every index -> every lag (0 to max_lag) -> pooled map and,
# optionally, one map per target month (Jan ... Dec).
for (ind in unique(indices_anom$index)) {
  message("Processing index: ", ind)
  # Anomaly series of this index, in chronological order
  d <- indices_anom %>% filter(index == ind) %>% arrange(date)
  x <- d$value_anom
  
  for (lag_m in 0:max_lag) {
    # Predictor at t is paired with FWI at t + lag.
    # For each FWI target month, use the predictor shifted by lag months.
    # Example with lag = 2: position 3 of the new vector (March) holds the
    # index of position 1 (January); the first 'lag' positions stay NA because
    # there is no earlier index value available.
    pred_for_fwi <- rep(NA_real_, length(analysis_dates))
    if (lag_m == 0) {
      pred_for_fwi <- x
    } else {
      pred_for_fwi[(lag_m + 1):length(x)] <- x[1:(length(x) - lag_m)]
    }
    
    # Pooled map across all target months.
    # All 780 months are used (A: general relationship regardless of season).
    all_dates <- rep(TRUE, length(analysis_dates))
    tag <- paste0("monthly_", make.names(ind), "_lag", lag_m, "_allMonths")
    make_correlation_maps(fwi_anom, pred_for_fwi, all_dates, tag)
    
    # Optional separate map for each FWI target month (Jan ... Dec).
    # Only the months equal to target_month are used (e.g. only the 65 Julys),
    # because the relationship is often seasonal and can have opposite signs in
    # different months, which would cancel out in the pooled map.
    if (make_target_month_maps) {
      for (target_month in 1:12) {
        keep <- month(analysis_dates) == target_month
        tag_m <- paste0("monthly_", make.names(ind), "_lag", lag_m,
                        "_targetMonth", sprintf("%02d", target_month))
        make_correlation_maps(fwi_anom, pred_for_fwi, keep, tag_m)
      }
    }
  }
}

# Save processed index series and analysis metadata for reproducibility.
# The CSV has the anomalies of all indices; the metadata RDS stores the
# parameters used, so the maps can be traced back to their settings.
write_csv(indices_anom,
          file.path(out_dir, "climate_indices_anomalies_detrended_1961_2025.csv"))
saveRDS(list(period = range(analysis_dates), dates = analysis_dates,
             max_lag = max_lag, min_pairs = min_pairs,
             cor_method = cor_method, fdr_alpha = fdr_alpha,
             fwi_source = path_fwi, index_source = path_indices),
        file.path(out_dir, "analysis_metadata.rds"))

message("Finished. RDS raster outputs saved in: ", out_dir)
