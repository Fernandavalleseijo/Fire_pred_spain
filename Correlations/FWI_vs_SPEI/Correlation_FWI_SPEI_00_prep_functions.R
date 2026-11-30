# =============================================================================
# Prepares: (1) SPEI monthly (scales 1, 3, 6, 12, 24, 36), Spain, 2.5 km
#           (2) CSIC monthly FWI aggregated to the SPEI grid
# and defines the lagged-correlation functions.
# MEMORY-EFFICIENT VERSION: everything is processed in spatial blocks and
# written to disk, so full (cells x months) matrices are never held in RAM.
# Run once; intermediate results are cached to disk.
# Same processing chain as Correlation_FWI_SM_00_prep_functions.R.
# =============================================================================

library(terra)

# ---- Paths and settings (EDIT) ----------------------------------------------
path_spei <- ""  # spei_monthly_<scale>_pen.nc
path_fwi  <- ""  # CSIC FWI file
path_out  <- ""  # output and cache folder
dir.create(path_out, showWarnings = FALSE, recursive = TRUE)

# Dedicated temporary folder for terra (large temporary files go here)
tmp_dir <- file.path(path_out, "terra_temp")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
terraOptions(tempdir = tmp_dir, memfrac = 0.5, progress = 1)

scales_spei <- c(1, 3, 6, 12, 24, 36)
layers_sp   <- paste0("spei", scales_spei)     # names used in tables / files

BLOCK_CELLS <- 5000   # cells processed at once; lower it if RAM is still insufficient
DETREND     <- TRUE   # TRUE to remove linear trends before correlating

# Common period 1961-01 to 2025-12
# Month index: year * 12 + month - 1 (allows simple lag arithmetic)
ym2idx <- function(ym) as.integer(substr(ym, 1, 4)) * 12 + as.integer(substr(ym, 6, 7)) - 1
PERIOD_START <- 1961 * 12
PERIOD_END   <- 2025 * 12 + 11

# ---- 1. SPEI: read one timescale --------------------------------------------

read_spei <- function(s) {
  # file names: spei_monthly_1_pen.nc or zero-padded spei_monthly_01_pen.nc
  cand_var <- c(sprintf("%d", s), sprintf("%02d", s))
  cand_f   <- file.path(path.expand(path_spei),
                        sprintf("spei_monthly_%s_pen.nc", cand_var))
  f <- cand_f[file.exists(cand_f)][1]
  if (is.na(f)) stop("SPEI file not found for scale ", s)
  
  # try a sub-dataset with that name first, otherwise read the file directly
  subds_name <- cand_var[basename(f) == basename(cand_f)][1]
  r <- tryCatch(rast(f, subds = subds_name), error = function(e) rast(f))
  
  tt <- time(r)
  if (all(is.na(tt)))   # in case the NetCDF has no readable time axis
    tt <- seq(as.Date("1950-01-01"), by = "month", length.out = nlyr(r))
  names(r) <- format(tt, "%Y-%m")
  if (crs(r) == "") crs(r) <- "EPSG:4326"
  r
}

# Only the first scale is read here, to define the template grid and the dates
template_spei <- read_spei(scales_spei[1])
sp_ym_all     <- names(template_spei)

keep_sp <- ym2idx(sp_ym_all) >= PERIOD_START & ym2idx(sp_ym_all) <= PERIOD_END
sp_ym   <- sp_ym_all[keep_sp]
sp_idx  <- ym2idx(sp_ym)
sp_mon  <- as.integer(substr(sp_ym, 6, 7))
if (length(sp_idx) != 780) stop("Unexpected SPEI period length.")

# Template (one layer) saved to disk and reloaded
template_file <- file.path(path_out, "SPEI_template.tif")
if (!file.exists(template_file))
  writeRaster(template_spei[[1]], template_file, overwrite = TRUE)
template <- rast(template_file)

# ---- 2. Monthly FWI -> SPEI grid --------------------------------------------
# FWI (0.025 deg) is aggregated to the SPEI grid; SPEI is not interpolated.

fwi_tif <- file.path(path_out, "FWI_monthly_SPEIgrid.tif")

if (!file.exists(fwi_tif)) {
  message("Aggregating FWI to the SPEI grid...")
  fwi <- rast(path_fwi)
  tt  <- time(fwi)
  if (all(is.na(tt)))
    tt <- seq(as.Date("1961-01-01"), by = "month", length.out = nlyr(fwi))
  stopifnot(nlyr(fwi) == 780)
  names(fwi) <- format(tt, "%Y-%m")
  crs(fwi) <- "EPSG:4326"
  fwi <- crop(fwi, ext(template))
  resample(fwi, template, method = "average", filename = fwi_tif,
           overwrite = TRUE, wopt = list(gdal = "COMPRESS=LZW"))
  rm(fwi); gc()
}

# FWI dates, clipped to the common period (the file goes to 2025-12)
fwi_ym_all <- names(rast(fwi_tif))
keep_f  <- ym2idx(fwi_ym_all) >= PERIOD_START & ym2idx(fwi_ym_all) <= PERIOD_END
fwi_ym  <- fwi_ym_all[keep_f]
fwi_idx <- ym2idx(fwi_ym)
fwi_mon <- as.integer(substr(fwi_ym, 6, 7))
if (length(fwi_idx) != 780) stop("Unexpected FWI period length.")

# ---- 3. Common spatial mask -------------------------------------------------
# Cells with > 100 valid months in FWI and in every SPEI scale.

mask_file <- file.path(path_out, "common_mask.tif")

if (!file.exists(mask_file)) {
  message("Creating common spatial mask...")
  
  # Valid months per cell in the FWI (common period only)
  FWI_count <- app(!is.na(rast(fwi_tif)[[which(keep_f)]]), fun = sum,
                   filename = file.path(path_out, "FWI_valid_count.tif"),
                   overwrite = TRUE, wopt = list(gdal = "COMPRESS=LZW"))
  mask_new <- FWI_count > 100
  
  # Update the mask with each SPEI scale, one at a time
  for (s in scales_spei) {
    message("Checking SPEI scale: ", s)
    r <- read_spei(s)[[which(keep_sp)]]
    valid_count <- app(!is.na(r), fun = sum,
                       filename = file.path(path_out, paste0("SPEI", s, "_valid_count.tif")),
                       overwrite = TRUE, wopt = list(gdal = "COMPRESS=LZW"))
    mask_new <- mask_new & (valid_count > 100)
    rm(r, valid_count); gc()
  }
  
  writeRaster(mask_new, mask_file, overwrite = TRUE, datatype = "INT1U",
              gdal = c("COMPRESS=LZW"))
  rm(mask_new, FWI_count); gc()
}
COMMON_MASK <- rast(mask_file)

# ---- 4. Block-wise processing functions -------------------------------------

# Standardized anomaly by calendar month (removes the seasonal cycle).
# SPEI is already standardized by construction; this keeps the chain identical.
anom_z <- function(M, mon) {
  for (m in 1:12) {
    i  <- which(mon == m)
    X  <- M[, i, drop = FALSE]
    mu <- rowMeans(X, na.rm = TRUE)
    ss <- apply(X, 1, sd, na.rm = TRUE)
    ss[!is.finite(ss) | ss == 0] <- NA_real_
    M[, i] <- sweep(sweep(X, 1, mu, "-"), 1, ss, "/")
    rm(X, mu, ss)
  }
  M
}

# Vectorized linear detrending per row (NA-aware, closed-form OLS)
detrend_rows <- function(M, tt, min_n = 20) {
  ok <- !is.na(M)
  n  <- rowSums(ok)
  M0 <- M; M0[!ok] <- 0
  TT <- matrix(tt, nrow(M), ncol(M), byrow = TRUE); TT[!ok] <- 0
  st <- rowSums(TT); sy <- rowSums(M0)
  b  <- (rowSums(TT * M0) - st * sy / pmax(n, 1)) /
    (rowSums(TT * TT) - st^2 / pmax(n, 1))
  b[!is.finite(b)] <- NA_real_
  a  <- (sy - b * st) / pmax(n, 1)
  R  <- M - (a + b * matrix(tt, nrow(M), ncol(M), byrow = TRUE))
  R[n < min_n | !is.finite(b), ] <- NA_real_
  R
}

# Seasonal cycle removal -> (optional) linear detrend
process_series <- function(M, mon, idx, detrend = FALSE) {
  M <- anom_z(M, mon)
  if (detrend) M <- detrend_rows(M, idx)
  M
}

# Applies process_series() to a multi-layer raster in spatial blocks and writes
# the result to disk. A ".done" marker is written only after a successful run,
# so an incomplete TIFF from an interrupted run is never reused.
process_raster_blocks <- function(input, output, keep, mon, idx,
                                  detrend = FALSE, mask = NULL) {
  done_file <- paste0(output, ".done")
  if (file.exists(output) && file.exists(done_file)) {
    message("Already processed: ", basename(output))
    return(invisible(NULL))
  }
  if (file.exists(output))    unlink(output)
  if (file.exists(done_file)) unlink(done_file)
  message("Processing: ", basename(output))
  
  # Select the layers of the common period
  x <- if (inherits(input, "SpatRaster")) input[[which(keep)]] else rast(input)[[which(keep)]]
  if (nlyr(x) != length(mon) || nlyr(x) != length(idx))
    stop("Selected raster layers, mon and idx must have the same length.")
  
  # readStart() only opens the file for block reading (it returns no raster)
  readStart(x)
  if (!is.null(mask)) readStart(mask)
  on.exit({
    try(readStop(x), silent = TRUE)
    if (!is.null(mask)) try(readStop(mask), silent = TRUE)
  }, add = TRUE)
  
  # writeStart() opens the output; `out` stays the SpatRaster
  out <- rast(x)
  out_open <- FALSE; completed <- FALSE
  writeStart(out, filename = output, overwrite = TRUE,
             wopt = list(gdal = "COMPRESS=LZW"))
  out_open <- TRUE
  on.exit({   # on error: close and delete the incomplete output
    if (out_open && !completed) {
      try(writeStop(out), silent = TRUE)
      if (file.exists(output)) unlink(output)
    }
  }, add = TRUE)
  
  rows_per_block <- max(1, floor(BLOCK_CELLS / ncol(x)))
  
  for (row in seq(1, nrow(x), by = rows_per_block)) {
    nr <- min(rows_per_block, nrow(x) - row + 1)
    M  <- readValues(x, row = row, nrows = nr, mat = TRUE)
    
    # Cells outside the common mask are set to NA
    if (!is.null(mask)) {
      mk <- readValues(mask, row = row, nrows = nr, mat = FALSE)
      M[is.na(mk) | mk == 0, ] <- NA_real_
      rm(mk)
    }
    
    M <- process_series(M, mon, idx, detrend)
    
    # Values are written layer by layer (column-major order of the matrix)
    writeValues(out, as.vector(M), start = row, nrows = nr)
    rm(M)
    if (row %% (rows_per_block * 20) == 1) gc()
  }
  
  out <- writeStop(out)
  out_open <- FALSE; completed <- TRUE
  writeLines("completed", done_file)
  rm(out); gc()
  invisible(NULL)
}

# ---- 5. Process FWI and every SPEI scale ------------------------------------

FWI_processed_file <- file.path(path_out,
                                paste0("FWI_processed_detrend_", DETREND, ".tif"))
process_raster_blocks(fwi_tif, FWI_processed_file, keep_f, fwi_mon, fwi_idx,
                      DETREND, COMMON_MASK)

SPEI_processed_files <- setNames(
  file.path(path_out, paste0(layers_sp, "_processed_detrend_", DETREND, ".tif")),
  layers_sp)

for (j in seq_along(scales_spei)) {
  message("Processing SPEI scale: ", scales_spei[j])
  r <- read_spei(scales_spei[j])
  process_raster_blocks(r, SPEI_processed_files[j], keep_sp, sp_mon, sp_idx,
                        DETREND, COMMON_MASK)
  rm(r); gc()
}

# Disk-backed processed rasters (780 layers each, 1961-01 to 2025-12)
FWI_processed  <- rast(FWI_processed_file)
SPEI_processed <- setNames(lapply(SPEI_processed_files, rast), layers_sp)
rm(template_spei); gc()

# ---- 6. Correlation functions -----------------------------------------------

# Row-wise Pearson correlation (NA-aware) with p-value
cor_rows <- function(X, Y, min_n = 20) {
  ok <- !is.na(X) & !is.na(Y)
  X[!ok] <- 0; Y[!ok] <- 0
  n  <- rowSums(ok)
  sx <- rowSums(X); sy <- rowSums(Y)
  xx <- rowSums(X * X) - sx^2 / pmax(n, 1)
  yy <- rowSums(Y * Y) - sy^2 / pmax(n, 1)
  xy <- rowSums(X * Y) - sx * sy / pmax(n, 1)
  den <- sqrt(pmax(xx, 0) * pmax(yy, 0))
  r   <- xy / den
  r[den == 0 | n < min_n] <- NA_real_
  tval <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-15))
  p    <- 2 * pt(-abs(tval), df = pmax(n - 2, 1))
  p[n < min_n | is.na(r)] <- NA_real_
  list(r = r, p = p, n = n)
}

# Cell-wise correlation of SPEI(t - lag) vs FWI(t) for the selected target
# months, computed in blocks. Returns a 3-layer SpatRaster (r, p, n) saved to
# `output`. Pairs without a predictor value at t - lag are dropped.
lag_cor <- function(SPa, FWIa, lag, target_months = 1:12,
                    mask = COMMON_MASK, output) {
  tc <- which(fwi_mon %in% target_months)
  pc <- match(fwi_idx[tc] - lag, sp_idx)
  valid <- !is.na(pc)
  tc <- tc[valid]; pc <- pc[valid]
  if (length(tc) < 20) stop("Not enough temporal pairs.")
  
  done_file <- paste0(output, ".done")
  if (file.exists(output) && file.exists(done_file)) {
    message("Already calculated: ", basename(output))
    return(rast(output))
  }
  if (file.exists(output))    unlink(output)
  if (file.exists(done_file)) unlink(done_file)
  
  # Accept file paths or SpatRasters. Do NOT call rast() on a SpatRaster:
  # it returns an EMPTY copy (geometry only, no values).
  if (is.character(SPa))  SPa  <- rast(SPa)
  if (is.character(FWIa)) FWIa <- rast(FWIa)
  if (nlyr(SPa) != length(sp_idx) || nlyr(FWIa) != length(fwi_idx))
    stop("The SPEI/FWI rasters do not match their time-index vectors.")
  
  readStart(SPa); readStart(FWIa); readStart(mask)
  on.exit({
    try(readStop(SPa), silent = TRUE)
    try(readStop(FWIa), silent = TRUE)
    try(readStop(mask), silent = TRUE)
  }, add = TRUE)
  
  out <- rast(template, nlyrs = 3)
  names(out) <- c("r", "p", "n")
  out_open <- FALSE; completed <- FALSE
  writeStart(out, filename = output, overwrite = TRUE,
             wopt = list(gdal = "COMPRESS=LZW"))
  out_open <- TRUE
  on.exit({
    if (out_open && !completed) {
      try(writeStop(out), silent = TRUE)
      if (file.exists(output)) unlink(output)
    }
  }, add = TRUE)
  
  rows_per_block <- max(1, floor(BLOCK_CELLS / ncol(SPa)))
  
  for (row in seq(1, nrow(SPa), by = rows_per_block)) {
    nr <- min(rows_per_block, nrow(SPa) - row + 1)
    X  <- readValues(SPa,  row = row, nrows = nr, mat = TRUE)
    Y  <- readValues(FWIa, row = row, nrows = nr, mat = TRUE)
    mk <- readValues(mask, row = row, nrows = nr, mat = FALSE)
    
    res <- cor_rows(X[, pc, drop = FALSE], Y[, tc, drop = FALSE])
    
    outside <- is.na(mk) | mk == 0
    res$r[outside] <- NA_real_; res$p[outside] <- NA_real_; res$n[outside] <- NA_real_
    
    # Layer order in the file: r, then p, then n
    writeValues(out, as.vector(cbind(res$r, res$p, res$n)), start = row, nrows = nr)
    rm(X, Y, mk, res, outside)
    if (row %% (rows_per_block * 20) == 1) gc()
  }
  
  out <- writeStop(out)
  out_open <- FALSE; completed <- TRUE
  writeLines("completed", done_file)
  rm(out); gc()
  rast(output)
}

# Correlation of two spatial-mean series (same lag logic as lag_cor)
lag_cor_series <- function(SP_series, FWI_series, lag,
                           target_months = 1:12, min_n = 20) {
  tc <- which(fwi_mon %in% target_months)
  pc <- match(fwi_idx[tc] - lag, sp_idx)
  valid <- !is.na(pc)
  tc <- tc[valid]; pc <- pc[valid]
  x <- SP_series[pc]; y <- FWI_series[tc]
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < min_n || sd(x) == 0 || sd(y) == 0)
    return(list(r = NA_real_, p = NA_real_, n = n))
  test <- cor.test(x, y, method = "pearson")
  list(r = unname(test$estimate), p = test$p.value, n = n)
}

# Spatial mean of every layer of a processed raster (one value per month)
spatial_mean_series <- function(x)
  as.numeric(global(x, fun = "mean", na.rm = TRUE)[, 1])

# Map of r (only p < alpha) for a set of lags; res_list holds r/p/n rasters
plot_lag_maps <- function(res_list, title, file, alpha = 0.05) {
  png(file, width = 1800, height = 1000, res = 150)
  old_par <- par(mfrow = c(2, 4), mar = c(2, 2, 3, 4))
  on.exit({ par(old_par); dev.off() }, add = TRUE)
  for (k in names(res_list)) {
    rr <- res_list[[k]]
    plot(ifel(rr[["p"]] < alpha, rr[["r"]], NA),
         range = c(-1, 1), col = hcl.colors(100, "RdBu"),
         main = paste0(title, " | lag ", k))
  }
}
