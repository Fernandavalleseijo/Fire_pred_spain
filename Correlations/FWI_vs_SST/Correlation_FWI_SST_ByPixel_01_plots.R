# =============================================================================
# Plots of pixel-wise monthly FWI vs regional SST correlations (Spain)
# Input : RDS files created by Correlation_FWI_SST_ByPixel_00.R
#         (SpatRaster with layers r, p, n, r_FDR05)
# Output: PNG figures saved in a "Figures" sub-folder
# =============================================================================
#
# WHAT THIS SCRIPT DOES
#   1. Finds all the RDS maps in the correlation output folder and detects
#      which SST series and lags are available.
#   2. For each SST series, makes ONE figure with the pooled maps (all target
#      months together), one panel per lag (0 to max_lag).
#   3. For each SST series and lag, makes ONE figure with 12 panels, one per
#      target month of the FWI (Jan ... Dec). Skipped if make_target_month_figs = FALSE.
#
# HOW TO READ THE MAPS
#   - Colour = Spearman correlation r (blue = negative, red = positive).
#   - Pixels with FULL colour: significant after the FDR correction (r_FDR05).
#   - Pixels FADED (covered by a semi-transparent white layer): r computed, but
#     NOT significant after the FDR correction.
#   - Grey/empty pixels: no correlation (sea, or fewer than min_pairs pairs).
#
# FILE NAMES EXPECTED (created by the correlation script)
#   sst_monthly_<index>_lag<k>_allMonths.rds
#   sst_monthly_<index>_lag<k>_targetMonth<MM>.rds
# =============================================================================

# ------------------------------------------------------------------------------
# 0) Libraries, paths and parameters
# ------------------------------------------------------------------------------
library(terra)   # read and plot the SpatRaster maps

# ------------------------------- USER SETTINGS -------------------------------

# Folder with the RDS maps (same as out_dir of the correlation script)
in_dir   <- ""
# Folder where the figures are saved (created if it does not exist)
plot_dir <- file.path(in_dir, "Figures")

# Prefix of the RDS file names (set by the correlation script)
file_prefix <- "sst_monthly_"

# Which SST series / lags to plot. NULL = all the ones found in in_dir.
# Names must match the file names (e.g. "ERSST_MED_Sole", "OISST_NATL_Kruger").
indices_to_plot <- NULL
lags_to_plot    <- NULL      # e.g. 0:3

# Colour scale: symmetric around 0, values beyond +-lim take the extreme colour.
# Pooled maps usually have weaker correlations than month-specific maps.
lim_all   <- 0.4   # pooled maps (all target months)
lim_month <- 0.6   # month-specific maps

# TRUE: also make the 12-month figure for every SST series and lag
make_target_month_figs <- TRUE

# Figure quality
fig_res <- 200     # dpi


# ------------------------------------------------------------------------------
# 1) Palette and (optional) country borders
# ------------------------------------------------------------------------------

# Diverging palette: blue (negative) - white (0) - red (positive)
pal <- colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7",
                          "#EF8A62", "#B2182B"))(100)

# Borders are drawn only if the package rnaturalearth is installed.
# If not, the maps are still produced, just without coastlines.
borders <- NULL
if (requireNamespace("rnaturalearth", quietly = TRUE)) {
  borders <- tryCatch(
    vect(rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")),
    error = function(e) NULL
  )
}

dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2) Detect available SST series and lags from the file names
# ------------------------------------------------------------------------------

rds_files <- list.files(in_dir, pattern = paste0("^", file_prefix, ".*\\.rds$"))
if (length(rds_files) == 0) stop("No ", file_prefix, "*.rds files found in: ", in_dir)

# Series name = text between the prefix and "_lag<k>"
idx_found <- unique(sub(paste0("^", file_prefix, "(.*)_lag[0-9]+_.*\\.rds$"),
                        "\\1", rds_files))
# Lag = number after "_lag"
lag_found <- sort(unique(as.integer(
  sub(paste0("^", file_prefix, ".*_lag([0-9]+)_.*\\.rds$"), "\\1", rds_files))))

if (is.null(indices_to_plot)) indices_to_plot <- idx_found
if (is.null(lags_to_plot))    lags_to_plot    <- lag_found

message("SST series found: ", paste(idx_found, collapse = ", "))
message("Lags found: ", paste(lag_found, collapse = ", "))

# --------------------------- HELPER FUNCTIONS -------------------------------

# Read one RDS map. Returns NULL if the file does not exist.
#   tag : file name without extension
read_maps <- function(tag) {
  f <- file.path(in_dir, paste0(tag, ".rds"))
  if (!file.exists(f)) return(NULL)
  x <- readRDS(f)
  # A raster saved in "packed" form must be unpacked before use
  if (inherits(x, "PackedSpatRaster")) x <- unwrap(x)
  x
}

# Draw ONE map panel in the current plotting device.
#   maps : SpatRaster with layers r, p, n, r_FDR05
#   main : panel title
#   lim  : the colour scale goes from -lim to +lim
plot_panel <- function(maps, main, lim) {
  # Clamp r to the colour range so extreme values keep the extreme colour
  r    <- clamp(maps[["r"]], lower = -lim, upper = lim, values = TRUE)
  rsig <- maps[["r_FDR05"]]
  
  # Base map: r of every pixel with a valid correlation
  plot(r, col = pal, range = c(-lim, lim), main = main,
       cex.main = 1.1, axes = FALSE)
  
  # Fade the NON-significant pixels: valid r but r_FDR05 is NA.
  # Significant pixels keep their full colour.
  nonsig <- ifel(is.na(rsig) & !is.na(maps[["r"]]), 1, NA)
  if (global(nonsig, "notNA")[1, 1] > 0) {
    plot(nonsig, col = adjustcolor("white", alpha.f = 0.65),
         add = TRUE, legend = FALSE)
  }
  
  # Country borders / coastline (only the part inside the map extent)
  if (!is.null(borders)) {
    lines(crop(borders, ext(r)), col = "grey20", lwd = 0.6)
  }
}

# Open a PNG device with the standard resolution
#   file   : output file name (inside plot_dir)
#   width, height : size in pixels
open_png <- function(file, width, height) {
  png(file.path(plot_dir, file), width = width, height = height, res = fig_res)
}

# ------------------------------------------------------------------------------
# 3) Figure type A: pooled maps (all target months), one panel per lag
# ------------------------------------------------------------------------------
for (ind in indices_to_plot) {
  message("Figure A (pooled) - SST series: ", ind)
  
  open_png(paste0("map_", ind, "_allMonths_by_lag.png"),
           width = 4000, height = 2200)
  # 2 rows x 4 columns = up to 8 panels (lags 0-6 use 7); outer margin on top
  # is reserved for the main title
  par(mfrow = c(2, 4), oma = c(0, 0, 3, 0))
  
  for (lag_m in lags_to_plot) {
    maps <- read_maps(paste0(file_prefix, ind, "_lag", lag_m, "_allMonths"))
    if (is.null(maps)) next
    plot_panel(maps, main = paste0("Lag ", lag_m, " months"), lim = lim_all)
  }
  
  mtext(paste0(ind, " SST vs FWI - Spearman r, all months pooled (1961-2025)"),
        outer = TRUE, cex = 1.4, font = 2)
  dev.off()
}

# ------------------------------------------------------------------------------
# 4) Figure type B: 12 target-month panels, one figure per SST series and lag
# ------------------------------------------------------------------------------
if (make_target_month_figs) {
  for (ind in indices_to_plot) {
    for (lag_m in lags_to_plot) {
      message("Figure B (by month) - SST series: ", ind, " | lag: ", lag_m)
      
      open_png(paste0("map_", ind, "_lag", lag_m, "_by_targetMonth.png"),
               width = 4000, height = 3000)
      # 3 rows x 4 columns = 12 months
      par(mfrow = c(3, 4), oma = c(0, 0, 3, 0))
      
      for (target_month in 1:12) {
        tag <- paste0(file_prefix, ind, "_lag", lag_m,
                      "_targetMonth", sprintf("%02d", target_month))
        maps <- read_maps(tag)
        if (is.null(maps)) next
        plot_panel(maps, main = month.name[target_month], lim = lim_month)
      }
      
      # lag = k means: SST at month t vs FWI at month t + k
      mtext(paste0(ind, " SST (leads by ", lag_m, " months) vs FWI - ",
                   "Spearman r by target month"),
            outer = TRUE, cex = 1.4, font = 2)
      dev.off()
    }
  }
}

message("Finished. Figures saved in: ", plot_dir)
