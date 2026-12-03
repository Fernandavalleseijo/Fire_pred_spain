# =============================================================================
# Monthly regional means of SST and SST anomaly (NOAA ERSST v6) for the
# North Atlantic regions. R equivalent of NOAA_SST_NorthAtlantic.py, but reading
# one monthly .nc file per month (ERSST v6) instead of daily OISST.
#
# Output: CSV with columns
#   date | SST <region> ... | Anomalía SST <region> ...
# (date as dd/mm/YYYY, day 1 of each month)
#
# Required package: install.packages("terra")
# =============================================================================

library(terra)

# ---- Parameters (EDIT) --------------------------------------------------------
path_in     <- path.expand("") # Path to SST .nc data
start_month <- "1960-01"       # YYYY-MM
end_month   <- "2026-10"       # YYYY-MM
output_csv  <- file.path(dirname(path_in),
                         sprintf("ERSSTv6_NorthAtlantic_%s_to_%s.csv",
                                 start_month, end_month))

var_sst     <- "sst"             # SST variable name in the .nc files
var_anom    <- "ssta"            # NOAA anomaly variable (used only if use_file_anom = TRUE)
use_file_anom <- FALSE           # FALSE: compute anomalies with clim_period (recommended
#        to compare with FWI); TRUE: use NOAA's own 'ssta'
clim_period <- c(1961, 2025)     # baseline period for anomalies (same period as the FWI)

# Column-name prefixes (identical to the Python output; change if needed)
label_sst   <- "SST "
label_anom  <- "Anomalía SST "

# Bounds: (min lat, max lat, min lon, max lon). Longitudes in 0-360.
# If min lon > max lon, the box crosses the Greenwich meridian.
REGIONS <- list(
  "Ossó NW" = c(42, 52, 308, 320),   # 52°W-40°W
  "Ossó SE" = c(35, 42, 325, 340),   # 35°W-20°W
  "Krüger"  = c(45, 60, 320, 345)    # 40°W-15°W
)

# ---- 1. File list and dates ---------------------------------------------------
files <- list.files(path_in, pattern = "[0-9]{6}\\.nc$", full.names = TRUE)
stopifnot(length(files) > 0)
ym    <- sub(".*([0-9]{6})\\.nc$", "\\1", basename(files))   # YYYYMM from file name
dates <- as.Date(paste0(ym, "01"), format = "%Y%m%d")

keep  <- dates >= as.Date(paste0(start_month, "-01")) &
  dates <= as.Date(paste0(end_month, "-01"))
files <- files[keep]; dates <- dates[keep]
o     <- order(dates); files <- files[o]; dates <- dates[o]

expected <- seq(as.Date(paste0(start_month, "-01")),
                as.Date(paste0(end_month, "-01")), by = "month")
if (!identical(dates, expected)) {
  stop("Missing or extra months. Missing: ",
       paste(format(setdiff(expected, dates), "%Y-%m"), collapse = ", "))
}
message("Files to process: ", length(files))

# ---- 2. Functions -------------------------------------------------------------
read_field <- function(f, v) {
  r <- rast(f, subds = v)
  x <- as.vector(values(r[[1]]))
  x[!is.na(x) & abs(x) > 100] <- NA      # fill values
  x
}

weighted_mean <- function(x, w) {
  ok <- !is.na(x)
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# ---- 3. Grid and region weights ----------------------------------------------
r0  <- rast(files[1], subds = var_sst)[[1]]
xy  <- xyFromCell(r0, seq_len(ncell(r0)))
lon <- xy[, 1] %% 360                    # to 0-360
lat <- xy[, 2]
message(sprintf("Grid: %d x %d cells, resolution %.3f° x %.3f°",
                ncol(r0), nrow(r0), res(r0)[1], res(r0)[2]))

region_weights <- lapply(REGIONS, function(b) {
  in_lon <- if (b[3] <= b[4]) (lon >= b[3] & lon <= b[4]) else (lon >= b[3] | lon <= b[4])
  in_box <- lat >= b[1] & lat <= b[2] & in_lon
  in_box * cos(lat * pi / 180)           # cosine-of-latitude area weights
})

# Check: number of valid (ocean) cells in each region
sst0 <- read_field(files[1], var_sst)
for (nm in names(REGIONS)) {
  message(sprintf("  %-12s cells with data: %d", nm,
                  sum(region_weights[[nm]] > 0 & !is.na(sst0))))
}

# Does the anomaly variable exist?
has_anom <- use_file_anom &&
  !inherits(try(suppressWarnings(rast(files[1], subds = var_anom)),
                silent = TRUE), "try-error")
message(if (has_anom) paste0("Using the '", var_anom, "' variable from the files.")
        else paste0("Anomalies computed as regional SST minus the monthly climatology ",
                    clim_period[1], "-", clim_period[2], "."))

# ---- 4. Regional means, month by month ---------------------------------------
n  <- length(files)
sst_mat  <- matrix(NA_real_, n, length(REGIONS), dimnames = list(NULL, names(REGIONS)))
anom_mat <- sst_mat

for (i in seq_len(n)) {
  x <- read_field(files[i], var_sst)
  if (length(x) != length(lon)) stop("Grid changes in file: ", basename(files[i]))
  xa <- if (has_anom) read_field(files[i], var_anom) else NULL
  for (nm in names(REGIONS)) {
    w <- region_weights[[nm]]
    sst_mat[i, nm] <- weighted_mean(x, w)
    if (has_anom) anom_mat[i, nm] <- weighted_mean(xa, w)
  }
  if (i %% 12 == 0 || i == n) message("Processed ", i, "/", n, " months")
}

# Anomaly = regional SST minus its monthly climatology over clim_period
if (!has_anom) {
  yr <- as.integer(format(dates, "%Y")); mo <- as.integer(format(dates, "%m"))
  in_clim <- yr >= clim_period[1] & yr <= clim_period[2]
  if (!any(in_clim)) in_clim <- rep(TRUE, n)
  for (nm in names(REGIONS)) {
    clim <- tapply(sst_mat[in_clim, nm], mo[in_clim], mean, na.rm = TRUE)
    anom_mat[, nm] <- sst_mat[, nm] - clim[as.character(mo)]
  }
}

# ---- 5. Output table (same layout as the Python script) ----------------------
table <- data.frame(date = format(dates, "%d/%m/%Y"), check.names = FALSE)
for (nm in names(REGIONS)) table[[paste0(label_sst,  nm)]] <- sst_mat[, nm]
for (nm in names(REGIONS)) table[[paste0(label_anom, nm)]] <- anom_mat[, nm]

dir.create(dirname(output_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(table, output_csv, row.names = FALSE, fileEncoding = "UTF-8")
message("Saved ", nrow(table), " monthly rows to ", output_csv)
