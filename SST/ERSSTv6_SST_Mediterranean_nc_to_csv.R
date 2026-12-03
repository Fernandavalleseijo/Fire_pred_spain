# =============================================================================
# Monthly regional means of SST and SST anomaly (NOAA ERSST v6) for the
# Mediterranean regions. R equivalent of NOAA_SST_Mediterranean.py, but reading
# one monthly .nc file per month (ERSST v6) instead of daily OISST.
#
# Longitude/latitude are read directly from the NetCDF coordinate variables
# (ncdf4), so the script does not depend on GDAL geotransforms.
#
# Output: CSV with columns
#   date | SST <region> ... | Anomalía SST <region> ...
# (date as dd/mm/YYYY, day 1 of each month)
#
# Required package: install.packages("ncdf4")
# =============================================================================

library(ncdf4)

# ---- Parameters (EDIT) --------------------------------------------------------
path_in     <- path.expand("") # Path to ERSSTv6 data .nc files
start_month <- "1960-01"       # YYYY-MM
end_month   <- "2026-10"       # YYYY-MM
output_csv  <- file.path(dirname(path_in),
                         sprintf("ERSSTv6_Mediterranean_%s_to_%s.csv",
                                 start_month, end_month))

var_sst       <- "sst"        # SST variable name in the .nc files
var_anom      <- "ssta"       # NOAA anomaly variable (used only if use_file_anom = TRUE)
use_file_anom <- FALSE        # FALSE: compute anomalies with clim_period (recommended
#        to compare with FWI); TRUE: use NOAA's own 'ssta'
clim_period   <- c(1961, 2025)  # baseline period for anomalies (same period as the FWI)

# Column-name prefixes (identical to the Python output; change if needed)
label_sst   <- "SST "
label_anom  <- "Anomalía SST "

# Bounds: (min lat, max lat, min lon, max lon). Longitudes in 0-360.
# If min lon > max lon, the box crosses the Greenwich meridian.
REGIONS <- list(
  "Sole"        = c(36, 44, 355, 10),     # 5°W-10°E
  "Campos"      = c(33, 45, 350, 25),     # 10°W-25°E
  "Pastor WMED" = c(30, 45, 354.4, 10),   # Gibraltar-10°E
  "Pastor CMED" = c(30, 45, 10, 22),      # 10°E-22°E
  "Pastor EMED" = c(30, 41, 22, 36)       # 22°E-36°E, north to Istanbul
)

lon_names <- c("lon", "longitude", "X")
lat_names <- c("lat", "latitude", "Y")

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
# Read a coordinate vector (first matching name among candidates)
get_coord <- function(nc, candidates) {
  nm <- intersect(candidates, c(names(nc$dim), names(nc$var)))[1]
  if (is.na(nm)) stop("Coordinate not found. Tried: ", paste(candidates, collapse = ", "))
  as.vector(ncvar_get(nc, nm))
}

# Read one variable as a vector ordered with longitude varying fastest
# (same order as expand.grid(lon, lat)). Fill values -> NA.
read_field <- function(f, v) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  if (!(v %in% names(nc$var))) stop("Variable '", v, "' not in ", basename(f))
  x <- ncvar_get(nc, v)                       # singleton dims (lev, time) are dropped
  dims_v <- Filter(function(d) d$len > 1, nc$var[[v]]$dim)
  dnames <- vapply(dims_v, function(d) d$name, character(1))
  if (length(dnames) != 2) stop("Expected a 2D (lon, lat) field in ", basename(f))
  if (dnames[1] %in% lat_names) x <- t(x)     # make it [lon, lat]
  x <- as.vector(x)
  x[!is.na(x) & abs(x) > 100] <- NA           # fill values
  x
}

weighted_mean <- function(x, w) {
  ok <- !is.na(x)
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# ---- 3. Grid and region weights ----------------------------------------------
nc0   <- nc_open(files[1])
lon_v <- get_coord(nc0, lon_names)
lat_v <- get_coord(nc0, lat_names)
has_anom <- use_file_anom && (var_anom %in% names(nc0$var))
nc_close(nc0)

grid <- expand.grid(lon = lon_v, lat = lat_v)   # lon varies fastest
lon  <- grid$lon %% 360                         # to 0-360
lat  <- grid$lat
message(sprintf("Grid: %d lon x %d lat cells; lon %.3f to %.3f, lat %.3f to %.3f; step %.3f° x %.3f°",
                length(lon_v), length(lat_v), min(lon_v), max(lon_v),
                min(lat_v), max(lat_v),
                abs(diff(lon_v))[1], abs(diff(lat_v))[1]))

region_weights <- lapply(REGIONS, function(b) {
  in_lon <- if (b[3] <= b[4]) (lon >= b[3] & lon <= b[4]) else (lon >= b[3] | lon <= b[4])
  in_box <- lat >= b[1] & lat <= b[2] & in_lon
  in_box * cos(lat * pi / 180)                  # cosine-of-latitude area weights
})

# Check: number of valid (ocean) cells in each region
sst0 <- read_field(files[1], var_sst)
if (length(sst0) != length(lon)) stop("Field size does not match the lon/lat grid.")
for (nm in names(REGIONS)) {
  message(sprintf("  %-12s cells with data: %d", nm,
                  sum(region_weights[[nm]] > 0 & !is.na(sst0))))
}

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
