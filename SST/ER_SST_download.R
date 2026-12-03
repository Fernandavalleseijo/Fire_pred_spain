
# ============================================================
# NOAA ERSST v6: Download monthly NetCDF files
# Starting: January 1960
# Ending: Latest available month on NOAA server
# ============================================================

# 1. NOAA directory
base_url <- paste0(
  "https://www.ncei.noaa.gov/data/",
  "sea-surface-temperature-extended-reconstructed/",
  "v6/access/"
)

# 2. Local directory to save the data
output_dir <- "NOAA_ERSST_v6"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 3. Read NOAA directory listing
listing <- readLines(base_url, warn = FALSE)

# 4. Extract all available NetCDF filenames
files <- unique(unlist(
  regmatches(
    listing,
    gregexpr(
      "ersst\\.v6\\.[0-9]{6}\\.nc",
      listing
    )
  )
))

# 5. Keep files starting from January 1960
files <- sort(unique(files))
files <- files[as.integer(
  sub("ersst\\.v6\\.", "", sub("\\.nc$", "", files))
) >= 196001]

# 6. Stop if no files are found
if (length(files) == 0) {
  stop("No ERSST files found. Check NOAA directory access.")
}

cat("Number of files found:", length(files), "\n")
cat("First file:", files[1], "\n")
cat("Last file:", tail(files, 1), "\n\n")

# 7. Download files sequentially
for (i in seq_along(files)) {
  
  filename <- files[i]
  
  file_url <- paste0(base_url, filename)
  
  destination <- file.path(output_dir, filename)
  
  # Skip files already downloaded
  if (file.exists(destination) &&
      file.info(destination)$size > 0) {
    
    cat("[", i, "/", length(files),
        "] Already downloaded:", filename, "\n")
    
    next
  }
  
  cat("[", i, "/", length(files),
      "] Downloading:", filename, "\n")
  
  # Download to temporary file
  temp_file <- paste0(destination, ".part")
  
  success <- FALSE
  
  # Retry up to 3 times
  for (attempt in 1:3) {
    
    status <- tryCatch(
      utils::download.file(
        url = file_url,
        destfile = temp_file,
        mode = "wb",
        method = "libcurl",
        quiet = TRUE
      ),
      error = function(e) 1
    )
    
    if (status == 0 &&
        file.exists(temp_file) &&
        file.info(temp_file)$size > 0) {
      
      file.rename(temp_file, destination)
      success <- TRUE
      break
    }
    
    if (file.exists(temp_file)) {
      unlink(temp_file)
    }
    
    Sys.sleep(2)
  }
  
  if (success) {
    cat("   SUCCESS\n")
  } else {
    cat("   FAILED:", filename, "\n")
  }
  
}

cat("\n====================================\n")
cat("DOWNLOAD PROCESS FINISHED\n")
cat("Files stored in:", output_dir, "\n")
cat("====================================\n")
