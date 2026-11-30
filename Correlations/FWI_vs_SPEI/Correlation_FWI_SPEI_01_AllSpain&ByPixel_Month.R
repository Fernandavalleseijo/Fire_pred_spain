# =============================================================================
# Lagged correlations (0-6 months): SPEI (scales 1, 3, 6, 12, 24, 36) vs FWI,
# all months. Lag k means: SPEI in month t-k vs FWI in month t.
# Note: SPEI-S at month t-k integrates the S months ending at t-k.
# =============================================================================

# Path to Correlation_FWI_SPEI_00_prep_functions.R
source("~/Correlation_FWI_SPEI_00_prep_functions.R")

library(ggplot2)

LAGS  <- 0:6
ALPHA <- 0.05
tag   <- paste0("detrend", DETREND)   # keeps cached results of different settings apart

# Spatial-mean series of the processed anomalies (one value per month)
FWI_s <- spatial_mean_series(FWI_processed)
SP_s  <- lapply(SPEI_processed, spatial_mean_series)

tab_all   <- list()
tab_month <- list()

for (l in layers_sp) {
  message("Processing ", l)
  res_maps <- list()
  
  for (k in LAGS) {
    message("  Lag ", k)
    
    # (a) Maps: per-cell correlation (layers r, p, n), all months pooled
    rs <- lag_cor(SPEI_processed[[l]], FWI_processed, k, 1:12,
                  output = file.path(path_out,
                                     sprintf("cor_all_%s_lag%d_%s.tif", l, k, tag)))
    res_maps[[as.character(k)]] <- rs
    writeRaster(rs[["r"]], file.path(path_out, sprintf("r_all_%s_lag%d.tif", l, k)),
                overwrite = TRUE)
    
    # (b) Spatial-mean series, all months pooled
    ra <- lag_cor_series(SP_s[[l]], FWI_s, k, 1:12)
    tab_all[[length(tab_all) + 1]] <- data.frame(
      layer = l, lag = k, r = ra$r, p = ra$p, n = ra$n,
      frac_cells_sig = global(rs[["p"]] < ALPHA, "mean", na.rm = TRUE)[1, 1],
      r_median_cells = median(values(rs[["r"]], mat = FALSE), na.rm = TRUE))
    
    # (c) Spatial-mean series, by target month of the FWI
    for (m in 1:12) {
      res_m <- lag_cor_series(SP_s[[l]], FWI_s, k, m)
      tab_month[[length(tab_month) + 1]] <- data.frame(
        layer = l, lag = k, target_month = m,
        r = res_m$r, p = res_m$p, n = res_m$n)
    }
  }
  plot_lag_maps(res_maps, paste0("r(", l, ", FWI) all months"),
                file.path(path_out, paste0("maps_all_", l, ".png")), ALPHA)
  rm(res_maps); gc()
}

tab_all   <- do.call(rbind, tab_all)
tab_month <- do.call(rbind, tab_month)
write.csv(tab_all,   file.path(path_out, "corr_all_months_spatialmean.csv"),
          row.names = FALSE)
write.csv(tab_month, file.path(path_out, "corr_by_target_month_spatialmean.csv"),
          row.names = FALSE)

# ---- Heatmaps: target month x lag, one panel per SPEI scale -----------------
tab_month$target_month <- factor(tab_month$target_month, levels = 1:12,
                                 labels = month.abb)
tab_month$layer <- factor(tab_month$layer, levels = layers_sp)
g <- ggplot(tab_month, aes(factor(lag), target_month, fill = r)) +
  geom_tile() +
  geom_text(aes(label = ifelse(p < ALPHA, "*", "")), size = 5) +
  scale_fill_gradientn(colours = hcl.colors(100, "RdBu"), limits = c(-1, 1)) +
  facet_wrap(~ layer) +
  labs(x = "Lag (months; SPEI leads FWI)", y = "FWI month",
       fill = "r",
       title = "Correlation between SPEI and FWI (Spain mean, anomalies)",
       caption = "* p < 0.05") +
  theme_bw(base_family = "serif")
ggsave(file.path(path_out, "heatmap_all_months.png"), g,
       width = 11, height = 7, dpi = 150)

print(subset(tab_all, select = c(layer, lag, r, p, frac_cells_sig)))
