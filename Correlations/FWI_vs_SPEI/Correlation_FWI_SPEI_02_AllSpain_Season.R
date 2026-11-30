# =============================================================================
# Lagged correlations (0-6 months): SPEI (scales 1, 3, 6, 12, 24, 36) vs FWI,
# Jun-Sep. Lag k means: SPEI in month t-k vs FWI in month t.
# =============================================================================

# Path to Correlation_FWI_SPEI_00_prep_functions.R
source("~/Correlation_FWI_SPEI_00_prep_functions.R")

library(ggplot2)

LAGS  <- 0:6
JJAS  <- 6:9
ALPHA <- 0.05
tag   <- paste0("detrend", DETREND)   # keeps cached results of different settings apart

# Spatial-mean series of the processed anomalies (one value per month)
FWI_s <- spatial_mean_series(FWI_processed)
SP_s  <- lapply(SPEI_processed, spatial_mean_series)

tab <- list()
for (l in layers_sp) {
  message("Processing ", l)
  res_maps <- list()
  
  for (k in LAGS) {
    message("  Lag ", k)
    
    # Maps: per-cell correlation (layers r, p, n), pooled Jun-Sep
    rs <- lag_cor(SPEI_processed[[l]], FWI_processed, k, JJAS,
                  output = file.path(path_out,
                                     sprintf("cor_JJAS_%s_lag%d_%s.tif", l, k, tag)))
    res_maps[[as.character(k)]] <- rs
    writeRaster(rs[["r"]], file.path(path_out, sprintf("r_JJAS_%s_lag%d.tif", l, k)),
                overwrite = TRUE)
    frac_sig <- global(rs[["p"]] < ALPHA, "mean", na.rm = TRUE)[1, 1]
    
    # Spatial-mean series: pooled Jun-Sep and each month separately
    for (m in list("JJAS", 6, 7, 8, 9)) {
      target_months <- if (identical(m, "JJAS")) JJAS else m
      res_m <- lag_cor_series(SP_s[[l]], FWI_s, k, target_months)
      tab[[length(tab) + 1]] <- data.frame(
        layer = l, lag = k, target = as.character(m),
        r = res_m$r, p = res_m$p, n = res_m$n,
        sp_month_for_Jun = ((6 - k - 1) %% 12) + 1,  # SPEI month preceding June
        frac_cells_sig = if (identical(m, "JJAS")) frac_sig else NA_real_)
    }
  }
  plot_lag_maps(res_maps, paste0("r(", l, ", FWI JJAS)"),
                file.path(path_out, paste0("maps_JJAS_", l, ".png")), ALPHA)
  rm(res_maps); gc()
}

tab <- do.call(rbind, tab)
write.csv(tab, file.path(path_out, "corr_JJAS_spatialmean.csv"), row.names = FALSE)

# ---- Heatmap: target (JJAS, Jun..Sep) x lag, one panel per SPEI scale -------
tab$target <- factor(tab$target, levels = c("JJAS", "6", "7", "8", "9"),
                     labels = c("JJAS", "Jun", "Jul", "Aug", "Sep"))
tab$layer  <- factor(tab$layer, levels = layers_sp)
g <- ggplot(tab, aes(factor(lag), target, fill = r)) +
  geom_tile() +
  geom_text(aes(label = ifelse(p < ALPHA, "*", "")), size = 5) +
  scale_fill_gradientn(colours = hcl.colors(100, "RdBu"), limits = c(-1, 1)) +
  facet_wrap(~ layer) +
  labs(x = "Lag (months; SPEI leads FWI)", y = "Target FWI",
       fill = "r",
       title = "Correlation between SPEI and summer FWI (Spain mean)",
       caption = "* p < 0.05") +
  theme_bw(base_family = "serif")
ggsave(file.path(path_out, "heatmap_JJAS.png"), g,
       width = 11, height = 6, dpi = 150)

print(subset(tab, target == "JJAS", select = c(layer, lag, r, p, frac_cells_sig)))
