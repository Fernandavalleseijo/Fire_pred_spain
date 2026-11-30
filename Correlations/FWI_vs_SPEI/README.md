# Lagged Correlation Analysis between SPEI and FWI in Spain

This repository contains the **R** workflow to evaluate the temporal and spatial relationship between the **Standardized Precipitation-Evapotranspiration Index (SPEI)** across multiple timescales and the **Fire Weather Index (FWI)** in peninsular Spain for the **1961–2025** period.

The code is optimized for memory-efficient processing, operating in spatial blocks and caching intermediate results to disk using the `terra` package.

## Overview

The main objective is to analyze how antecedent drought conditions (at month $t - k$, with lags $k \in [0, 6]$ months) influence fire weather danger in a target month $t$.

* **Evaluated SPEI timescales:** 1, 3, 6, 12, 24, and 36 months (accumulation).
* **Spatial resolution:** 2.5 km grid (both, monthly FWI and SPEI data).
* **Common analysis period:** January 1961 to December 2025 (780 months).
* **Statistical preprocessing:** Removal of the seasonal cycle (standardized anomalies by calendar month) and optional cell-wise linear detrending before computing the Pearson correlation coefficient ($r$) and its statistical significance ($p$-value).

## Repository Structure

The workflow is divided into three sequential scripts:

1. **`Correlation_FWI_SPEI_00_prep_functions.R`** *(Preparation & Core Functions)*
   * Configures input/output paths and memory settings (`terraOptions`).
   * Resamples monthly FWI to the resolution and spatial extent of the SPEI dataset.
   * Generates a common spatial mask (`common_mask.tif`) retaining only grid cells with more than 100 valid months across all variables and timescales.
   * Computes and caches standardized (and optionally detrended) anomaly rasters.
   * Defines block-wise vectorized functions for lagged correlation calculations (`lag_cor`, `lag_cor_series`) and spatial plotting (`plot_lag_maps`).

2. **`Correlation_FWI_SPEI_01_AllSpain_Month.R`** *(Annual & Monthly Analysis)*
   * Runs the lagged correlation analysis ($k = 0 \dots 6$) pooling all months of the year as well as breaking down results by each individual target month (January to December).
   * Generates spatial maps for each SPEI timescale and lag displaying only statistically significant grid cells ($\alpha = 0.05$).
   * Exports summary tables (`.csv`) and heatmaps based on the spatially averaged series across Spain.

3. **`Correlation_FWI_SPEI_03_AllSpain_Season.R`** *(Seasonal Analysis - Summer / JJAS)*
   * Focuses on the peak wildfire season in Spain: **June, July, August, and September (JJAS)**.
   * Evaluates both the pooled summer season (JJAS) and each individual summer month against antecedent SPEI lags ($k = 0 \dots 6$).
   * Produces summer spatial correlation maps, summary tables, and season-specific heatmaps.

## Requirements & Installation

### Software & R Packages
Ensure you have **R ($\ge 4.1.0$)** installed along with the following packages:

```r
install.packages(c("terra", "ggplot2"))
```

### Required Input Data
Before running the scripts, you must have the corresponding NetCDF datasets locally available (not included in this repository due to file size):

* **SPEIbase (Spain, 2.5 km):** Monthly files per timescale (`spei_monthly_<scale>_pen.nc`).
* **Monthly FWI (CSIC / Iberia):** NetCDF file (`fwi_month_Iberia.nc`).


## Generated Outputs

All output files and intermediate caches are automatically saved in the directory defined by `path_out` (`Lag_Correlations_SPEI/`):

* **Raster Files (`.tif`):**
  * `SPEI_template.tif`, `FWI_monthly_SPEIgrid.tif`, `common_mask.tif`: Base grids and common spatial mask.
  * `*_processed_detrend_TRUE.tif`: Preprocessed time series (780 layers).
  * `cor_all_*.tif` & `cor_JJAS_*.tif`: Multi-layer rasters containing the correlation coefficient ($r$), $p$-value ($p$), and sample size ($n$) per grid cell.
  * `r_all_*.tif` & `r_JJAS_*.tif`: Single-layer correlation ($r$) rasters ready for GIS visualization.

* **Summary Tables (`.csv`):**
  * `corr_all_months_spatialmean.csv`: Pooled correlations, fraction of significant grid cells, and spatial median.
  * `corr_by_target_month_spatialmean.csv`: Results disaggregated by target month (1–12).
  * `corr_JJAS_spatialmean.csv`: Specific results for the summer season (JJAS and individual summer months).

* **Figures (`.png`):**
  * `maps_all_<scale>.png` & `maps_JJAS_<scale>.png`: Multi-panel spatial maps of significant correlations ($p < 0.05$) for lags 0 to 6.
  * `heatmap_all_months.png` & `heatmap_JJAS.png`: Heatmaps summarizing correlation patterns across lags and drought timescales.
