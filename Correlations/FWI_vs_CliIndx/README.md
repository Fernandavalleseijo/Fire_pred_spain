# FWI vs large-scale climate indices

Lagged correlation analysis between the **Fire Weather Index (FWI)** over Spain and large-scale climate indices. 

The goal is to explore whether climate variability in the months before, or during, the fire season is related to fire weather danger over Spain, and at which lags.

The repository includes the daily FWI extraction script (referenced in the workflow) and **four** correlation and plotting scripts:

| Script / Step | Purpose | Input | Main output |
|---|---|---|---|
| `FWI_nc_to_csv_daily-mean-JJAS-All-Spain.R` | Extracts the Spain-wide **daily** mean FWI for selected months (e.g., June–September) | Daily FWI NetCDF | Daily Spain-wide FWI CSV (`date`, `fwi`) |
| `Correlation_FWI_CliIdx_AllSpain_Month.R` | Aggregates daily Spain-wide FWI to **monthly** means and correlates with indices at lags of `0`–`max_lag` (default `6`) months | Daily Spain-wide FWI CSV + index CSVs | Monthly correlation CSVs and heatmaps |
| `Correlation_FWI_CliIdx_AllSpain_Season.R` | Correlates **fire-season** Spain-wide FWI (`mean`, `max`, `p90`) with pre-season single-month and window indices | Daily Spain-wide FWI CSV + index CSVs | Per-configuration CSVs/PNGs + `cor_ALL_configurations.csv` |
| `Correlation_FWI_CliIdx_ByPixel_00.R` | Computes **pixel-wise** monthly lagged correlations (`0`–`max_lag`) across the gridded FWI raster (`1961–2025`, 780 months) | Monthly gridded FWI NetCDF + index CSVs | `.rds` `SpatRaster` maps (`r`, `p`, `n`, `r_FDR05`), anomaly CSV, metadata `.rds` |
| `Correlation_FWI_CliIdx_ByPixel_01_plots.R` | Generates multi-panel PNG maps from the pixel-wise `.rds` outputs, fading non-FDR-significant pixels | Pixel-wise `.rds` maps from script 4 | PNG figures in `<in_dir>/Figures` |

---

## Workflow

```text
Daily FWI (.nc) ──► FWI_nc_to_csv_daily-mean-JJAS-All-Spain.R ──► daily mean FWI (.csv) ──┬──► Correlation_FWI_CliIdx_AllSpain_Season.R
                                                                  Climate indices (CSV) ──┼──► Correlation_FWI_CliIdx_AllSpain_Month.R
                                                                                            │
Monthly FWI (.nc) ──────────────────────────────────────────────────────────────────────────┴──► Correlation_FWI_CliIdx_ByPixel_00.R ──► .rds maps ──► Correlation_FWI_CliIdx_ByPixel_01_plots.R
```

1. **Extract daily Spain-wide FWI once** (`FWI_nc_to_csv_daily-mean-JJAS-All-Spain.R`) so the slow high-resolution daily aggregation is cached as a CSV (ensure all required season months are present in the daily CSV before running seasonal analyses).
2. **Run national-scale analyses** (`Correlation_FWI_CliIdx_AllSpain_Season.R` and/or `Correlation_FWI_CliIdx_AllSpain_Month.R`), both of which read the daily Spain-wide FWI CSV (`path_fwi`) and climate index CSVs (`path_CliIdx`) over the analysis window (`1961-01-01` to `2025-12-31` by default).
3. **Run pixel-wise analysis and plotting** (`Correlation_FWI_CliIdx_ByPixel_00.R`, followed by `Correlation_FWI_CliIdx_ByPixel_01_plots.R`) when spatial maps of correlations across Spain/Iberia are needed.

---

## Common methodology & climate indices

### Preprocessing and correlation settings
* **Reference period alignment:** Series are restricted to the common analysis window (`1961-01-01` to `2025-12-31` by default) prior to anomaly standardization and detrending so statistics and trends share the same baseline.
* **Standardized anomalies by calendar month:** For each calendar month (all Januaries, all Februaries, …), the monthly mean is subtracted and divided by the monthly standard deviation to remove the seasonal cycle (computed per pixel in `Correlation_FWI_CliIdx_ByPixel_00.R`).
* **Linear detrending:** A linear model against time is fitted and residuals are retained (`detrend <- TRUE` in the national scripts; always applied in `standardize_detrend()` in the pixel-wise script) to reduce spurious correlations from shared long-term trends.
* **Correlation and missing data:** Uses Spearman rank correlation (`cor_method <- "spearman"`; `"pearson"` can be selected in the national scripts), drops incomplete pairs, and skips correlations with fewer than `min_pairs` (default `20`) valid pairs.
* **Multiple-testing correction:** Benjamini–Hochberg false discovery rate (FDR) correction (`p_fdr`) is applied to p-values. In national heatmaps, `*` indicates `p < 0.05` uncorrected and `**` indicates `p_fdr < 0.05`.

### Climate indices read from `path_CliIdx`
The scripts load and standardize monthly series from CSV files in `path_CliIdx`:
* **Monthly indices:** `AAO` (`aao_NOAA_1979_2026.csv`), `NAO` (`nao_NOAA_1950_2026.csv`), `EA` (`ea_NOAA_1950_2026.csv`), `SCAND` (`scand_NOAA_1850_2026.csv`), `AMO` (`amo_NOAA_1856_2022.csv`), standardized `SOI` (`soi_NOAA_1951_2026.csv`, `soi_st`), and standardized `OLR` (`olr_NOAA_1974_2026.csv`, `olr_st`).
* **SST anomaly regions:** `NINO1+2_anom`, `NINO3_anom`, `NINO4_anom`, and `NINO3.4_anom` extracted from `sst_NOAA_1982_2026.csv`.
* **Multi-month indices mapped to a reference month:** `RONI` (`RONI_NOAA_1950_2026.csv`, mapped by central month of each 3-month season) and `MEI` (`MEI_NOAA_1950_2026.csv`, mapped from bimonthly labels).
* **WeMOi (`wemoi_1821_2026.csv`):** Skips `#` comment lines, parses `date`, and filters `source == "observed"` when `wemoi_obs_only <- TRUE` (excluding machine-learning/model extensions). Missing sentinel values (`< -900`) are converted to `NA`.

---

## Script 1: `FWI_nc_to_csv_daily-mean-JJAS-All-Spain.R`

1. Reads the daily FWI raster (`path_fwi_daily`).
2. Filters to target calendar months (e.g., June–September, `6:9`).
3. Computes the area-weighted Spain-wide daily mean.
4. Writes a CSV (`path_daily_output`) with `date` and `fwi` columns.

---

## Script 2: `Correlation_FWI_CliIdx_AllSpain_Month.R`

Reads the daily Spain-wide FWI CSV (`path_fwi`), aggregates it to **monthly** means over `analysis_start`–`analysis_end`, and correlates monthly FWI anomalies with each climate index at lags `0:max_lag` (default `0:6`).

* **Lag convention:** The index leads the FWI (`index(t)` paired with `FWI(t + lag)`). For example, `lag = 2` and target month July pairs the May index with July FWI.
* **Analysis A (All months pooled):** One correlation per index and lag across all available months.
* **Analysis B (By target month):** One correlation per index, lag, and FWI calendar target month (`1:12`), capturing seasonal sign reversals that can cancel out when pooled.

**Outputs** (saved in `out_dir`, set to `file.path(dirname(path_corr), "Correlations")` by default):

| File | Content |
|---|---|
| `cor_FWI_indices_all_months.csv` | Analysis A results: `index`, `lag`, `r`, `p`, `n`, `p_fdr` |
| `cor_FWI_indices_by_target_month.csv` | Analysis B results: same columns plus `target_month` and `signif_label` |
| `heatmap_all_months.png` | Index × lag heatmap showing `r` values |
| `heatmap_by_target_month.png` | Faceted heatmap per index: FWI target month × lag with significance labels |

---

## Script 3: `Correlation_FWI_CliIdx_AllSpain_Season.R`

Summarizes the daily Spain-wide FWI CSV (`path_fwi`) into **one seasonal value per year**, standardizes and detrends the seasonal FWI series over the analysis year range (`1961–2025`), and correlates it with **pre-season** climate index predictors.

* **Configurations:** Runs every combination of `season_options` (default `6:9` = `JJAS` and `7:8` = `JA`) and `stat_options` (`mean`, `max`, and `p90` computed on the daily Spain-wide mean FWI series). Seasons with fewer than `min_coverage` (default `0.9`) of expected season days are excluded.
* **Lag convention:** Lags `1:max_lag` (default `1:6`) are counted backward from the start of the season (lag `0` is omitted because it falls inside the season):

| Lag | JJAS season (starts June) | JA season (starts July) |
|---|---|---|
| 1 | May | June |
| 2 | April | May |
| 3 | March | April |
| 4 | February | March |
| 5 | January | February |
| 6 | December (previous year) | January |

* **Predictors:** Evaluates both **single-month** lags and **multi-month window** means (`predictor_windows`: lags `6:4`, `3:1`, `2:1`, and `6:1`, labeled automatically for each season, e.g., `Dec-Feb`, `Mar-May`, `Apr-May`, `Dec-May` for JJAS; window mean is `NA` if any constituent month is missing). FDR correction is applied within each configuration.
* **Console summary:** Prints the top 25 strongest predictors by `|r|` across all configurations and a per-configuration summary (`n_tests`, `n_p05`, `n_fdr05`, `expected_p05`, `max_abs_r`).

**Outputs** (saved in `out_dir`, set to `file.path(dirname(path_CliIdx), "Correlations_Seasonal")` by default, with `<config>` such as `JJAS_mean` or `JA_max`):

| File | Content |
|---|---|
| `cor_single_month_<config>.csv` | Single-month predictor correlations for `<config>` |
| `cor_window_<config>.csv` | Window predictor correlations for `<config>` |
| `heatmap_single_month_<config>.png` | Index × pre-season month heatmap for `<config>` |
| `heatmap_window_<config>.png` | Index × pre-season window heatmap for `<config>` |
| `fwi_series_<config>.png` | Raw seasonal FWI time series plot (target sanity check) |
| `cor_ALL_configurations.csv` | Combined table of single-month and window results across all configurations |

---

## Script 4: `Correlation_FWI_CliIdx_ByPixel_00.R`

Computes **pixel-wise** monthly lagged correlations between a gridded monthly FWI raster (`path_fwi`, e.g., `fwi_month_Iberia.nc`, checked against `analysis_dates` = 780 monthly layers from `1961-01-01` to `2025-12-01`) and the climate indices (`0:max_lag`, index leads FWI).

* **Per-pixel preprocessing:** Applies calendar-month standardized anomalies followed by linear detrending to each raster cell's time series (`app(..., cores = 1)`), matching the anomaly and detrending steps applied to each climate index.
* **Pooled and target-month maps:** Always produces pooled maps across all months (`_allMonths`) and, when `make_target_month_maps <- TRUE`, also produces separate maps for each FWI target month `01`–`12` (`_targetMonth<MM>`).
* **Spatial FDR masking:** Applies Benjamini–Hochberg correction across valid pixels per map and populates a dedicated `r_FDR05` raster layer (`p_fdr < fdr_alpha`, default `0.05`; `NA` otherwise).

**Outputs** (saved in `out_dir`):

| File | Content |
|---|---|
| `monthly_<index>_lag<k>_allMonths.rds` | 4-layer `SpatRaster` (`r`, `p`, `n`, `r_FDR05`) pooled across all months |
| `monthly_<index>_lag<k>_targetMonth<MM>.rds` | 4-layer `SpatRaster` (`r`, `p`, `n`, `r_FDR05`) for target month `<MM>` (`01`–`12`), when enabled |
| `climate_indices_anomalies_detrended_1961_2025.csv` | Aligned and processed monthly index anomaly series |
| `analysis_metadata.rds` | List of analysis parameters, dates, and source paths for reproducibility |

---

## Script 5: `Correlation_FWI_CliIdx_ByPixel_01_plots.R`

Reads the `.rds` `SpatRaster` files produced by `Correlation_FWI_CliIdx_ByPixel_00.R` from `in_dir` and renders publication-ready PNG figures into `<in_dir>/Figures` (`plot_dir`).

* **Visual encoding:** Uses a diverging blue–white–red palette for Spearman `r` (clamped to `±lim_all` for pooled maps and `±lim_month` for target-month maps), overlays a semi-transparent white mask (`alpha = 0.65`) on pixels that are valid (`r` non-`NA`) but not significant after FDR (`r_FDR05` is `NA`), leaves sea/insufficient-pair pixels uncolored, and optionally draws coastlines/borders if `rnaturalearth` is installed.
* **Filtering:** Supports plotting subsets via `indices_to_plot` and `lags_to_plot` (`NULL` plots all detected indices and lags).

**Outputs** (saved in `plot_dir`, i.e., `<in_dir>/Figures`):

| File | Content |
|---|---|
| `map_<index>_allMonths_by_lag.png` | Multi-panel figure (`2 × 4` layout) showing pooled maps across lags for `<index>` |
| `map_<index>_lag<k>_by_targetMonth.png` | 12-panel figure (`3 × 4` layout, Jan–Dec) for `<index>` at lag `<k>` (when `make_target_month_figs <- TRUE`) |

---

## How to run

1. Edit the user paths and analysis parameters at the top of each script (`path_fwi_daily` / `path_daily_output`, `path_fwi`, `path_CliIdx`, `path_corr`, `in_dir`, and `out_dir`).
2. Run the daily extraction script once, then run the national scripts (`Correlation_FWI_CliIdx_AllSpain_Season.R` and/or `Correlation_FWI_CliIdx_AllSpain_Month.R`) and/or the pixel-wise pipeline (`Correlation_FWI_CliIdx_ByPixel_00.R` followed by `Correlation_FWI_CliIdx_ByPixel_01_plots.R`).

**R packages:** `terra`, `dplyr`, `tidyr`, `tibble`, `lubridate`, `readr`, `purrr`, `ggplot2` (and optionally `rnaturalearth` for country borders in `Correlation_FWI_CliIdx_ByPixel_01_plots.R`).
