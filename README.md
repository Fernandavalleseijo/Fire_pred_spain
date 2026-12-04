# FWI prediction in Spain

The overarching goal is to evaluate and predict the **Fire Weather Index (FWI)** across Spain/Iberia using sea surface temperature (SST), soil moisture (SM), drought (SPEI), and large-scale climate indices.

## Data coverage at a glance

| Variable | Role | Source | Period | Resolution |
|---|---|---|---|---|
| FWI | Target | CSIC (`fwi_month_Iberia.nc` / daily FWI) | 1961–2025 | Monthly 0.025° / daily 0.025° |
| SST (regional means) | Predictor | NOAA OISST v2.1 & ERSST v6 | OISST: 1981-09–2025; ERSST v6: 1960–2026 (1961–2025 in FWI corr.) | OISST: daily; ERSST v6: monthly; regional means |
| Soil moisture (`swvl1`–`swvl4`) | Predictor | ERA5-Land | 1950-01-02–2025-12-31 | Daily, 0.1° |
| SPEI (scales 1–48) | Predictor | SPEIbase v2.11 (CSIC) | 1950-01–2024-12 | Monthly, 0.025° |
| Climate indices (11 indices) | Predictor | NOAA PSL / CPC, WeMOi | 1821–2026 (varies by index; AMO to 2022) | Monthly / seasonal / bimonthly |

## Prediction target: FWI

Script: [`fwi.R`]

The FWI (Van Wagner, 1987) is the target variable. The project uses the monthly FWI for the Iberian Peninsula (`fwi_month_Iberia.nc`, CSIC), alongside daily FWI series/rasters where seasonal or daily aggregations are needed:

- **Resolution:** 0.025° (545 × 342 cells), EPSG:4326.
- **Period:** 1961-01 to 2025-12 (780 monthly layers).
- **Units note:** The FWI is **dimensionless**.

`fwi.R` is an exploratory script. It inspects the NetCDF with `ncdf4`, loads it with `terra`, and produces:

- Spatial-mean monthly series with a 12-month moving average.
- Seasonal cycle (boxplots by month) and a year × month heatmap.
- JJA fire-season trend, with Mann-Kendall and Sen's slope tests.
- August distributions (density and ECDF) for 1961–1990 versus 1991–2025.
- Maps: August climatology, August 2022 anomaly, and a per-pixel JJA trend (units/decade).

The per-pixel trend is descriptive only. Spatial significance would need a per-pixel Mann-Kendall test with a multiple-comparison correction (e.g. FDR).

## Predictors

### Sea surface temperature (SST)

Scripts:
- **OISST v2.1 (daily):** [`NOAA_SST_Mediterranean.py`](../SST/NOAA_SST_Mediterranean.py) and [`NOAA_SST_NorthAtlantic.py`](../SST/NOAA_SST_NorthAtlantic.py).
- **ERSST v6 (monthly):** [`ER_SST_download.R`](../SST/ER_SST_download.R), [`ERSSTv6_SST_mediterranean_nc_to_csv.R`](../SST/ERSSTv6_SST_mediterranean_nc_to_csv.R), and [`ERSSTv6_SST_NorthAtlantic_nc_to_csv.R`](../SST/ERSSTv6_SST_NorthAtlantic_nc_to_csv.R).

All regional series use cosine-latitude area weights and export regional mean SST and SST anomalies to CSV. All regional boxes are rectangular coordinate domains rather than polygon ocean masks:

- **Mediterranean Sea (5 regions):** Sole (36–44°N, 5°W–10°E), Campos (33–45°N, 10°W–25°E), Pastor WMED (30–45°N, 5.6°W–10°E), Pastor CMED (30–45°N, 10–22°E), and Pastor EMED (30–41°N, 22–36°E).
- **North Atlantic (3 regions):** Ossó NW (42–52°N, 52–40°W), Ossó SE (35–42°N, 35–20°W), and Krüger (45–60°N, 40–15°W).

OISST uses NOAA's daily anomaly field (`anom`), whereas ERSST v6 anomalies are computed by default relative to each region's 1961–2025 monthly climatology (with an optional switch to NOAA's `ssta` field). Comparisons across OISST and ERSST v6 should account for differences in temporal/spatial resolution, anomaly definitions, and sample sizes (`n`).

### Soil moisture

Script: [`ERA5Land_Soil_Moisture_Daily.py`](../ERA5Land_Soil_Moisture_Daily.py).

The script reads ERA5-Land soil-water data and writes daily-mean NetCDF maps (`ERA5Land_SM_Spain_YYYYMMDD.nc`) for four soil layers (`swvl1`: 0–7 cm, `swvl2`: 7–28 cm, `swvl3`: 28–100 cm, `swvl4`: 100–289 cm) over a Spain bounding box (35.8–43.9°N, 9.5°W–4.5°E, 0.1° grid). Its default date range is 1950-01-02 to 2025-12-31. It requires a CDS API key, skips existing daily files to allow resuming.

### Drought: SPEI

Scripts: [`SPEIbase_Spain_Download.py`](../SPEIbase_Spain_Download.py) and [`SIC-SPEIbasev2.11_SPEI_Test.js`](../GEE_Tests/CSIC-SPEIbasev2.11_SPEI_Test.js).

The Standardized Precipitation Evapotranspiration Index (SPEI) is included as a drought predictor using SPEIbase v2.11 (CSIC, https://spei.csic.es):

- **Download:** `SPEIbase_Spain_Download.py` downloads the global monthly NetCDF for each timescale, crops it to the Spain bounding box (35.8–43.9°N, 9.5°W–4.5°E) and to 1950-01 – 2024-12, and writes one compact NetCDF per scale (`SPEIbase_v2_11_Spain_speiXX_1950-2024.nc`, variable `speiXX`). Supports `--scales` (1–48 months, default: all 48) and `--output`, skipping existing outputs so interrupted runs can resume.
- **Preview:** `SIC-SPEIbasev2.11_SPEI_Test.js` Check the SPEI map of one month over Spain and the value at one grid-cell centre.

SPEIbase v2.11 ends in December 2024, whereas FWI, SST, and soil moisture extend through December 2025. 

### Climate indices

Scripts: [`ENSO_data_to_csv.R`](../Climate_Indices/ENSO_data_to_csv.R) and [`ENSO_data_plots.R`](../Climate_Indices/ENSO_data_plots.R).

Reads raw index files (from NOAA PSL, NOAA CPC, and the WeMO index monitoring service), converts `-999.9` missing codes to `NA`, standardizes temporal fields (`year`, `month`, or seasonal/bimonthly fields where applicable), and exports one tidy CSV per index. See [`Climate_Indices/README.md`](../Climate_Indices/README.md) for full details and attribution.

Covered indices:

- **SOI** (1951–2026, monthly; standardized and anomaly series)
- **Niño 3.4 SST Anomalies** (1982–2026, monthly; also extracted alongside Niño 1+2, 3, and 4 in SST anomaly workflows)
- **RONI** (1950–2026, 3-month running mean / seasonal)
- **OLR** (1974–2026, monthly; standardized and anomaly series)
- **MEI.v2** (1979–2026, overlapping bimonthly seasons)
- **AMO** (1856–2022, monthly)
- **NAO** (1950–2026, monthly)
- **AAO** (1979–2026, monthly)
- **SCAND** (1950–2026, monthly)
- **EA** (1950–2026, monthly)
- **WeMOi** (1821–2026, monthly; observed through December 2020 and machine-learning extended thereafter, with `source` and `reliability` flags; distributed under ODbL v1.0)

## Lagged correlation workflows

Alongside dataset preparation, the project includes lagged correlation workflows (`lag` 0 to 6 months, where predictors lead FWI) across national/seasonal aggregations and pixel-by-pixel rasters (over 1961–2025):

- **Lead-lag & preprocessing:** Predictors precede target FWI (`lag = 0` is contemporaneous; `lag ≥ 1` represents pre-target/pre-season lead time, including fire seasons such as `JJAS` and `JA` and multi-month pre-season windows). Series are typically converted to calendar-month standardized anomalies and linearly detrended over the common reference window before correlation testing.
- **Statistical methods & scope:** SST and climate-index correlation scripts use Spearman rank correlation with Benjamini–Hochberg False Discovery Rate (FDR) correction (both tabular and spatial), whereas SPEI (scales 1, 3, 6, 12, 24, 36) and soil-moisture (`swvl1`–`swvl4`) workflows use Pearson correlation on aligned/resampled rasters and spatial means (with significance masks/fractions reported per workflow).

## Validation

[`GEE_Tests/`](../GEE_Tests/README.md) holds Google Earth Engine scripts used as independent checks for soil-moisture and SST pipelines. They are verification checks, not production code.

