# NOAA Sea Surface Temperature (SST) Regional Analysis

This repository contains scripts to download, process and extract regional SST data from two NOAA datasets:

- **NOAA ERSST v6:** monthly reconstructed SST data.
- **NOAA OISST v2.1:** daily optimum interpolation SST data.

| Dataset | Temporal resolution | Default period |
|---|---|---|
| ERSST v6 | Monthly | January 1960–October 2026 in the regional processing scripts |
| OISST v2.1 | Daily | September 1981–December 2025 |

The scripts calculate area-weighted regional averages of SST and SST anomalies for selected Mediterranean and North Atlantic regions.

## Repository contents

| Script | Description |
|---|---|
| `ER_SST_download.R` | Downloads monthly ERSST v6 NetCDF files from NOAA, starting in January 1960. |
| `NOAA_SST_Mediterranean.py` | Extracts daily OISST SST and anomaly averages for five Mediterranean regions. |
| `NOAA_SST_NorthAtlantic.py` | Extracts daily OISST SST and anomaly averages for three North Atlantic regions. |
| `ERSSTv6_SST_mediterranean_nc_to_csv.R` | Processes ERSST v6 NetCDF files and generates monthly Mediterranean regional time series. |
| `ERSSTv6_SST_NorthAtlantic_nc_to_csv.R` | Processes ERSST v6 NetCDF files and generates monthly North Atlantic regional time series. |

## Regional domains

### Mediterranean Sea

Five rectangular regions are included:

- **Sole:** 36–44°N, 5°W–10°E. Based on a slightly modified version of the western Mediterranean domain used by Garrido-Perez et al. (2024).
- **Campos:** 33–45°N, 10°W–25°E. Based on Campos et al. (2025).
- **Pastor WMED:** 30–45°N, 5.6°W–10°E.
- **Pastor CMED:** 30–45°N, 10–22°E.
- **Pastor EMED:** 30–41°N, 22–36°E.

The three Pastor regions follow the longitudinal subdivision proposed by Pastor et al. (2020): western, central and eastern Mediterranean. Their rectangular boundaries are approximations.

### North Atlantic

Three regions are included:

- **Ossó NW:** 42–52°N, 52–40°W.
- **Ossó SE:** 35–42°N, 35–20°W.
- **Krüger:** 45–60°N, 40–15°W.

The Ossó regions follow the North Atlantic SST dipole domains described by Ossó et al. (2020), used to investigate links between spring SST gradients and European summer climate. The Krüger region follows the subpolar North Atlantic domain used by Krüger et al. (2023).

The scripts calculate regional time series separately; they do not calculate the Ossó dipole index or apply the additional statistical analyses used in the original studies.

## Methodology

All regional averages are calculated using cosine-latitude weights to account for differences in grid-cell area. Missing values are excluded from the averages.

The scripts produce:

- Regional mean SST.
- Regional mean SST anomaly.

For **OISST**, the NOAA-provided daily anomaly variable (`anom`) is used.

For **ERSST v6**, anomalies are calculated by default from each region's monthly SST relative to its 1961–2025 monthly climatology. The scripts can optionally use NOAA's `ssta` variable instead.

## Requirements

### R

- `ncdf4` for Mediterranean ERSST processing.
- `terra` for North Atlantic ERSST processing.

### Python

Python 3.12 or later, with:

```bash
pip install icechunk "icechunk>=2.0" xarray zarr "dask[array]" pandas numpy
```

## Usage

Run the Python scripts with optional date and output arguments:

```bash
python NOAA_SST_Mediterranean.py --start-date 1981-09-01 --end-date 2025-12-31 --output Mediterranean_OISST.csv

python NOAA_SST_NorthAtlantic.py --start-date 1981-09-01 --end-date 2025-12-31 --output NorthAtlantic_OISST.csv
```

The ERSST workflow consists of two steps:

1. Run `ER_SST_download.R` to download the monthly NetCDF files.
2. Set the input directory and desired date range in the corresponding ERSST processing script, then run it in R.

## Important notes

- ERSST and OISST differ in temporal resolution, spatial resolution and processing methodology. Comparisons should therefore be restricted to common periods and interpreted with these differences in mind.
- Their anomaly series may also differ because OISST uses NOAA's daily anomaly field, whereas ERSST calculates anomalies from a 1961–2025 regional monthly climatology by default.
- All regions are rectangular coordinate boxes. They are not polygon-based ocean masks.
