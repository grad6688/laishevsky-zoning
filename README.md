# Probabilistic agroclimatic zoning of farmland from ERA5-Land
## Laishevsky district, Republic of Tatarstan, Russia

This repository contains the processing chain, derived gridded products and
validation tables for the manuscript

> "Probabilistic agroclimatic zoning of farmland from a 30-year reanalysis
> record: downscaling ERA5-Land with terrain- and radiation-aware corrections
> (Laishevsky district, Republic of Tatarstan, Russia)"

## Layout

- `scripts/build_grid.py` — build the 250 m analysis grid, terrain derivatives
  (slope, aspect, smoothed elevation, TPI), the ESA WorldCover agricultural
  mask and the SoilGrids pH layers (inputs: DEM, WorldCover window,
  district boundary geojson).
- `scripts/compute_fields.py` — daily temperature fields 1991–2025 and
  per-year agroclimatic indices (SAT, GDD10, vegetation start/end, frost
  days, GTC) for every agricultural cell.
- `scripts/compute_humidity.py` — downscaled warm-period (May–Sep) relative
  humidity and vapour pressure deficit (VPD, Tetens/FAO-56) per cell and
  year, from ERA5 2-m relative humidity at the 12 coarse nodes.
- `scripts/ablation.py` — staged model validation (V0–V4) at the Agropark and
  UWKD stations, calibration of the offset b, per-year seasonal-sum errors.
- `scripts/mc_uncertainty.py` — Monte Carlo error propagation of seasonal SAT
  (AR(1) daily errors, bias drift, systematic shifts, white-noise contrast).
- `scripts/zone_summary.py` — probabilistic suitability and zone areas.
- `scripts/landsat_lst_check.py`, `landsat_lst_check2.py` — Landsat 8/9
  clear-sky LST verification of the south-vs-north slope contrast
  (pass 2 adds cloud/cloud-shadow masking, emissivity-corrected LST and
  elevation/slope-paired cells).
- `scripts/figures.py` — article figures.
- `data/` — node-level daily CSV series used as model input (ERA5-Land 45
  nodes, ERA5 12 nodes, 1991–2025 and 2026), station observation files and
  derived products (fields_1991_2025.npz, grid_static.npz, soil_ph.npz).
- `results/` — ablation_results.json, mc_results.json, summary_results.json,
  humidity_results.json, landsat_lst_contrast*.csv, lst_summary.json.

## Key derived numbers (1991–2020 norm / 2021–2025)

- District area 2088.4 km²; agricultural land (WorldCover) 956.4 km²
- SAT norm 2408 °C·day (p5–p95: 2298–2480); modern period 2650 °C·day
- GDD10 norm 1005 °C·day; modern period 1187 °C·day
- Trend +117 °C·day/decade
- Spatial SD 56.8 vs interannual SD 233.8 °C·day (ratio 0.24)
- GTC norm 1.15; dry cell-years (GTC < 0.8) 13.4%
- Warm-period RH norm 74.5% (SD 0.6); VPD norm 4.2 hPa; July VPD 7.5 hPa
- RH trend −1.0 percentage points/decade; VPD trend +0.37 hPa/decade
- corr(RH norm, SAT norm) = +0.41 — no spatial moisture deficit; the
  moisture constraint enters through precipitation, not air humidity
- Zones: stable warm 71.3 km²; transitional 770.0 km²; marginal 94.6 km²;
  erosion-risk slopes (≥ 3°) 20.5 km²
- Validation (UWKD 2020–2025, May–Sep, n = 840): MAE 0.60 °C, bias +0.06 °C,
  R² 0.98; seasonal SAT error within ±2.7%
- Uncertainty: AR(1) SD 34 °C·day; with bias drift SD 65 °C·day

## Reproduction

Python 3.12; dependencies: numpy, pandas, scipy, rasterio, geopandas, pyproj,
matplotlib, pystac-client, planetary-computer. Run in the order listed above;
node CSV files in `data/` remove the need to re-download from Open-Meteo.

## License

Code: MIT. Data derived from open products (ERA5/ERA5-Land via Open-Meteo,
ESA WorldCover, SoilGrids, Landsat C2 L2) remain subject to their original
licences; station observations are redistributed here for reproducibility of
the validation only.

## Independent satellite check (inconclusive)

`landsat_lst_check2.py` pairs south- and north-facing agricultural cells
(slope >= 2 deg) on elevation (+/-5 m) and slope (+/-0.5 deg) and compares
their Landsat 8/9 skin-temperature contrast (54 usable scenes, 2020-2025,
cloud/shadow masked, emissivity-corrected single-channel LST). The observed
S-N contrast was small and unstable in sign (median -0.51 °C, IQR -1.03...
+0.15) against a modelled clear-sky daily-mean contrast of +0.31 °C.
Tightening the mask (dilated-cloud and cirrus bits) and per-scene
regressions (`lst_aspect_slope.py`) did not stabilise the sign, so the
satellite check is reported as inconclusive and the aspect term rests on
physical grounds and the in-situ ablation. See lst_summary.json.
