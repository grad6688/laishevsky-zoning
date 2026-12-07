# Data notes

- `data/UWKD_daily_2020_2025.csv` (daily mean temperature at the UWKD
  airport station, May-Sep 2020-2025, n = 840) is not committed because of
  its size; it is derived from the publicly accessible Iowa State University
  ASOS/METAR archive (station UIUU, https://mesonet.agron.iastate.edu/) and
  is available from the authors on request. All validation statistics that
  use it are reproduced in `results/ablation_results.json`.
- `data/UWKD_rp5_суточные_2026.csv` is the daily METAR-based series for the
  same station for January-November 2026 (rp5 archive), committed here.
- `data/obs_agropark_2026_clean.csv` is the Agropark automatic station
  series for May-September 2026, cleaned of the two invalid calendar dates
  present in the source export (2026-06-31, 2026-09-31).
- Reanalysis node CSVs (ERA5-Land 45 nodes and ERA5 12 nodes, 1991-2025 and
  2026) are regenerable with `data/download_nodes.sh` and
  `data/download_2026.sh` from the Open-Meteo archive API.
- ERA5 2-m relative humidity node CSVs (12 nodes, 1991-2025, ~179 KB each)
  are regenerable with `data/download_rh.sh` from the Open-Meteo archive
  API; `scripts/compute_humidity.py` downscales them to the 250 m grid
  (IDW-4) together with the temperature downscaling and derives the vapour
  pressure deficit (Tetens / FAO-56). Summary statistics are in
  `results/humidity_results.json`.
