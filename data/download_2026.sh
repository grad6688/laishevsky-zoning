#!/bin/bash
# 2026 daily nodes for calibration/ablation (May-Sep 2026)
OUT=/mnt/agents/output/laishevo/era5land
lats="55.10 55.25 55.40 55.55 55.70"
lons="48.90 49.05 49.20 49.35 49.50 49.65 49.80 49.95 50.10"
for la in $lats; do for lo in $lons; do
  f="$OUT/eland2026_${la}_${lo}.csv"
  [ -s "$f" ] && continue
  for try in 1 2 3; do
    curl -s --max-time 120 "https://archive-api.open-meteo.com/v1/archive?latitude=${la}&longitude=${lo}&start_date=2026-01-01&end_date=2026-12-06&daily=temperature_2m_mean,temperature_2m_min&models=era5_land&timezone=UTC&format=csv" -o "$f"
    sz=$(stat -c%s "$f" 2>/dev/null || echo 0)
    if [ "$sz" -gt 6000 ]; then echo "OK eland26 $la $lo ($sz)"; break; fi
    echo "RETRY($try) eland26 $la $lo ($sz)"; sleep 2
  done
done; done
# ERA5 12 nodes with SWR/precip, 1991-2025 already handled by other script; here 2026 only
coords="55.3359 49.1576 55.4542 49.0827 55.6232 49.0827 55.2852 49.3325 55.4542 49.3325 55.6232 49.3325 55.2852 49.5823 55.4542 49.5823 55.5894 49.5823 55.3528 49.8570 55.4373 49.8321 55.5725 49.8071"
set -- $coords
while [ $# -ge 2 ]; do
  la=$1; lo=$2; shift 2
  f="$OUT/era52026_${la}_${lo}.csv"
  [ -s "$f" ] && continue
  for try in 1 2 3; do
    curl -s --max-time 120 "https://archive-api.open-meteo.com/v1/archive?latitude=${la}&longitude=${lo}&start_date=2026-01-01&end_date=2026-12-06&daily=temperature_2m_mean,temperature_2m_min,shortwave_radiation_sum,precipitation_sum&models=era5&timezone=UTC&format=csv" -o "$f"
    sz=$(stat -c%s "$f" 2>/dev/null || echo 0)
    if [ "$sz" -gt 8000 ]; then echo "OK era526 $la $lo ($sz)"; break; fi
    echo "RETRY($try) era526 $la $lo ($sz)"; sleep 2
  done
done
echo "2026 downloads done"
