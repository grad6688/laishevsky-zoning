#!/bin/bash
# ERA5-Land 45 nodes + ERA5 12 nodes, 1991-2025, CSV format
OUT=/mnt/agents/output/laishevo/era5land
ARCH=/mnt/agents/output/laishevo/archive_1991_2025
EL_LATS="55.10 55.25 55.40 55.55 55.70"
EL_LONS="48.90 49.05 49.20 49.35 49.50 49.65 49.80 49.95 50.10"
E5_LATS="55.3359 55.4542 55.6232 55.2852 55.4542 55.6232 55.2852 55.4542 55.5894 55.3528 55.4373 55.5725"
E5_LONS="49.1576 49.0827 49.0827 49.3325 49.3325 49.3325 49.5823 49.5823 49.5823 49.8570 49.8321 49.8071"

i=0
for la in $EL_LATS; do for lo in $EL_LONS; do
  f="$OUT/era5land_${la}_${lo}.csv"
  if [ ! -s "$f" ] || [ $(stat -c%s "$f") -lt 250000 ]; then
    for try in 1 2 3; do
      curl -s --max-time 240 "https://archive-api.open-meteo.com/v1/archive?latitude=${la}&longitude=${lo}&start_date=1991-01-01&end_date=2025-12-31&daily=temperature_2m_mean,temperature_2m_min&models=era5_land&timezone=UTC&format=csv" -o "$f"
      sz=$(stat -c%s "$f" 2>/dev/null || echo 0)
      if [ "$sz" -gt 250000 ]; then echo "OK eland $la $lo ($sz)"; break; fi
      echo "RETRY($try) eland $la $lo ($sz)"; sleep 3
    done
  fi
  i=$((i+1)); echo "progress: $i/45"
done; done

j=0
for k in 0 1 2 3 4 5 6 7 8 9 10 11; do
  la=$(echo $E5_LATS | cut -d' ' -f$((k+1)))
  lo=$(echo $E5_LONS | cut -d' ' -f$((k+1)))
  f="$ARCH/era5_${la}_${lo}.csv"
  if [ ! -s "$f" ] || [ $(stat -c%s "$f") -lt 400000 ]; then
    for try in 1 2 3; do
      curl -s --max-time 240 "https://archive-api.open-meteo.com/v1/archive?latitude=${la}&longitude=${lo}&start_date=1991-01-01&end_date=2025-12-31&daily=temperature_2m_mean,temperature_2m_min,shortwave_radiation_sum,precipitation_sum&models=era5&timezone=UTC&format=csv" -o "$f"
      sz=$(stat -c%s "$f" 2>/dev/null || echo 0)
      if [ "$sz" -gt 400000 ]; then echo "OK era5 $la $lo ($sz)"; break; fi
      echo "RETRY($try) era5 $la $lo ($sz)"; sleep 3
    done
  fi
  j=$((j+1)); echo "progress era5: $j/12"
done
echo "ALL DONE"
