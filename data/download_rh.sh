#!/bin/bash
# ERA5 2-m relative humidity, 12 nodes, 1991-2025, CSV (Open-Meteo archive API).
# Single daily variable: expected file size ~179 KB; threshold 170000 bytes.
OUT="$(dirname "$0")/../humidity"
mkdir -p "$OUT"
E5_LATS="55.3359 55.4542 55.6232 55.2852 55.4542 55.6232 55.2852 55.4542 55.5894 55.3528 55.4373 55.5725"
E5_LONS="49.1576 49.0827 49.0827 49.3325 49.3325 49.3325 49.5823 49.5823 49.5823 49.8570 49.8321 49.8071"

j=0
for k in 0 1 2 3 4 5 6 7 8 9 10 11; do
  la=$(echo $E5_LATS | cut -d' ' -f$((k+1)))
  lo=$(echo $E5_LONS | cut -d' ' -f$((k+1)))
  f="$OUT/era5_rh_${la}_${lo}.csv"
  if [ ! -s "$f" ] || [ $(stat -c%s "$f") -lt 170000 ]; then
    for try in 1 2 3; do
      curl -s --max-time 240 "https://archive-api.open-meteo.com/v1/archive?latitude=${la}&longitude=${lo}&start_date=1991-01-01&end_date=2025-12-31&daily=relative_humidity_2m_mean&models=era5&timezone=UTC&format=csv" -o "$f"
      sz=$(stat -c%s "$f" 2>/dev/null || echo 0)
      if [ "$sz" -gt 170000 ]; then echo "OK rh $la $lo ($sz)"; break; fi
      echo "RETRY($try) rh $la $lo ($sz)"; sleep 3
    done
  fi
  j=$((j+1)); echo "progress rh: $j/12"
done
echo "ALL DONE"
