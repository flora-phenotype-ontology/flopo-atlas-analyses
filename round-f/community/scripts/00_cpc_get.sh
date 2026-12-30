#!/bin/bash
# NOAA CPC Global Unified Temperature, daily minimum, 0.5 degree (no login): https://psl.noaa.gov/data/gridded/data.cpc.globaltemp.html
cd /mnt/data1/leechuck/paper-f/community/cpc
for round in 1 2 3 4 5 6; do
  for y in $(seq 2007 2025); do
    sz=$(stat -c %s tmin.$y.nc 2>/dev/null || echo 0)
    if [ "$sz" -lt 50000000 ]; then
      curl -s -f -A "research-client/1.0" -o tmin.$y.nc.part https://downloads.psl.noaa.gov/Datasets/cpc_global_temp/tmin.$y.nc && mv tmin.$y.nc.part tmin.$y.nc
      echo "$round $y $(stat -c %s tmin.$y.nc 2>/dev/null)"; sleep 20
    fi
  done
done
echo done
