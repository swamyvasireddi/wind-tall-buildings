#!/bin/bash
# Full FEM / response chain. Usage: wsl -d Ubuntu-22.04 -- bash /mnt/d/wind_tall_buildings/fem/run_all.sh [from_step]
# Steps: 1 models, 2 SSI, 3 response grid, 4 verification + figures. Re-run from 3 whenever new CFD files appear.
set -e
FROM=${1:-1}
R=/mnt/d/wind_tall_buildings/fem/run.sh
[ "$FROM" -le 1 ] && bash $R 01_models.py
[ "$FROM" -le 2 ] && bash $R 02_ssi.py
[ "$FROM" -le 3 ] && bash $R 03_response.py
[ "$FROM" -le 4 ] && NREAL=${NREAL:-6} bash $R 04_verify.py
echo ALL DONE
