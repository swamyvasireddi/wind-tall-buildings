#!/bin/bash
# usage: wsl -d Ubuntu-22.04 -- bash /mnt/d/wind_tall_buildings/fem/run.sh 01_models.py [args]
# single-threaded numerics (the CFD job owns the cores)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR=/mnt/d/temp/mplcfg
export PYTHONPATH=/mnt/d/wind_tall_buildings/pylibs:/mnt/d/wind_tall_buildings
mkdir -p /mnt/d/temp/mplcfg
cd /mnt/d/wind_tall_buildings/fem
python3 "$@"
