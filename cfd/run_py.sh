#!/bin/bash
# helper: run a python script of the cfd folder inside WSL with OpenFOAM env
source /opt/openfoam12/etc/bashrc >/dev/null 2>&1
export DISPLAY=${DISPLAY:-:0}
export MPLCONFIGDIR=/mnt/d/temp/mplcache
cd /mnt/d/wind_tall_buildings/cfd
python3 "$@"
