#!/bin/bash
# 2-D URANS runs (Strouhal / CL'): make + run each case sequentially on 8 ranks, then post-process.
# usage: bash run_2d.sh [BID_dir ...]   (default: all six)
source /opt/openfoam12/etc/bashrc >/dev/null 2>&1
cd /mnt/d/wind_tall_buildings/cfd
mkdir -p logs
CASES=${@:-"B100_0 B50_0 B50_90 B100_45 BK_0 BK_60"}
for c in $CASES; do
  bid=${c%_*}; dir=${c##*_}
  echo "$(date '+%F %T') 2D $c start"
  python3 05_urans2d.py make $bid $dir --np 8 || continue
  ( cd cases2d/$c && rm -rf processor* postProcessing [1-9]* && ./Allrun )
  echo "$(date '+%F %T') 2D $c done rc=$? $(cat cases2d/$c/log.timing | tr '\n' ' ')"
done
for b in B50 B100 BK; do python3 05_urans2d.py post $b; done
