#!/bin/bash
T=/mnt/d/wind_tall_buildings/tools/gpulibs
export PYTHONPATH=$T
export LD_LIBRARY_PATH=/usr/lib/wsl/lib:$(ls -d $T/nvidia/*/lib | tr '\n' ':')$LD_LIBRARY_PATH
export CUPY_CACHE_DIR=/mnt/d/temp/cupy_cache
echo "CPU load now: $(cat /proc/loadavg)"
pgrep -fa 'foamRun|snappyHexMesh' | cut -c1-80 | head -3
python3 /mnt/d/wind_tall_buildings/tools/bench_cpu_gpu.py 2>&1 | grep -v Warning
