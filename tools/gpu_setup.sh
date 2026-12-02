#!/bin/bash
# GPU benchmark libraries (CuPy + CUDA 12 runtime wheels) installed on D: only
export PIP_CACHE_DIR=/mnt/d/temp/pipcache
T=/mnt/d/wind_tall_buildings/tools/gpulibs
mkdir -p $T
python3 -m pip install -q --target $T cupy-cuda12x nvidia-cuda-nvrtc-cu12 nvidia-cublas-cu12 nvidia-cusparse-cu12 nvidia-cuda-runtime-cu12 2>&1 | tail -3
du -sh $T
