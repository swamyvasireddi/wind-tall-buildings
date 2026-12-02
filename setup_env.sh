#!/bin/bash
# One-time environment set-up. Everything (packages, pip cache) lives on D:.
set -e
P=/mnt/d/wind_tall_buildings
mkdir -p $P/pylibs /mnt/d/temp/pipcache
export PIP_CACHE_DIR=/mnt/d/temp/pipcache
if ! python3 -m pip --version >/dev/null 2>&1; then
  curl -sS -o /mnt/d/temp/get-pip.py https://bootstrap.pypa.io/get-pip.py
  python3 /mnt/d/temp/get-pip.py --user --no-warn-script-location
fi
python3 -m pip install --target $P/pylibs --upgrade openseespy
# plotly.js for the offline dashboard
mkdir -p $P/dashboard/lib
curl -sS -o $P/dashboard/lib/plotly.min.js https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js
ls -la $P/dashboard/lib
PYTHONPATH=$P/pylibs python3 -c "import openseespy.opensees as ops; print('OpenSeesPy OK', ops.version() if hasattr(ops,'version') else '')"
