#!/bin/bash
# short test: B50 0 deg, mesh + 50 iterations
source /opt/openfoam12/etc/bashrc >/dev/null 2>&1
cd /mnt/d/wind_tall_buildings/cfd
python3 02_make_case.py B50 0 --iters 50 --avg 25 --write 50 --name test_B50_0 || exit 1
cd cases/test_B50_0
rm -rf processor* log.* postProcessing
/usr/bin/time -v ./Allrun > log.Allrun 2>&1
echo "rc=$?"
cat log.timing
tail -5 log.foamRun
