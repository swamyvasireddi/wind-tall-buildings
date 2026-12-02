#!/bin/bash
cd /mnt/d/wind_tall_buildings/cfd
echo "== processes"; pgrep -fa 'run_2d|run_queue|foamRun|05_urans|snappy|mpirun' | grep -v pgrep | cut -c1-120
echo "== files"; ls; ls cases cases2d logs 2>/dev/null
echo "== logs_2d tail"; tail -5 logs_2d.txt 2>/dev/null
echo "== README?"; ls -la README.md 2>/dev/null
echo "== unsteady jsons"; for f in ../data/cfd_unsteady_*.json; do echo $f; head -c 600 $f; echo; done
echo "== cfd_B50_0 keys"; python3 -c "import json;d=json.load(open('../data/cfd_B50_0.json'));print({k:(v if not isinstance(v,list) else len(v)) for k,v in d.items() if k!='validation'})"
