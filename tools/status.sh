#!/bin/bash
# Project status: running jobs, CFD queue progress, outputs present
cd /mnt/d/wind_tall_buildings
echo "load: $(cut -d' ' -f1-3 /proc/loadavg)"
pgrep -fa 'foamRun|snappyHexMesh|blockMesh' | grep -v pgrep | cut -c1-80 | head -2
echo "--- queue log"; tail -5 cfd/logs/queue.log 2>/dev/null
echo "--- cases"
for d in cfd/cases/*/; do
  f=$(ls -t "$d"log.* 2>/dev/null | grep -i foamrun | head -1)
  if [ -n "$f" ]; then echo "$d  $(grep '^Time =' "$f" | tail -1)  ($(basename $f))"; else echo "$d  (no solver log)"; fi
done
echo "--- outputs"; ls data | grep -E 'cfd_|response'; ls dashboard/img 2>/dev/null | wc -l
