#!/bin/bash
cd /mnt/d/wind_tall_buildings/cfd
L=cases/test_B50_0/log.foamRun
echo "test cells: $(grep -m1 -i 'cells:' cases/test_B50_0/log.checkMesh 2>/dev/null)"
grep '^ExecutionTime' $L | sed -n '5p;$p'
echo "--- 2D URANS progress"
for d in cases2d/*/; do
  f=${d}log.foamRun; [ -f "$f" ] || continue
  t=$(grep '^Time =' $f | tail -1); e=$(grep '^ExecutionTime' $f | tail -1)
  echo "$d $t | $e"
done
grep -E 't_end' logs_2d.txt | tail -1 | grep -o '"t_end": [0-9.]*'
echo "--- queue plan"; grep -E 'ITER|endTime|for |np ' run_queue.sh | head -12
