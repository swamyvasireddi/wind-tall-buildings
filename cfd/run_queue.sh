#!/bin/bash
# Production queue: mesh + solve + post-process the 6 steady RANS cases sequentially on 8 MPI ranks.
# Launch detached (from WSL):
#   cd /mnt/d/wind_tall_buildings/cfd && nohup setsid bash run_queue.sh > logs/queue.log 2>&1 &
# Monitor:   tail -f /mnt/d/wind_tall_buildings/cfd/logs/queue.log
#            cat  /mnt/d/wind_tall_buildings/cfd/logs/queue_status.txt
#            tail -f /mnt/d/wind_tall_buildings/cfd/cases/<case>/log.foamRun
# Stop after the current case:  touch /mnt/d/wind_tall_buildings/cfd/logs/STOP
# A case is skipped if cases/<case>/DONE exists (delete it to re-run). Re-launching resumes an interrupted
# solve from its latest written time (startFrom latestTime) without re-meshing.
source /opt/openfoam12/etc/bashrc >/dev/null 2>&1
export MPLCONFIGDIR=/mnt/d/temp/mplcache
CFD=/mnt/d/wind_tall_buildings/cfd
cd $CFD
mkdir -p logs
ITERS=${ITERS:-2500}
AVG=${AVG:-1500}
CASES=${CASES:-"B50_0 B50_90 B100_0 B100_45 BK_0 BK_60"}
STATUS=logs/queue_status.txt
echo "queue started $(date '+%F %T')  iters=$ITERS avg_from=$AVG  cases: $CASES" | tee -a $STATUS
for c in $CASES; do
  if [ -f logs/STOP ]; then echo "STOP file found - exiting $(date '+%F %T')" | tee -a $STATUS; break; fi
  bid=${c%_*}; dir=${c##*_}
  d=$CFD/cases/$c
  if [ -f $d/DONE ]; then echo "$c already done - skipped" | tee -a $STATUS; continue; fi
  echo "$(date '+%F %T') $c START" | tee -a $STATUS
  if [ ! -f $d/MESHED ]; then
    python3 02_make_case.py $bid $dir --iters $ITERS --avg $AVG --write 500 --np 8 || { echo "$c make FAILED" | tee -a $STATUS; continue; }
  fi
  ( cd $d && ./Allrun )
  rc=$?
  echo "$(date '+%F %T') $c solver rc=$rc  $(cat $d/log.timing 2>/dev/null | tr '\n' ' ')  cells=$(grep -m1 'cells:' $d/log.checkMesh | awk '{print $2}')" | tee -a $STATUS
  python3 03_post.py $c >> logs/post_$c.log 2>&1 && echo "$c post OK" | tee -a $STATUS || echo "$c post FAILED (see logs/post_$c.log)" | tee -a $STATUS
  if [ "$c" = "B50_0" ] || [ "$c" = "B50_90" ]; then
    python3 04_validate_caarc.py >> logs/post_$c.log 2>&1 && echo "B50 validation OK" | tee -a $STATUS
  fi
  [ $rc -eq 0 ] && touch $d/DONE
done
echo "queue finished $(date '+%F %T')" | tee -a $STATUS
