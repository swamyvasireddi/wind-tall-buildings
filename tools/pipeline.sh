#!/bin/bash
# Lead-engineer pipeline (detached): finish the running 2-D rerun, then the six 3-D production runs,
# then the remaining 2-D URANS runs, then refresh the FEM response grid / dashboard data.
# Log: /mnt/d/wind_tall_buildings/logs/pipeline.log
P=/mnt/d/wind_tall_buildings
mkdir -p $P/logs $P/cfd/logs
log() { echo "$(date '+%F %T') $*" | tee -a $P/logs/pipeline.log; }
log "pipeline start"
while pgrep -f 'run_2d.sh' >/dev/null; do sleep 30; done          # the 2-D B100_0 rerun started by the CFD agent
log "2D B100_0 rerun finished"
cd $P/cfd && bash run_queue.sh > logs/queue.log 2>&1
log "3D queue finished: $(tail -1 logs/queue_status.txt)"
bash $P/fem/run_all.sh 3 > $P/logs/fem_after_3d.log 2>&1 && log "FEM response grid refreshed (after 3D)"
cd $P/cfd && bash run_2d.sh B50_0 B50_90 B100_45 BK_0 BK_60 >> logs_2d.txt 2>&1
log "2D URANS runs finished"
bash $P/fem/run_all.sh 3 > $P/logs/fem_final.log 2>&1 && log "FEM response grid refreshed (final)"
log "pipeline finished"
