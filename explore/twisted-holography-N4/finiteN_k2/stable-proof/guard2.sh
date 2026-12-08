#!/bin/zsh
# guard.sh with child cleanup: usage guard2.sh LOG MAXSEC MAXMB cmd...  (kills cmd and all its descendants)
LOG=$1; MAXSEC=$2; MAXMB=$3; shift 3
START=$(date +%s)
"$@" > $LOG 2>&1 &
PID=$!
PEAK=0
desc() { local c; for c in $(pgrep -P $1); do echo $c; desc $c; done; }
killall_tree() { local p; for p in $(desc $PID) $PID; do kill -9 $p 2>/dev/null; done; }
while kill -0 $PID 2>/dev/null; do
  PIDS=$(echo $PID $(desc $PID) | tr ' ' ',')
  RSS=$(ps -o rss= -p $PIDS 2>/dev/null | awk "{s+=\$1} END{print s}")
  [[ -n $RSS ]] && (( RSS/1024 > PEAK )) && PEAK=$((RSS/1024))
  NOW=$(date +%s)
  if [[ -n $RSS ]] && (( RSS/1024 > MAXMB )); then killall_tree; echo "GUARD: killed, RSS ${RSS}KB > ${MAXMB}MB" >> $LOG; fi
  if (( NOW-START > MAXSEC )); then killall_tree; echo "GUARD: killed, wall > ${MAXSEC}s" >> $LOG; fi
  sleep 0.5
done
wait $PID; RC=$?
echo "GUARD: exit $RC, wall $(( $(date +%s)-START ))s, peak RSS ${PEAK}MB" >> $LOG
tail -3 $LOG
