#!/bin/zsh
# usage: guard.sh LOG MAXSEC MAXMB cmd...   (runs cmd, kills it on RSS > MAXMB or wall > MAXSEC)
LOG=$1; MAXSEC=$2; MAXMB=$3; shift 3
START=$(date +%s)
"$@" > $LOG 2>&1 &
PID=$!
PEAK=0
while kill -0 $PID 2>/dev/null; do
  RSS=$(ps -o rss= -p $PID,$(pgrep -P $PID | paste -sd, -) 2>/dev/null | awk "{s+=\$1} END{print s}")
  [[ -n $RSS ]] && (( RSS/1024 > PEAK )) && PEAK=$((RSS/1024))
  NOW=$(date +%s)
  if [[ -n $RSS ]] && (( RSS/1024 > MAXMB )); then kill -9 $PID; echo "GUARD: killed, RSS ${RSS}KB > ${MAXMB}MB" >> $LOG; fi
  if (( NOW-START > MAXSEC )); then kill -9 $PID; echo "GUARD: killed, wall > ${MAXSEC}s" >> $LOG; fi
  sleep 1
done
wait $PID; RC=$?
echo "GUARD: exit $RC, wall $(( $(date +%s)-START ))s, peak RSS ${PEAK}MB" >> $LOG
tail -3 $LOG
