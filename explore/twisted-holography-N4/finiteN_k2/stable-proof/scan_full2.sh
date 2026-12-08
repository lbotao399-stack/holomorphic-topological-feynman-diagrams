#!/bin/zsh
# Resumed scan (guard2.sh kills kernel children). k=1: s<=6; k>=2: up to the first guard kill.
for kN in "1 3" "2 0" "2 1" "2 2" "3 0" "3 1"; do
  for s in 1 2 3 4 5 6 7; do
    [[ ${kN[1]} == 1 && $s == 7 ]] && continue
    ./guard2.sh tmp_run.log 600 2400 python3 multilinear_bg.py ${=kN} $(printf '0%.0s' $(seq 1 $s)) > /dev/null
    cat tmp_run.log >> full_scan.log
    grep -q "GUARD: killed" tmp_run.log && break
  done
done
rm -f tmp_run.log
echo SCAN2_DONE >> full_scan.log
