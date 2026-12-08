#!/bin/zsh
# Full relative BG complex, s distinct even letters, Q = 0; each run under its own guard.
for kN in "1 0" "1 1" "1 2" "1 3" "2 0" "2 1" "2 2" "3 0" "3 1"; do
  for s in 1 2 3 4 5 6 7; do
    ./guard.sh tmp_run.log 600 3000 python3 multilinear_bg.py ${=kN} $(printf '0%.0s' $(seq 1 $s)) > /dev/null
    cat tmp_run.log >> full_scan.log
    grep -q "GUARD: killed" tmp_run.log && break
  done
done
rm -f tmp_run.log
