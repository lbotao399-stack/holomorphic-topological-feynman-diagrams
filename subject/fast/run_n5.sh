#!/bin/zsh
# n = 5 check (FAST.md section 4): one guarded process per entry, sequential.
# usage: zsh run_n5.sh stored | extra [K] [SEED] [MAXW]     (appends to subject/fast/bench_n5.log)
REPO=${0:A:h:h:h}
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$REPO/code
LOG=$REPO/subject/fast/bench_n5.log
B=$REPO/subject/fast/bench_n5.py
G=$REPO/subject/atlas/guard.py
if [[ $1 == stored ]]; then
  : > $LOG
  for v in $(python3 $B list-stored); do
    out=$(python3 $G --rss 1800 --wall 300 -- python3 -u $B stored $v 2>&1)
    echo "$out" | grep -E "^stored" >> $LOG || echo "stored $v FAILED $(echo "$out" | tail -1)" >> $LOG
  done
elif [[ $1 == extra ]]; then
  K=${2:-60}; SEED=${3:-20261214}; MAXW=${4:-1200}
  for g in $(python3 $B list-extra $K $SEED $MAXW); do
    out=$(python3 $G --rss 1800 --wall 240 -- python3 -u $B extra $g $SEED 2>&1)
    echo "$out" | grep -E "^extra" >> $LOG || echo "extra $g FAILED $(echo "$out" | tail -1)" >> $LOG
  done
fi
