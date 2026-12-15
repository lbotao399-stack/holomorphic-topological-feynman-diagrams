#!/bin/zsh
# Certificates for all simple cores of rank h <= 5, one guarded process per core, one at a time;
# logs certify_h*.log, data cores_h*.json.  Usage: ./run_certify.sh [exact|window|all]   (default all)
#   exact : h = 3, 4 and h = 5 cores 0..7: exact Fubini / compatibility-graph sets (tiers F1,C1,F2,C2), --rss 1500 (h<=4), 2800 (h=5; core 7 search exceeds 2800: verify_order.py)
#   window: window-3 supersets (reduction.Window): core 9 (F1w3,C1w3,C2w3, --rss 1500); core 10 (C1w3,C2w3, --rss 2800);
#           cores 10, 12, 8, 11, 13 (F1w3, --rss 2800, files *F.log, *F.json); core 9 (F1w3, 1000 orders, --rss 2800)
cd "$(dirname "$0")"
REPO=$(cd ../../.. && pwd)
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$REPO/code
g() { python3 $REPO/subject/atlas/guard.py --rss $1 --wall 1200 -- "${@:2}"; }
mode=${1:-all}
if [ "$mode" = exact ] || [ "$mode" = all ]; then
  g 1500 python3 -u certify_cores.py 3 0 1 300 40000 > certify_h3.log 2>&1
  g 1500 python3 -u certify_cores.py 4 0 3 300 40000 > certify_h4.log 2>&1
  for i in $(seq 0 7); do
    g 2800 python3 -u certify_cores.py 5 $i $((i+1)) 300 40000 > certify_h5_$i.log 2>&1
  done
fi
if [ "$mode" = window ] || [ "$mode" = all ]; then
  g 1500 python3 -u certify_cores.py 5 9 10 50 40000 F1w3,C1w3,C2w3 > certify_h5_9.log 2>&1
  g 2800 python3 -u certify_cores.py 5 10 11 50 40000 C1w3,C2w3 > certify_h5_10.log 2>&1
fi
if [ "$mode" = window ] || [ "$mode" = all ] || [ "$mode" = windowF ]; then
  for i in 10 12 8 11 13; do
    g 2800 python3 -u certify_cores.py 5 $i $((i+1)) 50 40000 F1w3 F > certify_h5_${i}F.log 2>&1
  done
  g 2800 python3 -u certify_cores.py 5 9 10 1000 400000 F1w3 F > certify_h5_9F.log 2>&1
fi
