#!/bin/zsh
# Replay of the Y0REACH census: every shard under the guard, one job at a time; then the summary.
# Run from anywhere:  zsh subject/foundations/reach/y0_census_run.sh
cd "$(dirname "$0")/../../.."
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code
G="python3 subject/atlas/guard.py --rss 1500 --wall 1200 --"
S=subject/foundations/reach/y0_census.py
rm -f subject/foundations/reach/y0_census_D*.json subject/foundations/reach/y0_census_D*.log
for dn in "2 1" "2 2" "2 3" "2 4" "2 5" "2 6" "3 1" "3 2" "3 3" "3 4" "4 1" "4 2" "4 3" "5 1" "5 2" "5 3" "6 1" "6 2" "6 3" \
          "2 7 0:3600" "2 7 3600:7222" "3 5 0:2300" "3 5 2300:4600" "3 5 4600:6856" "4 4 0:900" "4 4 900:1350" "4 4 1350:1798"; do
  eval $G python3 $S sweep ${=dn} || echo "FAILED sweep $dn"
done
eval $G python3 $S peager || echo "FAILED peager"
eval $G python3 $S states || echo "FAILED states"
eval $G python3 $S summary
