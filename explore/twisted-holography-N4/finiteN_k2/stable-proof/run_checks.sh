#!/bin/zsh
# Sequential guarded replays: diagram model (n<=6), native comparisons, injectivity data.
until grep -q "SCAN2_DONE\|stopped by operator (time budget)" full_scan.log; do sleep 5; done
./guard2.sh diagram_checks_n6.log 1150 2400 python3 diagram_checks.py 6 5 > /dev/null
PYTHONPATH=/Users/libotao/Library/Python/3.13/lib/python/site-packages ./guard2.sh native_checks.log 1150 2400 python3 native_checks.py > /dev/null
./replay_injectivity.sh
echo ALL_DONE >> injectivity_runs.log
