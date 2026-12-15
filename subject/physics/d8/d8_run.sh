#!/bin/bash
# d8_run.sh SCRIPT.py [args]: run one python script under the guard (rss 1500 MB, wall 1200 s), no bytecode.
R=/Users/libotao/claude_work/holomorphic-topological-feynman-diagrams
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH
export PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:$R/code
export PYTHONDONTWRITEBYTECODE=1
exec python3 -B $R/subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 -B "$@"
