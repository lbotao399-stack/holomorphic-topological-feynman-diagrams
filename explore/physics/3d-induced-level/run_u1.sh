#!/bin/zsh
# exact (Q) and mod-p ranks for U(1) theories, all Jw <= $2 ; usage: run_u1.sh THEORY JWMAX [KORDER]
cd ${0:A:h}
export PYTHONPATH=/Users/libotao/Library/Python/3.13/lib/python/site-packages
export PYTHONPYCACHEPREFIX=/private/tmp/claude-501/s/967021505960/scratchpad/pyc
K=${3:-4}
for J in $(seq 1 $2); do
  python3 ilevel.py $1 $J --primes 0,2147483647 --level 1 --kernel-order $K --out runs/$1_$J.json > runs/$1_$J.log 2>&1 || echo "FAIL $1 $J"
done
echo "done $1"
