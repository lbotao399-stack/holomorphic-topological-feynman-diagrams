#!/bin/zsh
# exact + mod-p ranks for U(1) theories at Jw in [$2,$3] with order-6 kernels; usage: run_u1_hi.sh THEORY JWMIN JWMAX
cd ${0:A:h}
export PYTHONPATH=/Users/libotao/Library/Python/3.13/lib/python/site-packages
export PYTHONPYCACHEPREFIX=/private/tmp/claude-501/s/967021505960/scratchpad/pyc
for J in $(seq $2 $3); do
  python3 ilevel.py $1 $J --primes 0,2147483647 --level 1 --kernel-order 6 --out runs/$1_$J.json > runs/$1_$J.log 2>&1 || echo "FAIL $1 $J"
done
echo "done $1"
