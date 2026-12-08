#!/bin/zsh
# usage: scan_ml.sh k N smax  -> multilinear BG Delta-cohomology, even letters, s = 1..smax
for s in $(seq 1 $3); do python3 multilinear_bg.py $1 $2 $(printf '0%.0s' $(seq 1 $s)); done
