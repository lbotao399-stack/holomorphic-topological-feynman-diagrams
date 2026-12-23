#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular/regular.cpp -o "$work/regular"
for T in 9 11; do
  for n in 10 14; do
    for m in 0 1 2 3 4 5 6 7 8 9; do
      if [ "$T" = 11 ] && [ "$m" = 0 ]; then continue; fi
      if [ $((2*T-4+n-4*m)) -lt 0 ]; then continue; fi
      echo "T $T exterior $n radial $m"
      "$work/regular" "$T" "$n" $((1-4*m)) -20 30 1 40 0 1 0 128
    done
  done
done
