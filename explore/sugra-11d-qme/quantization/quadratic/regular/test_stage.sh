#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular.cpp -o "$work/regular"
"$work/regular" --coefficients 6 | python3 -IB coefficients.py "$@"
for k in "3 -10 10" "11 -10 6" "11 7 12" "15 -10 12"; do
  set -- $k
  echo "exterior $1 signed range $2 $3"
  "$work/regular" 11 "$1" 0 "$2" "$3" 1 40 0 1 0 128
done
for m in 1 2 3; do
  for n in 2 6; do
    echo "radial level $m exterior $n"
    "$work/regular" 11 "$n" $((1-4*m)) -20 20 1 40 0 1 0 128
  done
done
