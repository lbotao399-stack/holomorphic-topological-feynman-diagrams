#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular.cpp -o "$work/regular"
for T in 7 9; do
  for n in 2 6; do
    for m in 0 1 2 3; do
      echo "T $T exterior $n radial $m"
      "$work/regular" "$T" "$n" $((1-4*m)) -20 20 1 40 0 1 0 128
    done
  done
done
