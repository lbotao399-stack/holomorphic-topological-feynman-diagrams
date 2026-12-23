#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular.cpp -o "$work/regular"
for m in 0 1 2 3 4 5 6; do
  echo "Weight 35, exterior ten at level $m"
  "$work/regular" 7 10 $((1-4*m)) -20 30 1 40 0 1 0 128
done
for pair in "2 5" "3 0"; do
  set -- $pair
  echo "Weight 65, exterior $1 with h = $2"
  "$work/regular" 13 "$1" "$2" -20 30 1 40 0 1 0 128
done
echo "Joint count six at weights 55 and 65, above level zero"
"$work/regular" 11 6 -3 -20 30 1 40 0 1 0 128 3 1
