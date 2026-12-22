#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB bracket.py > "$work/relations"
for p in 1009 1013; do
  python3 -IB support.py "$p"
  "${CXX:-c++}" -std=c++17 -O3 -DPRIME=$p check.cpp -o "$work/check"
  "$work/check" < "$work/relations"
done
