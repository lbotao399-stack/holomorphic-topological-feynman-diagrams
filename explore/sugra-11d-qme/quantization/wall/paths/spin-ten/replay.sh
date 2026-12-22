#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB first.py
python3 -IB edges.py
for p in 1009 1013; do
  echo "prime $p"
  "${CXX:-c++}" -O3 -std=c++17 -DPRIME=$p lowtriple.cpp -o "$work/test"
  "$work/test"
done
