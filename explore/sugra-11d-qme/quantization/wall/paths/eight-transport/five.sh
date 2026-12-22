#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB tagged.py > "$work/relations"
for p in 1009 1013; do
  echo "prime $p"
  for name in three tagged extend low; do
    "${CXX:-c++}" -std=c++17 -O3 -DPRIME=$p -DFIFTH=1 "$name.cpp" -o "$work/test"
    "$work/test" < "$work/relations"
  done
done
