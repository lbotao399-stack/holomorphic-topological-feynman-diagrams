#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB relations.py > "$work/relations"
for p in 1009 1013; do
  for name in four three extend two low; do
    "${CXX:-c++}" -std=c++17 -O3 -DPRIME=$p "$name.cpp" -o "$work/test"
    "$work/test" < "$work/relations"
  done
done
