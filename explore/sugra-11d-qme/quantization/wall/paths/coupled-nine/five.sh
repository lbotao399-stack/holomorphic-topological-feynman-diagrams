#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/test" "$work/weights"; rmdir "$work"' EXIT
python3 -IB five-weights.py >"$work/weights"
for prime in 1009 1013; do
    c++ -std=c++17 -O3 -DPRIME=$prime five.cpp -o "$work/test"
    "$work/test" <"$work/weights"
done
