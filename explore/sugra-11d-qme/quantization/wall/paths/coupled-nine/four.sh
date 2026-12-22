#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/test" "$work/weights"; rmdir "$work"' EXIT
python3 -IB four-weights.py >"$work/weights"
for prime in 1009 1013; do
    c++ -std=c++17 -O3 -DPRIME=$prime four.cpp -o "$work/test"
    "$work/test" <"$work/weights"
    c++ -std=c++17 -O3 -DPRIME=$prime four-exchange.cpp -o "$work/test"
    "$work/test"
done
