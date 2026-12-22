#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/test" "$work/weights"; rmdir "$work"' EXIT
python3 -IB triple-weights.py >"$work/weights"
for prime in 1009 1013; do
    for part in frame pole low exchange last; do
        c++ -std=c++17 -O3 -DPRIME=$prime "triple-$part.cpp" -o "$work/test"
        "$work/test" <"$work/weights"
    done
done
