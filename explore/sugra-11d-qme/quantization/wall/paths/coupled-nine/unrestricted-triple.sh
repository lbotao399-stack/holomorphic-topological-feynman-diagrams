#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/test"; rmdir "$work"' EXIT
for prime in 1009 1013; do
    echo "Prime $prime"
    for part in triple-low triple-exchange unrestricted-overlap; do
        c++ -std=c++17 -O3 -DPRIME=$prime -DALL_TRIPLE "$part.cpp" -o "$work/test"
        "$work/test"
    done
done
