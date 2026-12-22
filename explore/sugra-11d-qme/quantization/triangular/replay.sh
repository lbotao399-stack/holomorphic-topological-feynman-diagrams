#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 -IB marks.py
python3 -IB transverse.py > "$d/profiles"
for flags in '' '-DSECOND'
do
    c++ -std=c++17 -O3 -march=native $flags trank.cpp -o "$d/rank"
    "$d/rank" 1 6 < "$d/profiles" 2> "$d/record" || { cat "$d/record" >&2; exit 1; }
done
