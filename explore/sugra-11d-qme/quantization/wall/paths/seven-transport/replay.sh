#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB triples.py > "$work/four"
python3 -IB relations.py > "$work/three"
for p in 1009 1013; do
  "${CXX:-c++}" -std=c++17 -O3 -DPRIME=$p triples.cpp -o "$work/triples"
  "$work/triples" < "$work/four"
  "${CXX:-c++}" -std=c++17 -O3 -DPRIME=$p ordered.cpp -o "$work/ordered"
  "$work/ordered" < "$work/three"
done
