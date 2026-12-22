#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for p in 1009 1013; do
  "${CXX:-c++}" -std=c++17 -O3 -DPRIME=$p check.cpp -o "$work/check"
  "$work/check"
done
