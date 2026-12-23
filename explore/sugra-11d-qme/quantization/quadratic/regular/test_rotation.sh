#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular.cpp -o "$work/regular"
for T in 7 9 11; do
  if [ "$T" = "11" ]; then h=-3; else h=1; fi
  echo "T $T exterior 6 initial h $h"
  "$work/regular" "$T" 6 "$h" -20 20 1 40 0 1 0 128 3
done
