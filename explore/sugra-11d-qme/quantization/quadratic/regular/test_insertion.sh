#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular.cpp -o "$work/regular"
echo "Joint count six at weights 35 and 45"
"$work/regular" 7 6 1 -20 30 1 40 0 1 0 128 3 1
echo "Count seven at weight 55 above level zero"
"$work/regular" 11 7 -4 -20 20 1 40 0 1 0 128 3
