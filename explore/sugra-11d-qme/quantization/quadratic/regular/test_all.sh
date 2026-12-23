#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -std=c++20 -O3 regular.cpp -o "$work/regular"
"$work/regular" 11 7 0 -4 8 1 40 0 1 1 128
"$work/regular" 11 7 0 -2 1 1 40 0 1 0 192
"$work/regular" 11 7 0 1 9 1 40 0 1 -1 192
