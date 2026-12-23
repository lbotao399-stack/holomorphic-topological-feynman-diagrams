#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/axis"
"${CXX:-c++}" -std=c++20 -O3 area22.cpp -o "$work/area22"
"$work/area22" "$work/words22.txt"
"${CXX:-c++}" -std=c++20 -O3 zfifth.cpp -o "$work/zfifth"
"${CXX:-c++}" -std=c++20 -O3 overlap.cpp -o "$work/overlap"
"${CXX:-c++}" -std=c++20 -O3 -DAXIS overlap.cpp -o "$work/axis/overlap"
python3 -IB overlap.py "$work"
