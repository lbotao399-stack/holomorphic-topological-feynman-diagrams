#!/bin/bash
set -eu
cd "$(dirname "$0")"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
python3 -IB transport.py
"${CXX:-c++}" -O2 -std=c++17 four.cpp -o "$build/four"
"$build/four" <four.txt
"${CXX:-c++}" -O2 -std=c++17 iterated.cpp -o "$build/iterated"
"$build/iterated" 19 <iterated19.txt
"$build/iterated" 20 <iterated20.txt
