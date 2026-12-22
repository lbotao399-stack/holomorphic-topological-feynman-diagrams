#!/bin/bash
set -eu
cd "$(dirname "$0")"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
python3 -IB characters.py
"${CXX:-c++}" -O2 -std=c++17 bracket.cpp -o "$build/bracket"
"$build/bracket" 18 <bracket18.txt
"$build/bracket" 19 <bracket19.txt
