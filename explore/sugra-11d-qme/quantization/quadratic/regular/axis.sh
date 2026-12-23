#!/bin/bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB axis.py "$work/row"
"${CXX:-c++}" -std=c++20 -O3 axis.cpp -o "$work/test"
"$work/test" < "$work/row"
