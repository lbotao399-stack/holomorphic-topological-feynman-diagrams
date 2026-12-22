#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -IB verify.py >"$tmp/actual"
${CXX:-c++} -std=c++17 -O3 action.cpp -o "$tmp/action"
"$tmp/action" < action.txt >>"$tmp/actual"
python3 -IB relation.py >>"$tmp/actual"
cmp "$tmp/actual" replay.log
