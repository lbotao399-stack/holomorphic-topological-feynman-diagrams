#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for program in one seven; do
    "${CXX:-c++}" -O3 -std=c++17 "$program.cpp" -o "$tmp/$program"
done
"${PYTHON:-python3}" -IB verify.py "$tmp/one" "$tmp/seven" "${WORKERS:-3}"
