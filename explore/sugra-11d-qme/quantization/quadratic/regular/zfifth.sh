#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -std=c++20 -O3 zfifth.cpp -o "$tmp/zfifth"
python3 -IB zfifth.py "$tmp/zfifth" "$tmp"
"$tmp/zfifth" positive < "$tmp/row"
"$tmp/zfifth" joint < "$tmp/row"
