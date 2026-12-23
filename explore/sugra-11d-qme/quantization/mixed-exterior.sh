#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
c++ -O3 -std=c++20 -Wall -Wextra mixed-regular.cpp -o "$tmp/rank"
pole() {
    python3 -IB mixed-exterior.py "$@" > "$tmp/input"
    echo "p $*"
    "$tmp/rank" < "$tmp/input"
}
pole 11 9 1
pole 11 10 1 7
for p in 11 10 9 8 7 6 5 4 3 2; do pole 11 5 "$p"; done
pole 11 5 1 0 1
pole 11 5 1 0 2
