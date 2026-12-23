#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 -Wall -Wextra mixed-normal.cpp -o "$tmp/check"
run() {
    "$tmp/check" "$@" > "$tmp/calls"
    python3 -IB mixed-normal.py < "$tmp/calls" > "$tmp/terms"
    "$tmp/check" "$@" 144 8 < "$tmp/terms"
}
run 7 3 6 -8 6 16 3
run 9 3 6 -8 7 19 3
