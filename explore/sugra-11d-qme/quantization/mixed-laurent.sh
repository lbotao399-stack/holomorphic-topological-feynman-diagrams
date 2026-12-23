#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -std=c++20 -Wall -Wextra -O3 mixed-laurent.cpp -o "$tmp/rank"
test_poles() {
    "${PYTHON:-python3}" -IB mixed-laurent.py "$@" > "$tmp/input"
    "$tmp/rank" < "$tmp/input"
}
test_poles 1 0 1
test_poles 1 12 1
test_poles 3 12 1
test_poles 5 12 10
test_poles 7 12 11
test_poles 1 16 1
test_poles 3 16 13
test_poles 5 16 13
test_poles 7 16 14
test_poles 11 0 4
