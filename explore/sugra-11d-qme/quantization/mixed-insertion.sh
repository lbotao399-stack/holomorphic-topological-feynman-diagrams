#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
    c++ -std=c++20 -O3 -Wall -Wextra "$1.cpp" -o "$tmp/$1"
}
compile mixed-laurent
compile mixed-regular
python3 -IB mixed-laurent.py 9 8 9 > "$tmp/data"
"$tmp/mixed-laurent" < "$tmp/data"
for pole in 3 2 1; do
    echo "n10 p $pole"
    python3 -IB mixed-exterior.py 9 9 "$pole" 8 > "$tmp/data"
    "$tmp/mixed-regular" < "$tmp/data"
done
