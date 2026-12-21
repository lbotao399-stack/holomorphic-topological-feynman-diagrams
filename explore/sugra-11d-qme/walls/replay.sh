#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT
for name in physical transfer direct k3 estring usp ewheel lattice worldsheet
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
for name in chain ward
do
    "${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -pedantic "$name.cpp" -o "$tmpdir/$name"
    "$tmpdir/$name" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
