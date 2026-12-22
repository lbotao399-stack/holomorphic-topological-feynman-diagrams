#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${CXX:-c++}" -O3 -std=c++17 roots.cpp -o "$work/roots"
OPENBLAS_NUM_THREADS=1 python3 -IB table.py "$work/roots" "$@"
