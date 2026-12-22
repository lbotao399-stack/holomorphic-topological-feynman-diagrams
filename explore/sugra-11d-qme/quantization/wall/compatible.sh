#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
for name in intersection relations; do
    python3 -IB "$name.py" | cmp - "$name.log"
    echo "$name passed"
done
"${CXX:-c++}" -std=c++17 -O3 diagonal.cpp -o "$build/diagonal"
for h in 4 5; do
    "$build/diagonal" "$h" >> "$build/diag"
done
cmp diagonal.log "$build/diag"
echo 'diagonal passed'
"${CXX:-c++}" -std=c++17 -O3 pairrank.cpp -o "$build/pairrank"
python3 -IB pairrank.py > "$build/weights"
"$build/pairrank" < "$build/weights" > "$build/ranks"
python3 -IB pairrank.py "$build/ranks" | cmp - pairrank.log
echo 'compatibility passed'
