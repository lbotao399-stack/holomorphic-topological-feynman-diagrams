#!/usr/bin/env bash
# Reproduce the full-space restriction and support certificates.
set -euo pipefail
cd "$(dirname "$0")"
tempdir="$(mktemp -d)"
trap 'rm -rf "$tempdir"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
compare_python() {
    local path="$1"
    python3 -IB "$path.py" | cmp - "$path.log"
    echo "verified $path"
}
compare_cpp() {
    local path="$1"
    g++ -O3 -march=native -std=c++17 -fopenmp "$path.cpp" -o "$tempdir/check"
    "$tempdir/check" | cmp - "$path.log"
    echo "verified $path"
}
compare_python soft/check
compare_python spinor/rows
compare_python ward/frame
compare_cpp ward/six
(cd spinor && bash replay.sh 2>&1 | cmp - replay.log)
echo "verified spinor/replay"
compare_python support/residue
compare_python support/kernel
compare_python pencils/discriminant/discriminant
compare_python pencils/discriminant/crossing
compare_python kernel/branches
compare_cpp kernel/five
compare_cpp kernel/six
