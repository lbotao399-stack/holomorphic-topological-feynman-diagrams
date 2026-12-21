#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for name in ward bracket yangian vanishing quotient reduced projections soft_sp soft_core soft_k4 triality endpoint stokes highest path_heat triangular
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
PYTHONPATH=../../../../../code python3 -B reduction.py | cmp - reduction.log
printf 'reduction PASS\n'
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
if [[ -z ${GMP_PREFIX:-} ]] && command -v brew >/dev/null; then
    GMP_PREFIX=$(brew --prefix gmp)
fi
if [[ -n ${GMP_PREFIX:-} ]]; then
    export CPLUS_INCLUDE_PATH="$GMP_PREFIX/include${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
    export LIBRARY_PATH="$GMP_PREFIX/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"
fi
clang++ -std=c++17 -O3 -ftrapv -Wno-unqualified-std-cast-call marked.cpp -lgmpxx -lgmp -o "$build/marked"
python3 -IB marked.py "$build/marked" | cmp - marked.log
printf 'marked PASS\n'
clang++ -O3 -std=c++17 -ftrapv ../../third-order/constant-forms/planar-nine/evaluate.cpp -o "$build/K"
python3 -IB fifth.py "$build/marked" "$build/K" | cmp - fifth.log
printf 'fifth PASS\n'
