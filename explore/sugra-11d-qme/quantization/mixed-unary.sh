#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
flags=()
case "$(uname)" in
  Darwin) flags=(-framework Accelerate);;
  *) if [ -n "${CBLAS_LIBS:-}" ]; then flags=(-DMIXED_PANEL_CBLAS $CBLAS_LIBS); fi;;
esac
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra mixed-unary.cpp -o "$tmp/ideal"
"$tmp/ideal"
"${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra quadratic/regular/seventh.cpp "${flags[@]}" -o "$tmp/seventh"
echo 'T n h 7 4 7'
"$tmp/seventh" 7 4 7 -20 20
