#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
dir="$(mktemp -d)"
trap 'rm -rf "$dir"' EXIT
flags=()
case "$(uname)" in
  Darwin) flags=(-framework Accelerate);;
  *) if [ -n "${CBLAS_LIBS:-}" ]; then flags=(-DMIXED_PANEL_CBLAS $CBLAS_LIBS); fi;;
esac
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra seventh.cpp "${flags[@]}" -o "$dir/seventh"
rank_case() {
  echo "case $*"
  "$dir/seventh" "$@"
}
rank_case 9 11 8 -5 0 1 40 0 192 0 150000000 0 1 0
rank_case 9 11 8 1 1 1 40 0 192 0 150000000 0 1 0
rank_case 9 11 8 2 2 1 40 0 192 0 140000000 0 1 0
rank_case 9 11 8 3 3 1 40 0 192 0 140000000 0 1 0
rank_case 9 11 8 4 4 1 40 0 192 0 140000000 0 1 0
rank_case 9 11 8 5 5 1 40 0 192 0 140000000 0 1 0
rank_case 9 11 8 6 8 1 40 0 192 0 150000000 0 1 0
