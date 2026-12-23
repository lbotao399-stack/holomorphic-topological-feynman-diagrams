#!/usr/bin/env bash
set -eu -o pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
flags=()
case "$(uname)" in
  Darwin) flags=(-framework Accelerate);;
  *) if [ -n "${CBLAS_LIBS:-}" ]; then flags=(-DMIXED_PANEL_CBLAS $CBLAS_LIBS); fi;;
esac
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra seventh.cpp "${flags[@]}" -o "$work/seventh"
for args in '7 5 6' '7 9 6' '7 13 6' '9 5 6' '9 13 6' '9 3 8' '9 15 8'; do
  echo "T n h $args"
  "$work/seventh" $args -20 20
done
