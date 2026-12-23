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
for program in seventh seventh-stream; do
  "${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra "$program.cpp" "${flags[@]}" -o "$dir/$program"
done
echo 'T=9 n=9 h=6 incoming [0,8]'
"$dir/seventh-stream" 9 9 6 0 8 160 60000000 96 1 0
echo 'T=9 n=9 h=6 both [-8,0]'
"$dir/seventh" 9 9 6 -8 0
echo 'T=9 n=9 h=6 both [5,8]'
"$dir/seventh" 9 9 6 5 8
