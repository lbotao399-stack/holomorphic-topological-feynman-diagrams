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
echo 'T=9 n=7 h=8 outgoing [-1,4]'
"$dir/seventh-stream" 9 7 8 -1 4 192 60000000 96 -1 7500
echo 'T=9 n=7 h=8 incoming [-7,0]'
"$dir/seventh-stream" 9 7 8 -7 0 192 60000000 96 1 7500
echo 'T=9 n=7 h=8 both [5,5]'
"$dir/seventh" 9 7 8 5 5 1 40 0 192 1 60000000 0 1 1 0 20 7500 1
echo 'T=9 n=7 h=8 both [6,8]'
"$dir/seventh" 9 7 8 6 8 1 40 0 192 1 60000000 0 1 1 0 20 7500 1
