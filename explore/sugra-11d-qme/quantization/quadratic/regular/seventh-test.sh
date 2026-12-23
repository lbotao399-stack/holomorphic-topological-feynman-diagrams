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
for target in seventh-test seventh seventh-stream; do
  "${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra "$target.cpp" "${flags[@]}" -o "$dir/$target"
done
"$dir/seventh-test"
for opt in '0 60000000' '1 60000000' '1 0' '1 60000000 0 1 1 0 20 300 1'; do
  "$dir/seventh" 9 7 8 6 8 1 40 0 192 $opt > "$dir/out"
  grep '^level' "$dir/out" > "$dir/current"
  if [ ! -e "$dir/ref" ]; then cp "$dir/current" "$dir/ref"; fi
  cmp "$dir/ref" "$dir/current"
done
cat "$dir/ref"
python3 -IB seventh-stream-test.py "$dir/seventh" "$dir/seventh-stream" > "$dir/compare"
cmp seventh-stream-test.log "$dir/compare"
