#!/bin/sh
set -eu
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
for task in verify17 octics mixed; do
    "${PYTHON:-python3}" -IB "$task.py" >"$build/$task.log"
    cmp "$build/$task.log" "$task.log"
    echo "$task passed"
done
for task in pair17 three17 rows17; do
    "${CXX:-c++}" -std=c++17 -O3 "$task.cpp" -o "$build/$task"
    "$build/$task" <"$task.txt" >"$build/$task.log"
    cmp "$build/$task.log" "$task.log"
    echo "$task passed"
done
