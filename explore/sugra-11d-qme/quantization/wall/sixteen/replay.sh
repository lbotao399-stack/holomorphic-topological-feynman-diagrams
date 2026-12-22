#!/bin/sh
set -eu
cd "$(dirname "$0")"
PYPATH="${PYTHON:-python3}"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
"$PYPATH" -IB verify.py >"$build"/verify.log
cmp "$build"/verify.log verify.log
"$PYPATH" -IB three_rows.py >"$build"/three_rows.log
cmp "$build"/three_rows.log three_rows.log
"$PYPATH" -IB low_action.py >"$build"/low_action.log
cmp "$build"/low_action.log low_action.log
"$PYPATH" -IB check18.py >"$build"/check18.log
cmp "$build"/check18.log check18.log
for task in action action18 pair16 chip rows16; do
    "${CXX:-c++}" -std=c++17 -O3 "$task".cpp -o "$build/$task"
    case "$task" in
      action|action18|pair16)
        "$build/$task" verify <"$task".txt >"$build/$task".txt 2>"$build/$task".log
        cmp "$build/$task".txt "$task".txt ;;
      chip)
        "$build/$task" >"$build/$task".log ;;
      rows16)
        "$build/$task" <"$task".txt >"$build/$task".log ;;
    esac
    cmp "$build/$task".log "$task".log
    echo "$task passed"
done
