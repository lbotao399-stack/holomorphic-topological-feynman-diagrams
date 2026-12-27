#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1:-}" in
    ""|--full) ;;
    *) echo 'usage: sh replay.sh [--full]' >&2; exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=${PYTHON:-python3}
work=$(mktemp -d)
trap 'for f in "$work/result" "$work/single" "$work/single1013"; do if test -f "$f"; then unlink "$f"; fi; done; rmdir "$work"' EXIT
check() {
    log=$1
    shift
    "$@" > "$work/result"
    diff "$log" "$work/result"
    echo "matched $log"
}
check abelian.log "$PY" -Bu abelian.py
check one.log "$PY" -Bu one.py
check scalar1009.log "$PY" -Bu scalar.py --prime 1009
check scalar1009.log "$PY" -Bu scalar.py --prime 1013
check strict/check.log "$PY" -IBu strict/certify.py
"$PY" -Bu three/certify.py
if [ "${1:-}" = --full ]; then
    check one-frame.log "$PY" -Bu one.py --rank --frame
    c++ -std=c++20 -O3 single.cpp -o "$work/single"
    check single.log "$work/single"
    check double.log "$work/single" 2
    c++ -std=c++20 -O3 -DPRIME=1013 single.cpp -o "$work/single1013"
    check single1013.log "$work/single1013"
    (
        cd three
        "$PY" -Bu check_preceding.py --ranks
        check incoming.log "$PY" -Bu incoming.py
        "$PY" -Bu certify.py --frames --low --benchmarks
        check transfer/test3.log "$PY" -Bu transfer/work.py 3 5
        check transfer/long3.log "$PY" -Bu transfer/work.py 3 6 12 6 8
    )
    check strict/preceding.log "$PY" -Bu strict/preceding.py all
    check strict/top.log "$PY" -Bu strict/transfer.py top
    check strict/4.log "$PY" -Bu strict/transfer.py 4
    check strict/5.log "$PY" -Bu strict/transfer.py 5
    check four/check.log "$PY" -IBu four/certify.py
    check five/check.log "$PY" -IBu five/certify.py
fi
