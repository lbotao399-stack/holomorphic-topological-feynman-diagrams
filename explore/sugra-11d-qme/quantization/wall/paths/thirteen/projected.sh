#!/bin/sh
set -eu
base=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
cd "$base"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for test in bridge channels jacobi-triple coupled tail forced endpoint; do
    "${PYTHON:-python3}" -IB "$test.py" > "$work/$test"
    cmp "$work/$test" "$test.log"
done
