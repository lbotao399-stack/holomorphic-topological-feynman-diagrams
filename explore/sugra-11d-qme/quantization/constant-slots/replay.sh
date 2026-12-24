#!/bin/sh
set -eu
base=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
cd "$base"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for test in highest lowering ward-twists; do
    "${PYTHON:-python3}" -IB "$test.py" > "$work/$test"
    cmp "$work/$test" "$test.log"
done
for prime in 1009 1013; do
    "${PYTHON:-python3}" -IB vertical/rank-two.py --prime "$prime" > "$work/vertical-$prime"
    cmp "$work/vertical-$prime" vertical/rank-two.log
    "${PYTHON:-python3}" -IB normal/normal.py --prime "$prime" > "$work/normal-$prime"
    cmp "$work/normal-$prime" normal/normal.log
done
sh ward-three.sh > "$work/cubic"
cmp "$work/cubic" ward-three.log
