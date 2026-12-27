#!/bin/sh
set -eu
base=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
cd "$base"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
case "${1:-}" in
  ""|--frames) ;;
  *) echo "usage: sh replay.sh [--frames]" >&2; exit 2 ;;
esac
"${PYTHON:-python3}" -IB ../normal/five-witness.py > "$work/witnesses"
cmp "$work/witnesses" ../normal/five-witness.log
"${PYTHON:-python3}" -IB incoming_check.py > "$work/incoming"
cmp "$work/incoming" incoming_check.log
for prime in 1009 1013; do
    if [ "${1:-}" != --frames ]; then
        "${PYTHON:-python3}" -IB ../normal/five.py --prime "$prime" > "$work/upper-$prime"
        cmp "$work/upper-$prime" ../normal/five.log
    fi
    "${PYTHON:-python3}" -IB two_waves.py --prime "$prime" > "$work/frame-$prime"
    "${PYTHON:-python3}" -IB two_waves.py --prime "$prime" --marked >> "$work/frame-$prime"
    cmp "$work/frame-$prime" two_waves.log
done
