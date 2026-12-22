#!/bin/sh
set -eu
cd "$(dirname "$0")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT HUP INT TERM
r=13
while [ "$r" -le 31 ]; do
  [ "$r" -le 19 ] && checker=check13_19.py || checker=check20_31.py
  for stage in guards cubic; do
    PYTHONDONTWRITEBYTECODE=1 python3 -u "$checker" axis_exterior_portable.json "$r" "$stage" > "$out/$stage$r.log"
  done
  r=$((r+1))
done
manifest="$(pwd)/REPLAY_SHA256SUMS"
(cd "$out"; sha256sum -c "$manifest")
