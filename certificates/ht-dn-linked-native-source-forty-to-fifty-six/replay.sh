#!/usr/bin/env bash
set -eu
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
python3 -u audit.py
for start in 40 42 44 46 48 50 52 54; do
  if [ "$start" -lt 48 ]; then file=check40_48.py; else file=check48_56.py; fi
  python3 -u "$file" "$start" > "$out/$start.log"
done
manifest="$(pwd)/REPLAY_SHA256SUMS"
(cd "$out"; sha256sum -c "$manifest")
