#!/usr/bin/env bash
set -eu
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
python3 -u audit_dual.py
for start in 56 58 60 62; do python3 -u check.py "$start" >"$out/$start.log"; done
manifest="$(pwd)/REPLAY_SHA256SUMS"
(cd "$out"; sha256sum -c "$manifest")
