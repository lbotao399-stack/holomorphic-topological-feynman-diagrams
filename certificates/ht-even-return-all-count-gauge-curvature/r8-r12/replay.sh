#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
mkdir replay
for r in 8 9 10 11 12; do
  for stage in guards cubic; do
    timeout --kill-after=2s 235s python3 -B check.py axis_exterior_portable.json "$r" "$stage" > "replay/$stage$r.log"
  done
done
(cd replay; sha256sum -c ../REPLAY_SHA256SUMS)
