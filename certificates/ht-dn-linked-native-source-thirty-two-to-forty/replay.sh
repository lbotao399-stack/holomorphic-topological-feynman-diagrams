#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
mkdir replay
for start in 32 34 36 38; do
  timeout --kill-after=2s 220s python3 -IB check.py "$start" > "replay/$start.log"
done
(cd replay; sha256sum -c ../REPLAY_SHA256SUMS)
