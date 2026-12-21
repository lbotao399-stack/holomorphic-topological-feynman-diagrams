#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for name in traces disks signcheck
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
