#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for check in rank2 chart origin; do
    python3 -IB "$check.py" | cmp - "$check.log"
    printf '%s\n' "$check passed"
done
