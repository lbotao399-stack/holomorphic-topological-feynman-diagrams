#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IB determinant.py | cmp - determinant.log
printf '%s\n' 'The twenty scalar joining pivots agree.'
