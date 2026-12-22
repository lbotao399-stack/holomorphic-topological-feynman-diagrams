#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IB determinant.py | cmp - determinant.log
printf '%s\n' 'The twenty scalar joining pivots agree.'
python3 -IB frame.py | cmp - frame.log
python3 -IB frame.py 997 | sed '1s/997/1009/' | cmp - frame.log
printf '%s\n' 'All 54 frame tests agree at both primes.'
