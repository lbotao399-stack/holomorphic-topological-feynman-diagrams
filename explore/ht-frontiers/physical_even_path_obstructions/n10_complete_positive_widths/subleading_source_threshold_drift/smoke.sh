#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
leading=../limiting_source_roots/limiting_descartes.py
t=$(mktemp -d)
trap 'rm -rf -- "$t"' EXIT
python check_drift_roots.py --leading "$leading" --receipts tensors --refine-leading refined > "$t/drift.log"
cmp "$t/drift.log" refined/drift_refined.log
head -n 2 "$t/drift.log"
python onset.py --drift-checker check_drift_roots.py --leading "$leading" --receipts tensors --refined refined --majorants onset_majorants.json > "$t/onset.log"
cmp "$t/onset.log" onset.log
cat "$t/onset.log"
python onset_sharp.py --drift-checker check_drift_roots.py --leading "$leading" --receipts tensors --refined refined --majorants onset_majorants.json > "$t/onset_sharp.log"
grep -qx 'First sufficient tested dyadic exponent 52 r >= 4503599627370496' "$t/onset_sharp.log"
cat "$t/onset_sharp.log"
