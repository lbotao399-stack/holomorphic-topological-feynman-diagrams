#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
P=${PYTHON:-python3}
case ${1:-smoke} in
 smoke)
    "$P" check_phase.py limiting_positive_roots_receipt.json compact_rate_receipt.json
    "$P" check_finite_counts.py
    "$P" check_finite_q.py fixed_source_receipt.json compact_rate_receipt.json limiting_positive_roots_receipt.json ;;
 regenerate-rates)
    mkdir -p work
    "$P" compact_majorant.py > work/rates.json
    cmp compact_rate_receipt.json work/rates.json || "$P" - <<'PY'
from pathlib import Path
import json
assert json.loads(Path("compact_rate_receipt.json").read_text())==json.loads(Path("work/rates.json").read_text())
PY
    "$P" check_phase.py limiting_positive_roots_receipt.json work/rates.json ;;
 *) echo "usage: bash run.sh {smoke|regenerate-rates}" >&2; exit 64 ;;
esac
