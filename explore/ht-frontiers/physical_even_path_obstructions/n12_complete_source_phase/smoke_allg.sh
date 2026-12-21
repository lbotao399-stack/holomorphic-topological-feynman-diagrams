#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
python check_r2_topology.py receipts --export > "$tmp/coefficients.json"
cmp "$tmp/coefficients.json" receipts/coefficient_box.json
python check_all_g_phase.py "$tmp/coefficients.json" > "$tmp/phase.txt"
cmp "$tmp/phase.txt" receipts/all_g_phase_receipt.txt
tail -4 "$tmp/phase.txt"
