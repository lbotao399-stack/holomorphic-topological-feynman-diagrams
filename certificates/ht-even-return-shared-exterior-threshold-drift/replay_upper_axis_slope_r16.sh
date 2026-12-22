#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c upper_axis_slope_r16.sha256
for f in upper_axis_slope_drift.py upper_axis_slope_r64.py upper_axis_slope_rootelim.py; do
    python3 "$f" axis_exterior_portable.json
done
