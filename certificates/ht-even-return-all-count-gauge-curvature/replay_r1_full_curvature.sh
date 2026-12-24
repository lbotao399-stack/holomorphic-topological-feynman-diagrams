#!/bin/sh
# Replay the fixed-r=1 certificate from any current directory.
# Use sh replay_r1_full_curvature.sh with optional PYTHON=python3.
set -eu
base=$(CDPATH= cd -P "$(dirname "$0")" && pwd)
cd "$base"
py=${PYTHON:-python3}
json=axis_exterior_portable.json

# Ignore ambient Python flags: these checkers require live assertions.
# -B prevents writes to a local __pycache__.
"$py" -E -B upper_branch_gauge_curvature_early.py "$json"
"$py" -E -B early_upper_interior_gauge_curvature.py "$json"

cells=0
for spec in bridge_y4_dimensionless:7 interior_curvature_discriminator:1 middle_connection_dimensionless:3 middle_replacement_tube:2 upper_interior_dimensionless:5 first_onset_bridge_dimensionless:4 first_onset_bridge_replacement:4 final_onset_closure_dimensionless:8
do
    part=${spec%:*}
    count=${spec#*:}
    f="r1_${part}_candidate.py"
    j=0
    while [ "$j" -lt "$count" ]; do
        "$py" -E -B "$f" "$json" "$j" guards
        "$py" -E -B "$f" "$json" "$j" cubic
        j=$((j + 1))
        cells=$((cells + 1))
    done
done
[ "$cells" -eq 34 ]
printf 'PASS: two archived high-gauge replays and %s fixed-r=1 staged cells\n' "$cells"
