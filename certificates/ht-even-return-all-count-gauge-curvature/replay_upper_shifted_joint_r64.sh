#!/bin/sh
set -eu
base=$(CDPATH= cd -P "$(dirname "$0")" && pwd)
cd "$base"
py=${PYTHON:-python3}
data=axis_exterior_portable.json
cells=0
for spec in early:11 last:4
do
    part=${spec%:*}
    count=${spec#*:}
    script="upper_shifted_${part}_y_joint_candidate.py"
    j=0
    while [ "$j" -lt "$count" ]; do
        "$py" -E -B "$script" "$data" "$j" guards
        "$py" -E -B "$script" "$data" "$j" shifted
        j=$((j + 1))
        cells=$((cells + 1))
    done
done
[ "$cells" -eq 15 ]
printf 'PASS: %s joint shifted guards and curvature cells\n' "$cells"
