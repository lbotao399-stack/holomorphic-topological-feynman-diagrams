#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for name in ward_twelve seven_plane rank_four review/dims review/waves eleventh lift hodge/check hodge/genus_two separate fullrank tangent tangent_low tangent_identity
do
    log=$name
    if [[ $name == review/waves ]]; then log=review/exact; fi
    python3 -IB "$name.py" | cmp - "$log.log"
    printf '%s PASS\n' "$name"
done
