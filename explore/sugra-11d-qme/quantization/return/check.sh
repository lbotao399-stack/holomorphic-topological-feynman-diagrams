#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IB replay.py
python3 -IB quotient.py
python3 -IB four/cores.py | cmp - four/cores.log
python3 -IB four/point.py | cmp - four/point.log
python3 -IB ../wall/mixed/replay.py
for script in ../wall/eight-full/{replay,triality,multiple} ../wall/paths9/frame; do
    python3 -IB "$script.py" | cmp - "$script.log"
done
