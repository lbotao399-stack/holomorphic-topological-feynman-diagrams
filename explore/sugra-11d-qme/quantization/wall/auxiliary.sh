#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for name in inserted virtual/virtual virtual/e8/verify virtual/e8/twenty/verify planes skew8 shear8 two8; do
    python3 -IB "$name.py" | cmp - "$name.log"
    echo "$name passed"
done
bash root/replay.sh
echo 'single root passed'
bash pairs18/replay.sh | cmp - pairs18/replay.log
echo 'binary colours passed'
bash tetra18/replay.sh | cmp - tetra18/replay.log
echo 'tetrahedron colour tests passed'
for model in cyclic19 old18 marked19 marked22 action22 point8 transfer descend22 minimal; do
    bash "$model/replay.sh" | cmp - "$model/replay.log"
    echo "$model passed"
done
python3 -IB - <<'PY'
import os
from pathlib import Path
import subprocess
import tempfile

with tempfile.TemporaryDirectory() as tmp:
    for name in ['couplings', 'sixslot', 'skew6', 'order8']:
        exe = Path(tmp) / name
        subprocess.run([os.getenv('CXX', 'c++'), '-std=c++17', '-O3', name+'.cpp', '-o', exe], check=True)
        actual = subprocess.check_output([exe])
        assert actual == Path(name+'.log').read_bytes()
        print(name, 'passed', flush=True)
PY
if [[ "$*" == "--large" ]]; then
    bash support20/replay.sh | cmp - support20/replay.log
    echo 'scalar comparison passed'
    bash h119/replay.sh | cmp - h119/replay.log
    echo 'one-vector comparison passed'
    bash compatible.sh
fi
