#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for name in cubic doubled; do
    python3 -IB "$name.py" | cmp - "$name.log"
    echo "$name passed"
done
for name in action/replay action/support action/marked/replay kernel/replay kernel/transport; do
    bash "$name.sh" | cmp - "$name.log"
    echo "$name passed"
done
bash seventeen/replay.sh
python3 -IB - <<'PY'
import os
from pathlib import Path
import subprocess
import tempfile

with tempfile.TemporaryDirectory() as tmp:
    for name in ['height', 'descendant']:
        exe = Path(tmp) / name
        subprocess.run([os.getenv('CXX', 'c++'), '-std=c++17', '-O3', name+'.cpp', '-o', exe], check=True)
        actual = subprocess.check_output([exe])
        assert actual == Path(name+'.log').read_bytes()
        print(name, 'passed', flush=True)
PY
for name in support h1 descents; do
    bash "$name/replay.sh" | cmp - "$name/replay.log"
    echo "$name passed"
done
