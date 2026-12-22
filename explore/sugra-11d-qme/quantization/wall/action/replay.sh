#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IB check.py
python3 -IB - <<'PY'
from pathlib import Path
import tempfile
import subprocess
import os

with tempfile.TemporaryDirectory() as tmp:
    exe = Path(tmp) / 'action'
    subprocess.run([os.environ.get('CXX','c++'), '-std=c++17', '-O3', 'action.cpp', '-o', exe], check=True)
    for file in ['small.txt','eleven.txt']:
        with open(file) as data:
            subprocess.run([exe], stdin=data, check=True)
PY
