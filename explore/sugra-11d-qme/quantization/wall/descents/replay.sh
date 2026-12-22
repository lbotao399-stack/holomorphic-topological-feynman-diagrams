#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IB check.py
python3 -IB - <<'PY'
from pathlib import Path
import subprocess
import os
import tempfile

with tempfile.TemporaryDirectory() as tmp:
    exe = Path(tmp) / 'descend'
    subprocess.run([os.getenv('CXX', 'c++'), '-std=c++17', '-O3', 'descend.cpp', '-o', exe], check=True)
    with open('columns.txt') as columns:
        subprocess.run([exe], stdin=columns, check=True)
PY
