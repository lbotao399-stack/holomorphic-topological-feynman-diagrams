#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${PYTHON:-python3}" -IB check.py
"${PYTHON:-python3}" -IB project.py
