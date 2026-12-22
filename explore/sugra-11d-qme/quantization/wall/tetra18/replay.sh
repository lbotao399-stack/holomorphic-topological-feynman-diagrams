#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${PYTHON:-python3}" -IB verify.py
