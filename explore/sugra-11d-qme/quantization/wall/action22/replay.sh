#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -IB support.py
python3 -IB pencil.py
