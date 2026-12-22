#!/bin/sh
set -eu
cd "$(dirname "$0")"
for p in 1009 1013; do
  python3 -IB check.py "$p"
  python3 -IB hooks.py "$p"
done
