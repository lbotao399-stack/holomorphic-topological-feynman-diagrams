#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d "${TMPDIR:-/tmp}/strict-jet-audit.XXXXXX")
cleanup() {
  for file in "$tmp/current" "$tmp/transverse"
  do
    if [ -f "$file" ]; then unlink "$file"; fi
  done
  rmdir "$tmp"
}
trap cleanup EXIT
for name in current transverse
do
  "${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -ftrapv "$name.cpp" -o "$tmp/$name"
done
python3 weights.py
python3 shear.py
python3 boundary.py "$tmp/transverse"
python3 cycles.py "$tmp/current"
python3 ledger.py
python3 heat.py
