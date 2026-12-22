#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PATH="/Library/TeX/texbin:$PATH"
exec python3 build_core_improved.py "$@"
