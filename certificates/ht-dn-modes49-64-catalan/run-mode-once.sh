#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -eq 2
j="$1"
work="$2"
timeout 5s python "$base/ht-dn-Catalan-native.py" "$j" "$work"
(cd "$work"; sha256sum "j$j-low.json" "j$j-high.json")
timeout 5s python "$base/ht-dn-regional-fence.py" "$j" "$work/j$j-low.json" "$work/j$j-high.json"
