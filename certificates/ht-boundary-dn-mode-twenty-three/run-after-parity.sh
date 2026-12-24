#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -ge 1
grep -Fx "PASS eight exact parity points including P(0,1)=3/4" "$1" >/dev/null
shift
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
printf 'mode 23 low native slice\n'
timeout 5s node "$base/ht-dn-j23-native-residue-low.js" 23 23 >"$work/j23-low.json"
printf 'mode 23 high native slice\n'
timeout 5s node "$base/ht-dn-j23-native-residue-high.js" 23 23 >"$work/j23-high.json"
printf 'native slice hashes\n'
(cd "$work"; sha256sum j23-low.json j23-high.json)
printf 'mode 23 exact physical regional checker at X0=1/64\n'
timeout 5s python "$base/ht-dn-j23-regional-fence.py" "$work/j23-low.json" "$work/j23-high.json"
if [ "$#" -eq 1 ]; then
  test -d "$1"
  cp "$work/j23-low.json" "$work/j23-high.json" "$1/"
fi
