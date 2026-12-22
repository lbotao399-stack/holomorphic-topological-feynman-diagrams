#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -ge 1
grep -Fx "PASS eight exact parity points including P(0,1)=3/4" "$1" >/dev/null
shift
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
printf 'mode 26 low native slice\n'
timeout 5s node "$base/ht-dn-j26-native-residue-low.js" 26 26 >"$work/j26-low.json"
printf 'mode 26 high native slice\n'
timeout 5s node "$base/ht-dn-j26-native-residue-high.js" 26 26 >"$work/j26-high.json"
printf 'native slice hashes\n'
(cd "$work"; sha256sum j26-low.json j26-high.json)
printf 'mode 26 exact physical regional checker at X0=1/64\n'
timeout 5s python "$base/ht-dn-j26-regional-fence.py" "$work/j26-low.json" "$work/j26-high.json"
if [ "$#" -eq 1 ]; then
  test -d "$1"
  cp "$work/j26-low.json" "$work/j26-high.json" "$1/"
fi
