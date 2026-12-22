#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -ge 1
grep -Fx "PASS eight exact parity points including P(0,1)=3/4" "$1" >/dev/null
shift
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
printf 'mode 24 low native slice\n'
timeout 5s node "$base/ht-dn-j24-native-residue-low.js" 24 24 >"$work/j24-low.json"
printf 'mode 24 high native slice\n'
timeout 5s node "$base/ht-dn-j24-native-residue-high.js" 24 24 >"$work/j24-high.json"
printf 'native slice hashes\n'
(cd "$work"; sha256sum j24-low.json j24-high.json)
printf 'mode 24 exact physical regional checker at X0=1/64\n'
timeout 5s python "$base/ht-dn-j24-regional-fence.py" "$work/j24-low.json" "$work/j24-high.json"
if [ "$#" -eq 1 ]; then
  test -d "$1"
  cp "$work/j24-low.json" "$work/j24-high.json" "$1/"
fi
