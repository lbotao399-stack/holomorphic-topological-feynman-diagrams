#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -eq 1
test -d "$1"
out="$(cd "$1" && pwd)"
(cd "$base"; sha256sum -c SHA256SUMS)
for j in 27 28 29 30; do
  test ! -e "$out/j$j"
done
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
for j in 27 28 29 30; do
  (
    printf 'verified parity gate for current mode %s\n' "$j"
    test "$(sha256sum "$base/ht-dn-native-three-table.js" | cut -d ' ' -f 1)" = 3f46c3af190ab3936a82c30c9e1e48376e585afa704b69060444b34db2e3d83a || exit "$?"
    test "$(sha256sum "$base/parity.log" | cut -d ' ' -f 1)" = 6e27146492bfc2bfbe9fe590ee670fe2215263e4fa7dd354151a459d319010a8 || exit "$?"
    grep -Fx "PASS eight exact parity points including P(0,1)=3/4" "$base/parity.log" || exit "$?"
    printf 'mode %s low native slice\n' "$j"
    timeout 5s node "$base/ht-dn-j$j-native-residue-low.js" "$j" "$j" >"$work/j$j-low.json" || exit "$?"
    printf 'mode %s high native slice\n' "$j"
    timeout 5s node "$base/ht-dn-j$j-native-residue-high.js" "$j" "$j" >"$work/j$j-high.json" || exit "$?"
    printf 'native slice hashes\n'
    (cd "$work"; sha256sum "j$j-low.json" "j$j-high.json")
    printf 'mode %s exact physical regional checker at X0=1/64\n' "$j"
    timeout 5s python "$base/ht-dn-j$j-regional-fence.py" "$work/j$j-low.json" "$work/j$j-high.json" || exit "$?"
  ) >"$work/j$j.log" 2>&1 || {
    status=$?
    cat "$work/j$j.log"
    cp "$work/j$j.log" "$out/j$j-first-failure.log"
    printf 'STOP exact block at first unsuccessful mode %s with status %s\n' "$j" "$status"
    exit "$status"
  }
  mkdir "$out/j$j"
  cp "$work/j$j-low.json" "$work/j$j-high.json" "$work/j$j.log" "$out/j$j/"
  cat "$work/j$j.log"
done
printf 'PASS all native physical modes 27 to 30, separately\n'
