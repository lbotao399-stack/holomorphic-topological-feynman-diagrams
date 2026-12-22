#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -eq 1
test -d "$1"
out="$(cd "$1" && pwd)"
test ! -e "$out/j31-low.json"
test ! -e "$out/j31-high.json"
(cd "$base"; sha256sum -c SHA256SUMS)
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
printf 'mode 31 independently matched Catalan native generation\n'
timeout 5s python "$base/ht-dn-j31-Catalan-native.py" "$work"
printf 'native slice hashes\n'
(cd "$work"; sha256sum j31-low.json j31-high.json)
printf 'mode 31 exact physical regional checker at X0=1/64\n'
timeout 5s python "$base/ht-dn-j31-regional-fence.py" "$work/j31-low.json" "$work/j31-high.json"
cp "$work/j31-low.json" "$work/j31-high.json" "$out/"
