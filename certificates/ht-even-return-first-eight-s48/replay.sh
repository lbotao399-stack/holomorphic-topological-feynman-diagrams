#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
run() {
 local cap=$1 file=$2 name=$3
 (ulimit -v 786432; timeout -k 2 "$cap" python3 -EB "$file" 1/1000000000 "$name") >"$d/run.log" 2>&1
 cmp "$name.log" "$d/run.log"
 printf 'PASS %s %s\n' "${PWD##*/}" "$name"
}
for pair in r67 r78; do (
 cd "$pair"
 run 20s pilot.py edge0
 run 20s pilot.py central18
 for j in {1..7}; do run 40s check.py "block$j"; done
); done
echo 'PASS 18 exact stages and both disjoint full z32 covers'
