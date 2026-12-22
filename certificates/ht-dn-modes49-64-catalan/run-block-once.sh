#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
test "$#" -eq 1
test -d "$1"
out="$(cd "$1" && pwd)"
test -z "$(ls -A "$out")"
(cd "$base"; sha256sum -c SHA256SUMS)
ulimit -v 786432
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
start=$SECONDS
for j in $(seq 49 64); do
   drive="$work/j$j"
   mkdir "$drive"
   rem=$((90-(SECONDS-start)))
   if [ "$rem" -le 0 ]; then
     printf 'STOP block resource cap before j=%s\n' "$j"
     exit 124
   fi
   printf 'BEGIN j=%s (remaining combined block cap %ss)\n' "$j" "$rem"
   if timeout "${rem}s" bash "$base/run-mode-once.sh" "$j" "$drive" >"$drive/physical.log" 2>&1; then
     mkdir "$out/j$j"
     cp "$drive"/{j"$j"-low.json,j"$j"-high.json,physical.log} "$out/j$j/"
     cat "$drive/physical.log"
     printf 'ARCHIVED strict PASS j=%s\n' "$j"
   else
     status=$?
     cp "$drive/physical.log" "$out/j$j-first-failure.log"
     cat "$drive/physical.log"
     printf 'STOP first unsuccessful mode j=%s, exact status=%s\n' "$j" "$status"
     exit "$status"
   fi
done
printf 'PASS every physical native Gaussian mode j=49 through j=64, separately\n'
