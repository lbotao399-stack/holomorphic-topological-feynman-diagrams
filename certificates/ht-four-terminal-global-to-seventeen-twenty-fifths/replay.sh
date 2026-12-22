#!/usr/bin/env bash
set -eu
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
mkdir -p actual
gzip -dc inputs/phase12.json.gz > actual/phase12.json
gzip -dc inputs/phase18.json.gz > actual/phase18.json
ls workers/*.py | sed 's|workers/||;s|\.py$||' |
 xargs -P 6 -n 1 bash -ec '
 n="$1"; args=()
 case "$n" in
 beta) args=(inputs/scaled_u.json);;
 source_early|source_late) args=(inputs/scaled_raw.json);;
 source12) args=(actual/phase12.json);;
 source18) args=(actual/phase18.json);;
 esac
 timeout --kill-after=2s 230s prlimit --as=805306368:805306368 python3 -u "workers/$n.py" "${args[@]}" > "actual/$n.log"
 if [[ "$n" == finite_high || "$n" == finite_high_prefix || "$n" == finite_lastmiddle_prefix ]]; then
  head -n -1 "actual/$n.log" > "actual/$n.trim"; mv "actual/$n.trim" "actual/$n.log"
 fi
 echo "PASS clean $n"
 ' _

(cd actual; sha256sum -c ../REPLAY_SHA256SUMS; python3 ../audit.py)
