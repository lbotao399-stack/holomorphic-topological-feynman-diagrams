#!/usr/bin/env bash
set -eu
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
mkdir -p actual
gzip -dc inputs/phase12.json.gz >actual/phase12.json
gzip -dc inputs/phase18.json.gz >actual/phase18.json
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ls workers/*.py | sed 's|workers/||;s|\.py$||' | xargs -P4 -n1 bash -ec '
 n="$1"; args=()
 case "$n" in beta) args=(inputs/scaled_u.json);; source_early|source_late) args=(inputs/scaled_raw.json);; source12) args=(actual/phase12.json);; source18) args=(actual/phase18.json);; esac
 timeout --kill-after=2s 230s prlimit --as=805306368:805306368 python3 -u "workers/$n.py" "${args[@]}" > "actual/$n.raw"
 case "$n" in d*_finite_first) cp "actual/$n.raw" "actual/$n.log";; d*_finite*) awk "/^PASS: finite thin density leaf/{last=NR}{a[NR]=\$0} END{for(i=1;i<=last;i++)print a[i]}" "actual/$n.raw" >"actual/$n.log";; *) cp "actual/$n.raw" "actual/$n.log";; esac
 echo "PASS cold $n"
 ' _

(cd actual; sha256sum -c ../REPLAY_SHA256SUMS; python3 ../audit.py)
