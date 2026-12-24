#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
P=${PYTHON:-python3}
N=${NODE:-node}
case ${1:-smoke} in
  smoke) "$P" check_integer_sign.py final_receipt.json; "$P" verify_receipts.py receipts ;;
  prepare) "$P" prepare_inputs.py prepare ;;
  nodes-check) bash run.sh prepare; "$P" check_jacobi_nodes.py work/nodes.json ;;
  nodes-regenerate) "$P" prepare_inputs.py nodes-regenerate; "$P" check_jacobi_nodes.py work/nodes.json ;;
  replay)
    bash run.sh prepare
    # Sequential by default. Both checkpoints are deterministically resumable.
    "$N" --max-old-space-size=192 --max-semi-space-size=8 scorer.cjs grid 0 2 work/shard0.jsonl
    "$N" --max-old-space-size=192 --max-semi-space-size=8 scorer.cjs grid 1 2 work/shard1.jsonl
    "$P" compare_raw_shards.py work | tee work/canonical_raw_sha256.txt
    awk '$1=="shard0.jsonl" && $3=="f793b05a99ccc2ae4c3eb0b449b57d9b821621ac22df6c94e0a293b4e1e02fcd"{a=1} $1=="shard1.jsonl" && $3=="3a6a8effa546d47af2c7d8a23737ca8aed42241fc0e5b3f886e96e40b28ccf35"{b=1} END{exit !(a&&b)}' work/canonical_raw_sha256.txt
    for k in 0 1 2 3 4 5 6 7; do
      "$N" --max-old-space-size=384 assemble.cjs "$k" work
      "$N" --max-old-space-size=384 envelope.cjs "work/newton${k}.json"
    done
    "$P" moments.py build work/nodes.json 90,95,95,110
    for k in 0 1 2 3 4 5 6 7; do "$P" moments.py eval work/nodes.json 90,95,95,110 "$k"; done
    "$P" verify_receipts.py work ;;
  direct)
    bash run.sh prepare
    "$P" jacobi.py "${2:-7}" work/nodes.json 90,95,95,110 ;;
  *) echo "usage: bash run.sh {smoke|prepare|nodes-check|nodes-regenerate|replay|direct [k]}" >&2; exit 64 ;;
esac
