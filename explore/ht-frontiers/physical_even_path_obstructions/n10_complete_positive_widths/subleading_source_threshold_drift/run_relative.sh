#!/usr/bin/env bash
# Launch from the packet checked-out directory. All prerequisite paths are configurable.
set -euo pipefail
packet=$(cd "$(dirname "$0")"; pwd)
cd "$packet"
mode=${1:?mode=raw|post|refine}
base=$(cd "${2:?prerequisite artifact directory}"; pwd)
old="$base/ht_n10_signed_compact_controls_20261221.json"
K="$base/ht_n10_limiting_source1_4_20261221"
T="$base/ht_even_definite_newton_20261221"
S="$base/ht_all_even_subleading_sinf1_20261221"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_THREADPOOL_SIZE=1
if [[ "$mode" == raw ]]; then
  sed '/^const fs=require/,$d' "$T/scorer.cjs" > drift_run.cjs
  cat drift_jet_suffix.cjs drift_compact_suffix.cjs drift_prod_suffix.cjs >> drift_run.cjs
  mkdir -p checkpoints
  EVEN_PROBE_PRIME=1000033 node --v8-pool-size=1 drift_run.cjs 2 "$K/k14_lattice.cjs"
  DRIFT_PRODUCTION=checkpoints node --v8-pool-size=1 drift_run.cjs 2 "$K/k14_lattice.cjs"
  exit
fi
cp helpers/moments_eval.py portable_moments_eval.py
export HT_OLD_GRAPH_CONTROLS="$old"
nodes="$T/nodes.json"
moments=( "$T"/moments-90-95-95-110.{npy,receipt.json} )
if [[ "$mode" == post ]]; then
  node --v8-pool-size=1 merge.cjs checkpoints tensors "$old" drift_run.cjs
  node --v8-pool-size=1 heldout.cjs drift_run.cjs tensors
  mkdir -p "$S"
  if [[ ! -f "$S/newtonSinf1.json" ]]; then
    python helpers/combine.py --shared "$base" --out "$S/newtonSinf1.json"
  fi
  python check_exact_Sinf1.py --shared "$base" --tensor-dir tensors --reference "$S/newtonSinf1.json"
  cd tensors
  for f in "${moments[@]}"; do ln -sfn "$f" .; done
  for k in {0..6}; do
    node --v8-pool-size=1 "$T/envelope.cjs" "newtonB$k.json" > "envelopeB$k.log"
    python ../portable_moments_eval.py eval "$nodes" 90,95,95,110 "B$k"
  done
  python ../check_drift_roots.py --leading "$K/limiting_descartes.py" --receipts . | tee drift_bounds.log
elif [[ "$mode" == refine ]]; then
  mkdir -p refined; cd refined
  for f in "${moments[@]}"; do ln -sfn "$f" .; done
  src="$K/source_compact_0.json.gz"
  python ../refine_leading_cached.py --source "$src" --exponent 1 --out newtonR1.json
  python ../check_refine_leading_lift.py "$src" newtonR1.json
  node --v8-pool-size=1 "$T/envelope.cjs" newtonR1.json > refine_envelope.log
  python ../portable_moments_eval.py eval "$nodes" 90,95,95,110 R1
  python ../check_drift_roots.py --leading "$K/limiting_descartes.py" --receipts ../tensors --refine-leading . | tee drift_refined.log
else
  echo "Unknown mode: $mode" >&2; exit 2
fi
