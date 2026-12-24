# Complete positive-source zero topology for every positive g0

Read the [all-g theorem](definite_n10_complete_physical_source_all_g_zero_topology.md), [large-g partition](definite_n10_complete_physical_source_two_zero_transition.md), and [high-root monotonicity](definite_n10_high_root_monotone_all_positive_g.md). Two positive critical g0 thresholds govern the fixed-source integral. There are zero positive simple source zeros up to the first threshold, one between thresholds (including the second), and two above the second. At each threshold the zero at xi=0 is not counted. The intervals are `20/231 < g_min < 10/109` and `872.05 < g_crit < 873.82`.

Minimal exact checks:
```sh
python source_all_g_topology.py --certificate pure_lambda_small_certificate.json
python source_all_g_monotone_high.py --certificate pure_lambda_small_certificate.json
python source_critical_refine.py --pure pure_lambda_small_certificate.json --refined refined_constant_linear_receipt.json
```

Full independent pure-source replay, after generating `source-data/lambda_slab_*.json.gz` with the [source replay](README.md) and the verified base Jacobi nodes with the [parent replay](../README.md):
```sh
mkdir -p pure-data
node source_merge.cjs source-data pure-data --pure
node source_pure_envelope.cjs pure-data
python source_pure_period.py pure-data ../jacobi_nodes.json
python source_all_g_topology.py --derive-from pure-data --certificate pure_receipt_rebuilt.json
python source_refined_nodes.py --output pure-data/refined_jacobi_nodes.json
python refined_two_pure_coefficients.py pure-data pure-data/refined_jacobi_nodes.json
python source_critical_refine.py --pure pure_receipt_rebuilt.json --refined pure-data/refined_constant_linear_receipt.json
```

The independently rebuilt eight exact pure-control tensors (no interval deshift) reproduce the full base directed interval receipt SHA-256 `76fa2bad89a32d25e9c4c42a7645ca39c2f2a9122f5cc02287563be93d4f4f77`. A fresh exact node generation plus both higher-order contractions reproduces refined receipt SHA-256 `5267730478bccdc5498fae0651eaa33434b1663f6763dd3ed34e32eb07b8efd0`. The underlying graph is fixed and all nine widths are complete. No closed form for the amplitude or the threshold constants is asserted.