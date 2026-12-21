# Portable exact replay of the full scaled physical source family

This is for the fixed signed six-loop graph with its original ear charge, not a general graph result. Start in this directory with Python 3 and SymPy. The portable compact input JSON files contain the exact projectors, direct double-endpoint receipt, first jets, modes, and signed W4 receipt for each of the two midpoint probes. They do not regenerate the underlying Wick archives.

```sh
export PYTHONPATH="$PWD:$PWD/../cores${PYTHONPATH:+:$PYTHONPATH}"
python hepp_w5_midpoint_P0_portable_compact_replay.py hepp_w5_o_midpoint_P0_portable_compact_input.json --cold hepp_w5_orthogonal_linear_midpoint_P0_compact_crt.py > replay-o-midpoint.json
python hepp_w5_midpoint_P0_portable_compact_replay.py hepp_w5_u_midpoint_P0_portable_compact_input.json --cold hepp_w5_u_linear_midpoint_P0_compact_crt.py > replay-u-midpoint.json
python hepp_w5_joint_even_scale_full_exact_combination.py replay-o-midpoint.json replay-u-midpoint.json > replay-joint.json
python hepp_w5_joint_even_scale_critical_interval_audit.py replay-joint.json
```

For each probe, 22 modes reconstruct the polynomial and exact modes 22 and 23 remain holdouts; both rational summations agree. The midpoint W5 factor is 15/2, not the full-ear Simpson archive’s 5/4. The W4 midpoint is added in its own physical normalization. The read-only replays reproduce all eight rational coefficient vectors and the three rejected real projective stationary candidates in the [combined exact receipt](hepp_w5_joint_even_scale_full_physical_receipt.json) and [critical audit](hepp_w5_joint_even_scale_full_physical_critical_audit.json).

The [proof of full critical geometry](hepp_w5_joint_even_scale_physical_three_variable_proof.md) explains why the whole c=0 plane is critical, with no other real stationary points. The [fixed-slice figure](../../../figures/ht-six-loop-scaled-source-cuts.svg) contrasts c=1/5 (no slice criticals) with c=1 (four). Fixed-slice criticality does not imply full stationary points.
