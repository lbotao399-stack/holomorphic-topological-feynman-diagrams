# Sharper directed enclosure of the fixed mixed K5 period

For the canonical real Schwinger label 2244343341, in the original undamped fixed-period normalization,

**19.78095335052637 < P+Q < 20.181272373781.**

The lower estimate is independently replayed in the original positive expansion. The upper is the sum of outward ceilings 18.75209428870560 (analytic base), 1.42615599209277 (compact part), and 0.00302209298225 (exterior rim), giving 20.18127237378062 before the last outward rounding. The cubic and quartic elliptic-modulus terms improve the compact factor; the exterior uses a direct ordered two-height positive bound with two exact Poisson angular averages. The upper printed by the compact binary alone includes a weaker old rim; use only its compact part in this sum. The proofs and four standalone replays below were independently rerun to completion.

- [Compact modulus proof](ht_mixed_K5_undamped_elliptic_split_mquartic_three_proof_20261221.md) · `ht_mixed_K5_undamped_elliptic_split_mquartic_three_replay_20261221.cpp`
- [Direct two-height rim proof](ht_mixed_K5_direct_biheight_twopoisson_rim_proof_20261221.md) · `ht_mixed_K5_direct_biheight_twopoisson_rim_replay_20261221.cpp`
- Lower replay: `node ht_mixed_K5_spectral_directional_variance_lower_v2_replay_20261221.cjs 32 12 4`
- Analytic base: `python ht_mixed_K5_undamped_analytic_base_exact_check_20261221.py`

Compile each C++ replay with `g++ -O3 -std=c++17 -fno-fast-math` and run without arguments. The compact and lower replays can take minutes. The components are directed bounds, not point estimates. No deformed-tube result enters the bound; this is not an exact evaluation of the period.
