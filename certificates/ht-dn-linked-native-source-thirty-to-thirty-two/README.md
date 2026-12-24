# One simple fixed-source peak through lambda thirty-two

A directed signed verification on [30,32] retains j<=68, with degree-138 radial Bernstein fields and exact degree-276 retained product. Each omitted field has first majorant 32^138 * 142^5 / 138! and successive ratio at most 1024/(139*140)*(144/142)^5 < 1/16. The full geometric field error is below 2*10^-17, and its signed product error is inserted before any radial subdivision.

Run `python3 -IB check.py > replay.log`. The clean independent replay has 1,152 visits, 128 strict V-positive leaves and 512 strict curvature-negative leaves. Its complete output was byte identical (SHA-256 `3d86477cec1220c22b987dda21671b930f5f3d2a68c895d5e6b168628a1c6e5c`). Exact opposite derivative endpoint signs are checked on all closed source slices.

Together with the [preceding compact certificates](../ht-dn-linked-native-source-twenty-eight-to-thirty/README.md) and [strict confluent transfer](../ht-dn-linked-native-source-ten-to-twelve/TP3-audit.md), this proves one simple global maximum of the positive linked fixed-source elasticity for every 0<lambda<=32. The [separate analytic eventual band](../ht-dn-linked-eventual-native-curvature/EFFECTIVE_GLOBAL_WEIGHTED_1E12.md) starts at lambda=10^12; no result is inferred on the intervening corridor or for the full signed response.
