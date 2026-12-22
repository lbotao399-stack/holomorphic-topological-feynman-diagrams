# One simple fixed-source peak through lambda twenty-eight

On the closed source band [26,28], use retained modes j <= 55. Each omitted radial field has first majorant 28^112 * 116^5 / 112! and successive ratio at most 784/(113*114) * (118/116)^5 < 1/15. The geometric remainder is below 10^-9. The directed degree-112 Bernstein fields give exact degree-224 product bounds with the signed omitted-product error inserted before subdivision.

Run `python3 -IB check.py > replay.log`. The independent clean replay matched the exact full log byte for byte (SHA-256 `1751022b648d6e40805b50fb7848a85d72276acb1eece43e9b995e51fbe1a4d2`). There were 1,152 visits, 128 strictly V-positive cells and 512 strictly curvature-negative cells. All closed source slices also verify strict opposite radial endpoint signs.

The [strict confluent transfer](../ht-dn-linked-native-source-ten-to-twelve/TP3-audit.md) gives a unique simple global maximum for the positive linked fixed-source elasticity throughout 0 < lambda <= 28. The [separate eventual theorem](../ht-dn-linked-eventual-native-curvature/EFFECTIVE_GLOBAL_WEIGHTED_1E14.md) still leaves the intervening compact-to-eventual corridor open. This does not cover arbitrary positive mixtures or the full signed response.
