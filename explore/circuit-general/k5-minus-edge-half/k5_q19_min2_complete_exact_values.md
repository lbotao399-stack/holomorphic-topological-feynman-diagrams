# Complete exact K5 coefficients at minimum deficit two, q=19/2

All **45,853** strictly convergent canonical positive-deficit labels of minimum deficit two have now been individually evaluated in the position basis `(π⁵, π⁷)`: 33,355 directly by inverse triangle and 12,498 by strict original position rows. Together with the [complete minimum-deficit-three stratum](k5_q19_min3_complete_exact_values.md), this gives **52,585** individually evaluated positive labels in two completed strata. Sample cohorts elsewhere in the repository must not be added to this count without removing overlap. The minimum-deficit-one stratum is not a complete numerical table here.

The [replay](k5_q19_min2_complete_numeric_recipe.py) reconstructs the selected 15,785 affine rows and independently checks all 1,022 proper cuts for 78,484 uncombined tuples; the minimum doubled cut slack is one. Its 43,149 leaves include 3,464 exact previously evaluated minimum-deficit-three values. The analytic union needed for the complete table uses 52,972 leaves and 48,363 signatures. The inverse-only subtable agrees exactly with the [independent 33,355-label replay](k5_q19_min2_inverse_direct_values.md). Two cold executions reproduced the complete output digest and the exact reconciliation.

## Inputs and replay

- Recipe: [part 1](k5-q19-min2-packed-recipes.zlib.b64.part1), [part 2](k5-q19-min2-packed-recipes.zlib.b64.part2), [part 3](k5-q19-min2-packed-recipes.zlib.b64.part3). The 164,452-character combined Base64 block decodes and zlib-decompresses to raw recipe SHA-256 `2566d2ac271541c2dfb3f98c7101a3f71e165e308254810ea3a02a44a05a2d7f`.
- Minimum-deficit-three prerequisite: concatenate its four documented Base64 parts, total 220,788 characters. Decoded TSV SHA-256 `c5987f9ecc20989aeb76a4d5d0801186a3e7751d9a216017ec4ae03b70dc5b32`.
- Excluding line separators, pipe those two encoded blocks in that order into `python k5_q19_min2_complete_numeric_recipe.py 164452 220788 --out TABLE.tsv` with the repository's K5 geometry and three-point modules on the Python path. The script also accepts `--files RAW_RECIPE.tsv MIN3.tsv`.

The complete headerless table has SHA-256 `6a0f597fcd0b5cfb1fc82243ec02fb30d988214413cbd6173ebb2c497d8d4051`. The 12,498 noninverse entries have SHA-256 `0a9ff3d641cfb0f24befe531187e3d2703a423e7599c496988856cf5d1d1d2eb`. The LCM over both channels is exactly `2^50·3^6·5^4·7^3·11^2·13^2·17`, requiring 96 bits and unchanged from the direct-only subtable. These exact finite-table sizes are not asymptotic bounds.
