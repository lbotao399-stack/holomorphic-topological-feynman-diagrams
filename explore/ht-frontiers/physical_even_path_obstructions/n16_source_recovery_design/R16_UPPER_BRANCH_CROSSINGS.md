# Three upper-branch crossings of the definite sixteen-loop signed graph

> **Superseded fourteen-loop numeric evidence.** The missing fifth-coefficient term is corrected in the [erratum and cold phase replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n14_complete_source_phase/C5_ERRATUM_AND_REPAIRED_PHASE.md). The old numerical brackets below are historical, not the corrected certificates. Corrected upper-branch pair results are in [the new replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n16_source_recovery_design/CORRECTED_FOUR_LOOP_CROSSINGS.md).

Compare raw source ξ, not the path-scaled variable w=ξ/r. For each pair (10,16), (12,16), (14,16), the complete certified phase proofs supply the distinguished upper positive-source simple branch on its domain. No assertion concerns the lower branches or arbitrary path counts. At the exact gauge g₀=1/5 the raw upper branches have strict order ξ₁₆<ξ₁₄<ξ₁₂<ξ₁₀. At g₀=2/5 this reverses strictly.

| pair | unique crossing gauge bracket (exact rational) |
|---|---|
| 10,16 | (1111/4096, 2967/10240) |
| 12,16 | (5363/20480, 6093/20480) |
| 14,16 | (5073/20480, 11/32) |

The three brackets overlap; this does not establish their mutual ordering or disprove a multiple-branch coincidence. Displayed bracket endpoints come from directed exact opposite inequalities, not from central estimated zeros.

**Central proof.** Let z=ξ/r+y, y=1/g₀ and G_r(z,y)=E P_r(z+y(X_r−1)), with X_r the scaled sum of 2r unit uniforms. The implicit raw-source slope divided by y² is r(1+G_{r,y}/G_{r,z}). On a gauge cell, monotonicity from the existing separate phase proofs and exact endpoint signs enclose each root in a rational raw tube. On the encompassing z,y rectangle check G_z<0 and bound the ratio using signed Bernstein tests of G_y−qG_z. For G_z<0, a negative sign in that expression gives ratio>q; a positive sign gives ratio<q. Within each transformed polynomial control the contributions from each c_k are combined before interval evaluation. Actual lower differences (16 minus other, divided by y²) exceed 3.278, 1.596, and 0.131, respectively. The 10 and 12 comparisons use 20 equal cells; the 14 comparison needs one bisection of the first cell [1/5,21/100]. Thus central differences strictly increase and every observed crossing there is simple and transverse.

**Exterior.** The 16-loop branch starts after 4/25, and all predecessors have their single upper positive branch already at 4/25. Cover [4/25,1/5] by 40 rational endpoint-tube cells. Where the 16 branch is absent there is nothing to compare; otherwise monotonicity and right-endpoint negative signs bound it from above. Predecessor lower endpoints are strictly greater. Cover [2/5,2] by 320 rational endpoint-tube cells in the opposite direction. At g₀=2 the 16 branch is above raw ξ=27. Each predecessor pure polynomial at y=0 is strictly positive at raw ξ=1 and strictly negative at raw ξ=27. The same signs hold for sufficiently small y>0 by continuity, forcing its upper root to be below 27 there. Strict branch monotonicity transfers that upper bound back to every earlier gauge on its domain. Therefore there is no exterior crossing.

The reused root-tube machinery is adapted to the four individually SHA-pinned directed interval files and exact moment recurrences. Only the ten-loop file requires the prior ξ/1000 normalization converter; a positive 10^30 coefficient scaling for that already converted file is used solely for rational numerics. The other boxes already have the path-scaled argument and their positive overall factors do not affect zeros or slope ratios. Rounding is outward then every computation is rational. The replay takes the four coefficient JSONs in order, does not invoke raw data or original integrations, and only compares the previously certified physical branches.


## Portable exact replay

From this directory reconstruct the normalized ten-loop box with the [previous comparison converter](../n14_complete_source_phase/three_loop_order/README.md):

```sh
OLD=../n12_complete_source_phase
N14=../n14_complete_source_phase
python3 "$N14/three_loop_order/coefficients10.py" "$OLD/pure_lambda_small_certificate.json" > n10_box.json
python3 check_r16_upper_crossings.py n10_box.json "$OLD/receipts/coefficient_box.json" "$N14/coefficient_box.json" coefficient_box.json
```

A cold replay of these exact four input hashes completed all three central and exterior certificates. Combined with the three independently verified predecessor pairs, all six pairs of upper branches now cross exactly once. This still does not establish the mutual order of those crossings or exclude a simultaneous crossing.
