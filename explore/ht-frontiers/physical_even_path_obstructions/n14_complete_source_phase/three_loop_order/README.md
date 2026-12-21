# Pairwise crossings of the three definite signed upper source branches

> **Superseded fourteen-loop numeric evidence.** The missing fifth-coefficient term is corrected in the [erratum and cold phase replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n14_complete_source_phase/C5_ERRATUM_AND_REPAIRED_PHASE.md). The old numerical brackets below are historical, not the corrected certificates. Corrected upper-branch pair results are in [the new replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n16_source_recovery_design/CORRECTED_FOUR_LOOP_CROSSINGS.md).

The actual 10-,12-,14-loop complete source phase proofs supply one distinguished upper branch for each signed graph, simple and strictly increasing in g₀ on its domain. Compare the raw physical source ξ, never the internal scale w=ξ/r. The q average is X=Σ_(1 to 2r)U_i/r for r=1,2,3. The ten-loop stored pure source coefficients are in ξ/1000, so reconstruct their exact directed intervals from the frozen dyadic centers, envelope caps and arithmetic remainder, and divide the kth coefficient by 1000^k. This does not change phase or orientation. Internal new centering is z=ξ/r+y with y=1/g₀; the curve's raw derivative is y² r(1+G_y/G_z) for centered G(z,y)=E P(z+y(X−1)).

All three raw upper roots obey the strict order ξ₁₄<ξ₁₂<ξ₁₀ at g₀=1/5 and the reverse order at g₀=2/5. The three exact narrowed rational crossing brackets are
  10 vs 12: (4783/20480, 3687/10240);
  10 vs 14: (5057/20480, 1287/4096);
  12 vs 14: (435/2048, 1505/4096).
They are obtained by moving sign-witness endpoints only when the robust raw-root intervals are strictly disjoint. They overlap. These results do not order the three crossing parameters or exclude triple coincidence.

Each is the unique crossing of that pair of upper branches on their whole common domain. For the two pairs involving the ten-loop branch, all 20 rational cells in [1/5,2/5] give positive derivative gaps after division by y²: strictly above 0.88567 for ξ₁₂′−ξ₁₀′ and 1.0605 for ξ₁₄′−ξ₁₀′. In each cell use a root tube from the certified monotonicity and endpoint signs, and bounded ratio G_y/G_z by tensor Bernstein signs for G_y−qG_z, keeping each coefficient's contributions correlated. The coefficient intervals in the replay are positively rescaled where needed and rounded solely outward. These specific derivative differences therefore prove transverse uniqueness inside the central bracket. The twelve/fourteen pair uses its independent existing certificate.

Outside the bracket, disjoint raw-root tubes give the reversed orders on rational cells by endpoint monotonicity. Early cells span [0.12,0.20] for the 12-loop comparison and [0.14,0.20] for the 14-loop comparison, starting below the respective upper-branch onsets; a strict negative polynomial value at a right endpoint suffices for an upper bound even if that endpoint might lack a positive root. The late cells span [0.4,1]. For g₀≥1 the ten-loop upper root is below 19 by its full phase certificate (also by monotone approach to a pure upper root below 19), while the two other upper roots are already above 19 at g₀=1 and increase. Scope excludes comparisons involving either lower branch.

## Exact replay

Run the following from this directory:
```
OLD=../../n12_complete_source_phase
N12="$OLD/receipts/coefficient_box.json"
N14=../coefficient_box.json
python coefficients10.py "$OLD/pure_lambda_small_certificate.json" > n10_box.json
python r2/compact.py n10_box.json "$N12"
python r2/global_order.py n10_box.json "$N12"
python r3/compact.py n10_box.json "$N14"
python r3/global_order.py n10_box.json "$N14"
PYTHONPATH=r2 python triple_witness.py n10_box.json "$N12" "$N14"
```
The derived ten-loop coefficient box SHA-256 is e710272d20c65b1ec2ecf323fc2385e307897c01084adc8d346b8f4045ec83a0. The twelve/fourteen comparison's derivative and global checks are in [cross-loop order](../cross_loop_order/CROSSING.md). All signs and brackets in the accompanying transcripts were independently reproduced. This is a numerical ordering of raw source zeros, not a comparison of amplitudes in incompatible normalizations.
