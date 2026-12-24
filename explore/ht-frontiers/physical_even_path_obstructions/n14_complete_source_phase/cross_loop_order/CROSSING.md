# Certified crossing between the 12- and 14-loop physical source branches

> **Superseded fourteen-loop numeric evidence.** The missing fifth-coefficient term is corrected in the [erratum and cold phase replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n14_complete_source_phase/C5_ERRATUM_AND_REPAIRED_PHASE.md). The old numerical brackets below are historical, not the corrected certificates. Corrected upper-branch pair results are in [the new replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n16_source_recovery_design/CORRECTED_FOUR_LOOP_CROSSINGS.md).

Both frozen all-g source phase proofs certify one simple positive root for each graph on 1/5≤g₀≤2/5. Write ξ_r(g₀) for that root in the same raw physical source, with r=2 (12 loops) and r=3 (14 loops). To compare, evaluate each graph at its own w=ξ/r and X=(Σ_(i=1)^(2r) U_i)/r, y=1/g₀. The positive common normalization can differ between graphs and is not used to compare numerical polynomial values. Within either graph, the two endpoint test values of ξ enclose its positive root by opposite strict signs.

At g₀=1/5, directed root brackets give ξ₂∈(8.7284,9.8347), ξ₃∈(7.0294,8.3773). At g₀=2/5 they give ξ₂∈(15.5164,16.5421), ξ₃∈(16.7980,18.0408). The rational endpoints used by the checker are stored in its stdout, with those decimals rounded outwards. The exact uniform-sum moments enter direct interval evaluations of the polynomials; signs must be strict before a bisection endpoint is moved. By continuity (the branch roots are simple), there is at least one crossing strictly in (1/5,2/5), without any inference from the uncertain onset positions. The endpoint order is opposite. This witness does not alone prove uniqueness.

The checks use exact fractions and the two independently directed coefficient boxes only; they do not inspect raw arrays.

## Uniqueness on the common domain of the two upper branches

Use z_r=ξ/r+y, T_r=X_r−1 and G_r(z,y)=E P_r(z+yT_r). Indirect differentiation gives
  (ξ₃′−ξ₂′)/y² = 1+3G_(3,y)/G_(3,z)−2G_(2,y)/G_(2,z).
For each of twenty rational g-cells on [1/5,2/5], monotonicity of both raw roots gives a common-in-cell enclosing interval for each raw ξ (lower bracket at the left endpoint, upper bracket at the right). Adding y to ξ/r bounds z by a rectangle. Tensor Bernstein certifies G_z<0 and bounds each ratio by testing signs of G_y−ρG_z, combining the exact contributions of a common c_k before applying its coefficient interval. The inputs are rounded only **outwards** to denominator 10^15 for practical replay. The minimum directed lower bound of the scaled derivative difference exceeds 0.3133, so the crossing is unique in the bracket and transverse (the raw derivative gap exceeds 1.95).

No extra crossing is possible outside. For the common upper-branch part below 1/5, the fourteen-loop onset is above 1/7.027>0.14. Evaluate the monotone branches on endpoint cells of length .001 from .14 to .20: every lower bound on ξ₂ at the left endpoint exceeds the upper bound on ξ₃ at the right. Where existence of ξ₃ at that endpoint is not certified, the strictly negative polynomial value still bounds its upper root whenever it exists. Similarly on .40 to 2 with cell width .005, every ξ₃ lower bound at a left endpoint exceeds the ξ₂ upper bound at the right. For all g≥2 we have ξ₃≥ξ₃(2)>23, while ξ₂<23. The latter follows from the strict negative twelve-loop pure polynomial at raw ξ=23, and known positive interior sign at small ξ and y=0; these persist for sufficiently small y and bracket the upper root below 23. Earlier g are then covered by monotonicity. This proves uniqueness on the whole common domain of the two **upper** branches, not a mixed comparison involving either lower branch at very large g.

From this directory, run both exact checks with the frozen coefficient files:
```
python check_crossing.py ../../n12_complete_source_phase/receipts/coefficient_box.json ../coefficient_box.json
python check_global_order.py ../../n12_complete_source_phase/receipts/coefficient_box.json ../coefficient_box.json
```
The former independently checks the local witness and derivative gap; the latter checks every exterior cell and verifies the two pure-tail signs at raw sources 1 and 23. Attached logs record the independent cold checks.
