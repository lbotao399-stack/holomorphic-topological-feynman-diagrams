# Certified crossing between the 12- and 14-loop physical source branches

Both frozen all-g source phase proofs certify one simple positive root for each graph on 1/5≤g₀≤2/5. Write ξ_r(g₀) for that root in the same raw physical source, with r=2 (12 loops) and r=3 (14 loops). To compare, evaluate each graph at its own w=ξ/r and X=(Σ_(i=1)^(2r) U_i)/r, y=1/g₀. The positive common normalization can differ between graphs and is not used to compare numerical polynomial values. Within either graph, the two endpoint test values of ξ enclose its positive root by opposite strict signs.

At g₀=1/5, directed root brackets give ξ₂∈(8.7284,9.8347), ξ₃∈(7.0294,8.3773). At g₀=2/5 they give ξ₂∈(15.5164,16.5421), ξ₃∈(16.7980,18.0408). The rational endpoints used by the checker are stored in its stdout, with those decimals rounded outwards. The exact uniform-sum moments enter direct interval evaluations of the polynomials; signs must be strict before a bisection endpoint is moved. By continuity (the branch roots are simple), there is at least one crossing strictly in (1/5,2/5), without any inference from the uncertain onset positions. The endpoint order is opposite. This witness does not alone prove uniqueness.

Run witness.py with the frozen twelve- and fourteen-loop coefficient JSON files in that order. The replay uses exact fractions only and does not inspect any raw graph or lattice data.

## Uniqueness and transversality on this interval

For each graph set z=ξ/r+y and G_r(z,y)=E[P_r(z+y(X−1))]. Along the positive zero, dξ_r/dg₀=r y²(1+G_(r,y)/G_(r,z)). In particular the derivative gap normalized by y² is 1+3G_(3,y)/G_(3,z)−2G_(2,y)/G_(2,z). On each of 20 exact rational gauge cells, first enclose ξ between directed endpoint values using the all-g branch monotonicity. The resulting rectangular centered coordinates enclose the entire physical branch. Tensor Bernstein bounds give G_(r,z)<0 on every rectangle. To bound a ratio, test G_(r,y)−qG_(r,z) with shared coefficients before interval evaluation: its sign gives a directed ratio bound because the denominator is strictly negative. Rounding the original coefficient endpoints out to 10^−15 rationally is safe.

The exact common lower bound for the derivative gap divided by y² is greater than 0.3133. The raw derivative gap is therefore greater than 1.95 throughout [1/5,2/5], giving exactly one crossing there and a transverse change of ordering. This does not alone rule out crossings outside that gauge interval.

Replay from this directory:
```
python check_crossing.py ../../n12_complete_source_phase/receipts/coefficient_box.json ../coefficient_box.json
```
