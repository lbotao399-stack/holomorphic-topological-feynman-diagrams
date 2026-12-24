# The next restored half-power at the actual N4 fold

Use the normalization in the established N4 finite-part formulas: F=9J5−J3; when F=0, the next restored half-power coefficient is a shared fixed nonzero factor times G=−75J7+66J5−3J3. At the certified stationary zero, the completed independent transfer gives G in [−1.369192,−1.323664]. Therefore the first surviving restored half-power at this fold is ε^(3/2). The next coefficient is distinct from differentiating F in the shape parameters; even F=F_q=0 does not force its vanishing.

Each L=3,5,7 finite part uses the same source and radial chart. The Taylor degree m=L−2 gives radial polynomial contribution sum_{n<m} a_n/(n−m)+(a_m/2)log D (the full-sphere radial log residue cancels by interior angular parity). The near residual denominator t_r(W+T_m) is unchanged; its numerator is the exact high coefficient polynomial of t_+t_-−t_r T_m² after dividing lambda^(m+1). The complex-origin t_r factor is the repaired full ball in all analytic majorants. Angular integration uses the edge-normal norm identity and same sign-orientation convention. Add all signed Feynman chart sector outputs before any unconditional sign conclusion.

The exact revised G-wide modulus bound is <4359349899973 at radii (1/512,1/40), from ht_n4_fold_physical_G_cauchy40.js SHA-256 7f1fec2401862e675b0122db7eb1486e286fd805ff87f89b07fbf6a64e2f0a4f. Parameter geometry and radius allowances are exactly those in the 1/40 subsection of the anisotropic Cauchy certificate, with the t_r repair from `../README.md`. The center G jet compiler ht_n4_fold_physical_G_center_sector.js (SHA-256 47b8f36b371e3a556559d5c53c30c2a35efd8e7e229275acb552d5cee84efaf3) uses independent signed GL20 sectors and degree-three normalized Taylor coefficients. It is run with one argument 0, 1 or 2, and its exact final JSON receipt is used for its sector. Angular GL20 analytic quadrature correction is full 8M/3^40 on tensor panels (4 on 1D), then coefficient error 512^d. This compiler already uses the corrected near numerator, so no older correction padding is needed.

Run ht_n4_fold_physical_G_value_merger.js (SHA-256 3484da715455b769f75872ff3148508b546fc52a5dde5abcdad42e8c7bb35c95) on the three exact raw JSON sector receipts. It outward-adds signed coefficients, evaluates the cubic over the symmetric parameter widths (8.42e−8,6.37e−6) which enclose the actual repaired stationary zero, and adds the full Cauchy omitted-degree tail M*y^4/[(1−x/y)(1−y)], x=dc/Rc and y=dq/Rq. This bound is <.024. Only a strict nonzero directed interval certifies the next restored power at that actual fold.


## Reproduce the strict sign

```sh
set -o pipefail
node ht_n4_fold_physical_G_cauchy40.js
for i in 0 1 2; do node ht_n4_fold_physical_G_center_sector.js "$i" | tail -n 1 > "sector$i.json"; done
node ht_n4_fold_physical_G_value_merger.js sector0.json sector1.json sector2.json
```

The cold joint magnitude upper is 4359349899972.255; the directed tail allowance is 0.022122285718. The sector-2 signed computation was independently rerun using the same exact source and genuine phase/angular normalization. Only the local existing fold is asserted, not a new global classification or any number-theoretic arithmetic statement.
