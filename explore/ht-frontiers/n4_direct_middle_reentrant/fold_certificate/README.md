# Final repaired N4 fold and narrow local root census

This supersedes the initial contact fold and larger-slice receipts. A previous complex parameter bound in the rationalized near integrand omitted the origin radius in the factor t_r^0 T_m^2; do not use that initial bound. The original radial finite-part formula and all sampled Gauss-node values are unchanged.

## Repair logic

The correct polynomial multiplier is `[tg(g,2),dx[2]]`, not `[B(g.ts[2]),dx[2]]`. This affects only the numerator magnitude returned from bRnear when there is nonzero complex-parameter origin variation. Its branches, positivity guard and choice of subpanels use t, D and W+T_m, with T_m already propagated from full origin balls, so every existing panel accepted/rejected decision and every actual real sampled Gauss evaluation is unchanged. This statement is not a claim that the original analytic quadrature remainder was valid.

Rerun the corrected near analytic error majorant on the exact old angular complex disks, with identical phase/origin variation radius inputs. The corrected near chart panel counts are 200,150,161, respectively, and the sum of near chart magnitude bounds multiplied by panel measures is <51731. The complete corrected GL24 near error is hence less than 8*51731/3^48, inflated by 512^d for total normalized Taylor degree d. The repaired merger adds a larger homogeneous padding 5.19e−18*512^d to the raw summed coefficient enclosures. Since those raw interval outputs already enclose the sampled signed Gauss sum independently of any nominal earlier error bound, this padding covers the full corrected mathematical error while conservatively leaving the previous padding intact. Other chart and 1D angular log term bounds are independent of this numerator. In bRpoly the log factor has magnitude <40: its exact dyadic positive lower D is at least 2^−96, D upper <100 on the angular disks, and |arg D|<pi/2.

The corrected full joint geometry majorant gives |F|<72360231 for radii Rc=1/512 and Rq=1/40; the anisotropic radii are checked by the included majorant program. This majorant included the correct t_r^0 ball in all near panels.

## Patched exact replay and resulting bounds

Exact script names and hashes:
- ht_n4_stationary_wide_cauchy_bound_REPAIRED.js  b96fcbc6777a461672acd01b3891859a8eee6ee2dffe7d76f90517dadb88a871
- ht_n4_stationary_center_gauss_error_REPAIRED.js  b2e296f119cfde7cdb35af7d64aa84c0ddc20d4ba75c60a94619fc40d026e4fa
- ht_n4_stationary_wide_sector_merger_REPAIRED.js  accd1a9da0974ff48399120618247e07399ff51220aa26fffab1c036cae14c1c
- ht_n4_stationary_eleven_wide_sector_merger_REPAIRED.js  360b295c3fbb10609b229d1bcef346c7c80b7cac42b0afd66382f75d938a6d8d

Use the patched Cauchy checker and corrected Gauss error checker first, then feed actual signed sector receipt files into either corrected merger. Generate the three sector receipts using the unchanged signed GL24 node evaluator included here; the mergers verify all sector labels, panels, and exponent ordering. The corrected near error is applied by the mergers, not by that original signed-node program.

At q half-width 7e−6 and c half-width 11e−8, strict inclusion and contraction are verified. K displacements [[-8.40663575026637e-8,7.440063595090976e-8],[-0.000006368984712428433,0.000006339975056479882]]. Jacobian positive entries F_c [0.6057033865411555,0.605720809506873] and F_qq [0.34269081958140274,0.39648242778108433]. Exactly one stationary zero is in this narrow rectangle with c in (.185017155,.185017315), q in (.84648293,.84649564). Its local zero curve c(q) has strict nondegenerate maximum, with curvature in (−.655,−.565). This is not global uniqueness or membership in a globally labelled branch.

The q half-width 11e−6 merger still passes with contraction <.456554 and gives throughout that slightly larger rectangle .6056<F_c<.606, .2199<F_qq<.52. The stationary q is farther than 4.63e−6 from either q endpoint by the tighter K. Thus F(c*,q_endpoint)>.10995*(4.63e−6)^2>2.3569e−12 at both endpoints. Lowering c by at most 3.8e−12 reduces either by <.606*3.8e−12=2.3028e−12, preserving endpoint positivity while F(c,q*)<0. Strict convexity gives exactly two q-roots there; at c=c* exactly one, and for c>c* still in the c-rectangle none. Each lower root lies at distance between 1.52 sqrt(c*−c) and 2.35 sqrt(c*−c) from q*. All these facts are limited to the fixed small rectangle.

## Separate broader face certificate

The original three-face rectangle proof uses fixed parameters at each scalar GL20 interpolation node and an independent direct radial Cauchy bound for the parameter interpolation contour. It does not use the affected complex numerator. See `../N4_STATIONARY_RECTANGLE_REAUDIT.md` for exact small checks and proof independent of the defective radius guard.

## Standalone replay

```sh
node ht_n4_stationary_wide_cauchy_bound_REPAIRED.js
node ht_n4_stationary_center_gauss_error_REPAIRED.js
for i in 0 1 2; do node signed_sector.js "$i" | tail -n 1 > "sector$i.json"; done
node ht_n4_stationary_wide_sector_merger_REPAIRED.js sector0.json sector1.json sector2.json
node ht_n4_stationary_eleven_wide_sector_merger_REPAIRED.js sector0.json sector1.json sector2.json
```

Use Node with the Bourne shell `pipefail` option or verify each sector process exit independently. SHA-256 of signed_sector.js: c5e7dad0790e3a9c550a0f1e63bf5beb60169b8effc6deda07e2d6180c1b046a. The independent replay returns 72,360,230.01215154–72,360,230.01215157 for the wide absolute majorant, and corrected weighted near total below 51,731. Both mergers pass. The file `../N4_STATIONARY_RECTANGLE_REAUDIT.md` records the separate scalar face test, which does not rely on these jet bounds.
