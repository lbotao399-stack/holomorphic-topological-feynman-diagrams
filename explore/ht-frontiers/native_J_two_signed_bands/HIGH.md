# Actual signed compact native J band [80,81]: exact directed pass

**Result.** In the original fixed Gaussian \(a=-1\) normalization and published **unit-cutoff renormalized equality density** \(j(b)\),
\[
 \int_{80}^{81}j(b)\,db\in
 [\,0.000233240781108446,\ 0.000338818403276302\,].
\]
Each of the four closed quarter-band integrals is strictly positive. This is **not** a claim of pointwise positivity on the open band, a finite-width slope, or a bound for total \(J\).

## Native sign and omission proof structure

Reconstruct the exact signed residual in the actual published common-radius decomposition \(R=B U_0+C U_1\), \(j=R-H_1K_0\sqrt b\,B+k/b\) on this band. Both signed envelopes \(U_0,U_1\) are valid **throughout** each quarter cell. The upper/lower elementary radii kernels are those in the pinned published `MIXED_EAR_DN_GAUSSIAN_J_FULL_RADIUS_COVARIANCE_REPLAY.js` and `MIXED_EAR_DN_GAUSSIAN_J_POSITIVE_COMPACT_LOWER_REPLAY.js`, as used separately in the cold [1,4] witness. Same \(s=\sqrt L\) radial restriction \(s\le4\), with analytic directed upper and lower tails (not an omitted negative signed term). The radial envelope signs determine which B/C endpoint is used **after** integrating the whole s profile.

The actual high-source positive shape bank retains \(j=52,\ldots,111\). Every retained row is authenticated; all 5010 signed native residues, true mass, exact positive Beta/binomial antiderivative primitives, and the three independent Fraction/active moment modes are replayed. For each of four b quarter cells the directed 384-bit Poisson band weights multiply the exact positive native X masses **before** the shared BP(3/2,1/2) and BP(3/2,3/2) pin bounds; the original factor 1/2 in C is retained. Omitted source mass follows the proven active-mass weighted tail split of the old [80,81] mass witness: the B bound for the whole length-one band is <\(4.583651185\cdot10^{-9}\), C half. The same pointwise tail bound times \(1/4\) is added to each signed cell's **upper shape mass**, so it is charged on the adverse side wherever required by the signed U or subtraction bounds. All positive shape sums overlap the prior cold whole-band B/C enclosure. This gate checks agreement, not exact identity of directed intervals under subdivision.

The negative common subtraction uses the correlated B upper/lower on each exact cell, multiplied by the opposite \(\sqrt b\) endpoint and the matching \(H_1K_0\) bounds. The scalar \(k\log(b_{\rm hi}/b_{\rm lo})\) is independently enclosed by a 12-term rational atanh series with a true upper remainder, not a sampled log. The resulting integrated signed interval uses all actual radial, shape and counterterm factors; no replacement by a positive scalar elasticity was used.

## Exact run receipt

Outward integer intervals in units \(10^{-18}\):
```text
SIGNED_J_QUARTER_0_OUTWARD_1E18 58766818645437 85310163761228
SIGNED_J_QUARTER_1_OUTWARD_1E18 58460686648266 84904275020955
SIGNED_J_QUARTER_2_OUTWARD_1E18 58157135525353 84501664533626
SIGNED_J_QUARTER_3_OUTWARD_1E18 57856140289389 84102299960494
ALL_MODE_B_QUARTER_SUM_OUTWARD_1E18 615321462752436 615831936357943
ALL_MODE_C_QUARTER_SUM_OUTWARD_1E18 306405655168506 306747862278582
SIGNED_R_b80_81_OUTWARD_1E18 162373340188255 255868870132508
SIGNED_J_b80_81_OUTWARD_1E18 233240781108446 338818403276302
OMITTED_ALL_OTHER_MODE_B_WHOLE_UPPER_1E18 4583651185
COMPACT_NATIVE_SIGNED_J_b80_81_PASS 60 5010 4 560
NODE_RSS_MAX_KIB 80588
WALL=4.083
```

Independent exact replay reproduced every directed integer above (process RSS can vary). Run from the repository root with `node --max-old-space-size=160 high.cjs`; optionally pass the directory containing the [pinned native Python inputs](../../../certificates/ht-dn-linked-native-source-fifty-six-to-sixty-four). The checker authenticates both input files before importing arithmetic, and caps the high-mode subprocess.

## What remains

The two-sided radial bounds are inherited from the published signed profile identities and directed tails, not an assumption on monotonicity of j. The [low band](LOW.md) covers [0,1]; the gap [4,80] remains open.
