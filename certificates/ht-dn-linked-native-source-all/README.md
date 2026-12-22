# One simple peak for the positive linked DN pin response at every source

**Theorem.** For every real linked source (λ>0), the positive fixed-source DN scalar pin elasticity has exactly one critical point on the physical observation domain (p>0). It is a nondegenerate global maximum. The derivative is strictly positive before the maximum and strictly negative after it. Here (λ=2b) is the source parameter of the [fixed-source linked mixture](../ht-dn-analytic-positive-deficit-all-native-modes/ht-dn-Poisson-linked-fixed-source-mixture.md); the mode weights are proportional to (λ^{2j}/(2j)!), not free positive weights. Neither this theorem nor the certificates assert a one-peak property for the full signed DN carrier. The limit (λ=0) is not included.

## 1. Native criterion and physical transfer

For native (0<X<1), put (u=1-X) and write the linked density as
$$
 \rho _\lambda (X)=\sum_{j\ge 0}\frac{\lambda ^{2j}}{(2j)!}u^{j+2}g_j(X),
 \qquad q=\rho _\lambda /u^2,\quad B=uq,
 \qquad V=(1-3X)q+Xu q',\quad C=V'B-VB'.
$$
The native density and its mode normalizations come from the [positive Catalan generator](../ht-dn-analytic-positive-deficit-all-native-modes/ht-dn-native-exact-Catalan-generator.md) and [positive density theorem](../ht-dn-analytic-positive-deficit-all-native-modes/ht-dn-native-all-mode-positive-density.md). In particular (q>0), including on the closed native support; (V(0)=q(0)>0), (V(1)=-2q(1)<0). The true linked deficit obeys (Δ≥13λ²/200 > 0) by the [native deficit theorem](../ht-dn-analytic-positive-deficit-all-native-modes/README.md) and the first nonzero mode. All source series and derivatives used on finite source charts converge uniformly by their analytic mode-tail bounds.

With (D_X=X∂_X) and (m=Xρ_λ),
$$
 uD_X\log m=V/q,\qquad u^2D_X^2\log m=XC/q^2.
$$
It is enough to prove the strict alternative (V>0) or (C<0) at every native point. To see why, let (y=−log X), regard (m) as a function of (y), set (F(y)=∫₀ʸ m(s) ds), and write (Q=m/(Δ+F)), (h=(log m)'_y=-V/B). Then (h'_y=XC/B^2) and (Q'_y=Q(h-Q)). On (h≥0), the gate gives (h'<0). The strict endpoint signs imply that (h) crosses from positive to negative just once. Near (y=0), (m) vanishes quadratically and (h-Q>0); after (h) turns negative, (h-Q<0). On the positive-(h) part, the integrating factor for ((h-Q)'=h'-Q(h-Q)) is positive and makes ((h-Q)) strictly decreasing. Thus each submaximal positive level of (Q) has exactly two switches. The native zero extension (m=0,F=0) before (y=0) contributes no extra switch.

The [exact physical Mellin representation](../ht-dn-analytic-positive-deficit-all-native-modes/NATIVE_MELLIN_DECONVOLUTION.md), with conventions in the fixed-source mixture note, gives the physical ratio as a convolution quotient in the logarithmic observation variable with the strictly confluent TP3 kernel of (log G_1-log G_{3/2}+log G_{1/2}), where (G_a) are independent unit-rate Gamma variables of shape (a). This is a statement about the ratio, not averaging individual mode elasticities. See the [TP3 transfer proof](../ht-dn-linked-eventual-native-curvature/TP3-TRANSFER.md). Briefly, for a possible physical level (c), convolve (m-c(Δ+F)). Each attained (c>0) is strictly below the maximum native ratio by positivity of the averaging weights, so the native expression has two switches. A strict confluent three-row determinant at the switch columns then rules out three physical zero conditions, counting multiplicity. The physical ratio tends to zero at both ends and is positive inside; therefore it has one nondegenerate maximum. Any stationary point at a lower level would supply a double condition together with the crossing on the opposite side. This also proves the strict open-side derivative statements.

## 2. Exact coverage of the native gate

All chart endpoints below are closed. The origin (X=0) and terminal point (X=1) also satisfy the exact endpoint identities above.

| Source interval **(λ)** | Verified method |
| --- | --- |
| ((0,64]) | [Published compact certificate and its prior chain](../ht-dn-linked-native-source-fifty-six-to-sixty-four/README.md). |
| ([64,86]) | Exact native compact certificates, covering all (X) by directed Bernstein intervals. |
| ([86,112]) | Analytic (X≤1/5) and (X≥319/320), plus six exact projective (C<0) charts over the remaining closed interval. |
| ([112,∞)) | Analytic edge charts plus seventeen projective charts with source floor 112; the final six cover ([112,200]) and overlap a separately verified ([200,∞)) theorem. |

### A. Compact source range ([64,86])

The narrow first slab uses the established compact interval source checker with corrected exact factorial tails for upper (λ=4097/64). Remaining slabs use source-correlated Taylor polynomials converted to Bernstein form in (λ), with the exact lower-endpoint modal weight absorbed before rounding, and a separately accumulated directed Taylor remainder and factorial tail for each field (V,V',B,B'). In the local right chart (X=15/16+w/16) the derivative determinants are scaled by the positive chart width; right modes are truncated separately because of the extra powers of (1-X). The global and local tails pass strict (10^{-17}) and (10^{-24}) bounds respectively. Directed Bernstein products include both linear and quadratic interval errors. Each rectangle is accepted only by a strict (V) lower bound or a strict (C) upper bound.

The correlated witness for ([4097/64,257/4] × [11/16,3/4]) is replayed independently before the remainder of that slab. A “known” leaf for any other source slab is only its **same-run** certified right chart, not certification imported from a different source interval. The exact signed finite differences and mass identities authenticate the modes; selected independent Fraction sums check the source weighting, shape conversion and product normalization.

### B. Source range ([86,112])

The analytic left guard uses (z=λ X/2) (different from the projective source variable below). For (0<z≤.72), the slope lower bound
(1-z-6z/86-.224z-.012z>0) gives (V>0).
On ([.72,2]) and ([2,4]) the respective upper bounds for the scaled native curvature are
$$
 -.9296z+.442+(.265z+.242)^2,\qquad
 -.9057z+.646+(.300z+.386)^2,
$$
strictly negative by the rational endpoint checks and convexity. All decimal constants here are rational bounds. The clipped reference uses the sharper Chernoff probabilities (.000273) and (.00034), respectively, not the looser (.001) used for the within-mode categorical bound. The deterministic residual coefficients are then below (.26448) and (.29987). For (z≥4) and (X≤1/5), the nine directed Gamma/posterior slabs give normalized curvature upper bound strictly below (-.0027), including the closed (X=1/5) seam.

At the right, (u≤1/320) and (t=λ√ u<6.262). The reference law has weights ((t^2/4)^j/[j!(j+2)!]); its decreasing birth rate implies (Var(J) ≤ E[J] ≤ t/2). In the exact modal correction (R=E[B_J(X)]), the inherited Gamma bounds are (|B'_j|≤46/(j+1)), (|B''_j|≤2500/(j+1)), (B_j(1)=1). Hence (R≥.85625). Exact differentiation of the normalized expectation bounds the adverse curvature by
$$
 u\,\frac{2546u+46(3\cdot1.78+6.27)}{.85625}<634u.
$$
Here the derivative of (D_X log u) is included with its full magnitude; no improved scaling is required. The reference normalized log-curvature is nonpositive and the (Xu^2) factor contributes (-2X). Since (634/320<2(319/320)), the right chart is strict up to its exact closed seam, including (X=1) by its endpoint identity. The detailed derivations and rational guards belong in [ANALYTIC-SEAMS.md](ANALYTIC-SEAMS.md).

On the middle charts, with (s=λ^2) expand (C(s,X)=\sum_{n≥0}c_n(X)s^n). For each chart, the grouped Gamma/modal tail proves (c_n(X)<0) for every (n>N). The finite expression
$$
 P(z_s,X)=\sum_{n=0}^{N} 7396^n\,c_n(X)\,z_s^{N-n},\qquad
 z_s=7396/\lambda ^2 \in  [1849/3136,1]
$$
is (z_s^N) times the truncated physical (C). The normalized grouped bound is proven at both chart endpoints and decreases after the cutoff; one does not infer any infinite tail from a finite scan. One exact directed Bernstein leaf per chart proves (P<0) on the indicated closed rectangle. The chart restriction (z_s≥1849/3136) is exact rational de Casteljau, with independent rational endpoint/midpoint checks at shape anchors.

| (X) | (N) | ((p,q,A_P,A_Q)) for (X=1-p/q+(p/q)(A_P/A_Q)w) | Independent cold time, seconds |
| --- | ---: | --- | ---: |
| ([1/5,23/100]) |158| (4,5,3,80) |44.81|
| ([23/100,29/100]) |147| (77,100,6,77) |52.47|
| ([29/100,3/8]) |137| (71,100,17,142) |28.41|
| ([3/8,5/8]) |137| (5,8,2,5) |15.76|
| ([5/8,4/5]) |132| (3,8,7,15) |13.70|
| ([4/5,319/320]) |135| (1,5,63,64) |15.75|

### C. Source half-line ([112,∞))

For floor 112 the analytic charts cover (X≤13/50) and (X≥319/320); the left splits at (z=6) and uses a bounded slope sector followed by the centered Laplace/Poisson residual estimates. Its moving-left rational guards are below (-.0069). The ultra-right Gamma compensation uses the same (46,2500) derivative constants, now with (R>.924) and independent small-, medium- and large-(t) curvature bounds. The additive reference term and errors give strict curvature in each sector, not just at the join.

The first eleven projective shape charts at floor 112 cover ([13/50,37/40]) for every (λ ≥ 112), with (z_s=12544/λ^2 ∈ [0,1]). The final six cover (X ∈ [37/40,319/320]) using the **restricted** source interval (z_s ∈ [196/625,1]), i.e. (λ ∈ [112,200]). It is not asserted that those six unrestricted finite polynomials are sign definite down to (z_s=0). The separately checked floor-200 theorem instead covers every (X) at (λ ≥ 200), using sixteen exact projective charts at (s=40000) plus analytic edges (X≤13/50) and (X≥127/128). The common (λ=200) line is included on both sides; no extrapolation between the two polynomial normalizations is necessary.

The zero-operand optimization in the high-source packed product skips only a bank with identically zero rounded operand. Independent direct coefficient anchors check the projected intervals, and the global directed truncation/rounding envelope still includes terms whose rounded product is zero. No signed contribution is dropped from the error bound.

## 3. Reproduction and scope

The original exact author calculations and separate cold replay both passed: all compact slabs through 86 (including the known-panel dependency), all six intermediate charts, all seventeen charts at source floor 112, and all sixteen floor-200 charts. The receipts validate the native finite-polynomial gate; the analytical tail and endpoint arguments are separate proof dependencies, not consequences of successful replay. See [REPLAY.md](REPLAY.md) for command arguments and dependency hashes, [COMPLETE high and compact omission bounds](HIGH_TAILS.md) for the infinite tails, and [the centered moderate-source truncation estimate](ANALYTIC-TAILS.md) for the six intermediate projective charts.

No statistical inference, floating-point sign test, claims about the full signed carrier, or extension to arbitrary mixture weights is used. The theorem concerns one native-to-physical scalar of the DN boundary problem, not a uniqueness result for all boundary observables.
