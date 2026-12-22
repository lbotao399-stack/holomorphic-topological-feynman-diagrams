# Three-site co-ray power count at the end of a fixed-shape KAK placement

This concerns tau -> 1 at one fixed true labelled triangle and finite mode k in KAK_DOUBLE_PARSEVAL.md, not a radial escape with one vertex held finite. In particular every true opposite side D_i and f_k(D_i) is constant in the placement; the original true phase is constant and is not used as endpoint damping. We derive an exact leading signed-coefficient formula and an integrable envelope, without deciding whether the coefficient vanishes or what its sign is.

Write v=(1-tau)/(1+tau). At each internal angle w, set
    lambda_i(w)=(1-a_i w)/(1+a_i w),    A_i(w)=Re lambda_i(w)>0.
For the moment use A_i(w) solely for this positive real Cayley part, not the distinct axial cosh score. All lambda_i range over a compact right-half-plane set since the fixed template radii are strictly below one. The actual post-boost Poincare point is
    b_i=(1-v lambda_i)/(1+v lambda_i).
Thus all three vertices approach one ideal ray, with comparable radial deficits and angular displacements of order v, uniformly in w. After the outer rotation phi, the only exceptional outer arcs are necessarily the three shared arcs of the ideal anchor angles. No separated escape pole exists at this end.

## Axial arcs and exact leading signed coefficient

At the P3 arc put phi=v u, and Q_i(u,w)=|2 lambda_i(w)-i u|. Then, uniformly for bounded u and on the full internal angle circle, the original Poisson factors have limits
    P3(i) ~ 2 A_i/(v Q_i^2),
    P0(i) ~ v A_i/2,
    P5(i) ~ v A_i.
Consequently
    (P0P3)^(5/4) P5 ~ v A_i^(7/2)/Q_i^(5/2),
    cosh t_i -> Q_i/(2 A_i),
    s_i = log(2/v)-log Q_i+o(1).
The divergent common axial offset cancels **within each original score** because each X_i=s_i-(s_j+s_l)/2 and each Y_i=s_j-s_l is a difference. Equivalently, every exponential row has sum of tilts zero, and at the shared axial pole its total hot exponent is sum d_i=7/2, independent of mark or row. The total Poisson exponent is still ten. Replacing the three s_i in the original A-E score by sigma_i=-log Q_i gives the exact leading folded kernel
    H_+(u,w) = prod_i [A_i^(7/2)/Q_i^(5/2)]
               * sum_i sqrt(Q_i/(2 A_i)) f_k(D_i)
                 [cosh X_i(sigma) cosh Y_i(sigma)
                       - cosh(3 Y_i(sigma)/2)].
Here the common positive original folded factor sqrt(2)/3, (2/pi)^3 and overall factors can be restored separately. The leading kernel has **not** replaced any original weights by unweighted angular averages. Neither individual marked signs nor nonvanishing of its signed integral are assumed.

For domination, the exact boosted denominator in either axial arc is uniformly comparable to v^2+phi^2 at every site (after centering the arc). This follows because its radial deficit is comparable to v, its angular shift is O(v), and all lambda_i lie in the fixed compact half-plane set. The two nonaligned anchor denominators stay uniformly bounded away from zero. Thus for each original monomial separately, absolute profile is bounded by
    C v^10/(v^2+phi^2)^(7/2)
      = C v^3/(1+u^2)^(7/2)
on the whole expanding rescaled arc. Fixed true side factors are harmless. This integrable bound controls all u,w, rather than only the leading source evaluation. It justifies the exact scaled signed axial contribution by dominated convergence. At the P0 arc phi=pi+v u, the two axial Poisson factors exchange at leading order; P5 retains the same leading denominator, and s_i is replaced by its negative. The original cosh scores are invariant under this simultaneous sign reversal. Hence the two leading axial kernels are identical; the other axial arc is not an independent opposite-sign cancellation.

## Third pole and off-pole signed cancellations

At the shared P5 arc the raw marked row has hot exponent three and total power ten, so its envelope is
    C v^10/(v^2+phi_local^2)^3
      = C v^4/(1+u^2)^3.
Here both axial anchor denominators are bounded away from zero throughout the fixed arc. Because all three actual boosted disk positions differ from each other by O(v) uniformly in w, the s_i differences, and hence each X_i and Y_i, are O(v) uniformly on this whole arc. The complete original A-E score is therefore O(v^2), not an arbitrary sum of raw positive row terms. One can multiply the root marked envelope by this O(v^2) before integrating (the un-tilted original marked product has the same p=3). The signed P5-arc contribution is consequently O(v^7), including its whole angular tail. Away from all three arcs every anchor factor is O(v); the original marked product is O(v^10), the same axial differences remain O(v), and the signed mean there is O(v^12). This covers every outer orientation sector, including tails between fixed arcs.

## Resulting boundary envelope and remaining open coefficient

With both normalized angles in the Haar mean, define
    C_axis = (2/(2 pi)) integral_over_w(normalized) integral_R H_+(u,w) du.
The actual signed two-angle prephase mean is v^4 C_axis + o(v^4). In particular it is O(v^4) without a sign or nonzero coefficient assertion. The radial factor is
    sinh R dR = (1-v^2)/(2 v^2) |dv|,
so absolute integration of the signed two-angle mean near this endpoint is O(v_0^3). In fact the same absolute bound holds when integrating the absolute *already folded signed* outer density at each fixed v; it does not assert separate unregularized all-mode traces converge. The fixed true phase only multiplies the displayed coefficient by a common positive constant and is not a substitute for this placement estimate.

The leading signed coefficient can still cancel among the actual mark terms inside H_+. No argument here establishes its sign or rules out zero. The coefficient is one exact lower-dimensional candidate for subsequent analysis, distinct from the previously proved finite-third-site escape families. Nothing is claimed for a whole true-shape radial integral or K5 sign, and no numerical run or publication was made.

Equivalently, in the two normalized angular variables the estimate is
    integral_over_w integral_over_phi |F(v,phi,w)| <= C v^4
for the already folded signed density F before its positive true phase. It is not the claim |F|<=C v^4 at every fixed orientation. On a v-scale axial peak the pointwise envelope is of order v^3 and the extra v comes from actual normalized angular measure. Multiplication by the positive fixed-shape phase changes the bound and coefficient by the same positive constant.
