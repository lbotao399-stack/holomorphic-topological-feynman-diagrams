# Unique limiting angular branch and transversal first-onset crossing

For the true right-isosceles source, first positive finite placement infimum r* lies in the strict exact bracket
    .5315728300 < r* < .5315728301.
On the pinned radial window [.5315,.5316], the generic score, normalized by apex mark and full squared projected spread, has a unique maximizing continuous standardized angle, up to exact tip-exchange and orientation symmetries. Its maximum increases strictly with r (derivative >.38 on this window) and crosses zero exactly once. At the onset the standardized rotation has x=p/u between .08296838 and .08296840. No monotonicity is claimed outside this pinned radial window, no unique angular maximizing claim is made for unrelated unnormalized angular carriers, and no Haar conclusion follows from this optimization.

The generic onset is a single branch within the already verified finite/generic positivity equivalence. Every finite placement is strictly negative at r*. For r just above r*, the local analytic envelope of the normalized finite score has one transverse limiting cutoff y_c(r), y=b², with
    1.11 < y_c′(r*) < 1.25,
and the physical finite boost boundary satisfies
    .46 < lim_{r↓r*} v_c(r)²/(r−r*) < .53.
This is a square-root opening from infinite shear, not an interior finite-boost fold. The uniqueness statement for this finite envelope is local near onset, where the compact angular maximum remains near the verified limiting branch.

## Exact angular coordinates and optimization

Use the finite onset factorization and residual chamber from [the first-onset factorization](23-FINITE_ONSET_INFINITE_SHEAR.md). A possibly nonnegative generic normalized score can be placed in the standardized apex-extreme / toward-median chamber using the discrete tip and reflection symmetries. At b=0, put x=p/u and S=sqrt(1+x²). Then σ=x(S+Tx)/(S−T), A=1+Tx/S, B=1−T/S. With f=√A,m=√B, true generic normalized score is
    U(T,x)=q_A(σ)+k[f q_F(σ)+m q_M(σ)],
where q_A=(-1+3σ−σ²)/2, q_F=(1−σ−σ²)/2, q_M=(−1−σ+σ²)/2. In this order chamber g is the full spread. Corner checks show x∈(.063,.106) for σ∈(.39,.65) throughout the pinned radial ranges. All other angular sectors have normalized upper <−.00058: wrong-order cones give at least .06/84 strict margin, and the .5316 aperture verifier’s high/low-gap endpoint guards can be strengthened to −.00058. Ties follow by strict-order limits with nonzero leading projected spread, since the two canonical right input directions are independent. Thus these are genuinely excluded from maximizing near the onset; not merely strict at each finite v with vanishing unnormalized score.

The exact derivative checker uses T∈[.8288,.829], k∈[.95155,.953], k_T∈[0,.5] (prior exact beta envelopes). One interval evaluation on x∈[.063,.106] gives U_xx<−56. Further U_x(.080)>.19 and U_x(.086)<−.20. Thus a unique stationary angle x*(r) exists and is analytic and strictly maximizing in the residual domain. On x in [.080,.086] the interval derivative U_T lies in (.443,.900), and .87<T_r<.873 gives maximum slope >.38 (and <1.8 by coarser T_r<2). With the crossing bracket below, the maximized normalized residual score remains >−.00018 over the entire pinned radial window, so its max is the full normalized angular maximum, not an excluded sector. At the crossing, normalized and unnormalized generic scores have the same maximizing zero because their normalization factors are positive there.

## Directed exact tiny radial bracket

Use x0=2·.041413/(1−.041413²) once, not a grid. Strict concavity gives
    max_x U(T,x) ≤ U(T,x0)+|U_x(T,x0)|²/112.
At r=.5315728300, exact directed q, J1 and square roots give this upper <−2.97·10^−11. At r=.5315728301, U(T,x0)>2.98·10^−11. The prior finite⇔generic theorem and strict radial derivative yield unique crossing within this bracket. On this exact radial subinterval k is enclosed by its certified endpoint intervals using monotonic k. The directed U_x tests at .08296838 and .08296840 are respectively strictly positive and strictly negative uniformly on that subinterval.

## Finite shift and shape of opening

Continue the normalized score into analytic coordinates (r,x,y), where x denotes the b=0 seed angle and σ=σ(T,x) is held fixed as y=b² increases; finite reconstruction is analytic near y=0 by the nonfolding formula y=(T²−t²)/(S²A²), t_x<0 in finite inverse coordinates. The derivative U_xx is strict at the angular maximum and implicit continuation gives a unique nearby maximizing branch for finite y. All other angles have a strict gap at r*,y=0 and cannot produce local positive scores approaching onset: outside the chamber they were exact negative, inside away from the max use compactness and U(y)≤U(0). Existing shear divergence shows every positive placement approaching the first onset has y→0. Hence the local score envelope describes all relevant angles up to the symmetry copies.

At y=0, with α=1/(1+x)−2x/(σ+x²), E=1/(σ−x)−x/(1+x²)+2x/(σ+x²), the inverse shape derivative is x_y=S²A²/(2T²E), the log geometric derivatives are α x_y/2−1/4 and (α+1/x)x_y/2−σ²/4, and s_y=σ(σ²−1)/3, G_y=1. The exact quartic score expansion gives U_y on the tightened radial/angle rectangle in (−.5021,−.5020). Direct U_T there lies in (.6465,.7174) even leaving k_T in [0,.5]. Since at angle maximization the x derivative vanishes, envelope y_c′=−U_T T_r/U_y ∈(1.11,1.25). At onset b=2vT/[SA(1+v²)] along the finite reconstruction, and T/(SA)∈(.773,.774), proving the physical v² opening coefficient. This gives local sign positivity precisely below that finite envelope cutoff for r just above the onset (on the maximizing ray), and no claim about other larger radii.


## Exact replay

Run `python 26-exact-angular-onset.py` for the angular and radial derivative bounds, first zero bracket, and aperture opening. Run `python 27-strong-angular-exclusion.py` for the same aperture bounds as `24-onset-aperture-05316.py` with the strengthened strict negative bounds for the excluded angular sectors. This proves local radial monotonicity in the stated window only.
