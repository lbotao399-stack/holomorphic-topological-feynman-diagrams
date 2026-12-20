# Actual six-loop W5 Wick sum retains an elliptic azimuth

## Claim and original graph

For one original six-loop H=T=1 bare graph, with rational holomorphic source and zero real source, the exact positive-domain scalar representation after all series/parallel fractions and both trivalent satellite integrations has a genuinely nonexact elliptic differential in the remaining relative azimuth. This holds for the **signed physical Wick sum**, not just an individual scalar period. The final radial and longitudinal integrations are not performed, so this does not identify the arithmetic class of the fully integrated graph.

Use oriented edges

    01,02,03,04,05,12,23,34,45,56,61,07,73,

chart edge 01, and source (−3,2,0,1,−2,0,1,1) on vertices 0,…,7. Vertices 6 and 7 respectively subdivide the rim 51 and form the ear on axis spoke 03. The source sums to zero. The graph is Laman by explicit exhaustive check (or by subdividing a circuit edge of the wheel and then adding one Henneberg-I ear). The reduced W5 and its planar dual do not admit the three-terminal independent-trivalent reduction: their independence number is 2. The signed density is the repository's raw original H=T=1 density, with no smoothing or extra insertion.

## Exact six-loop to five-rim shape reduction

Write a=03 for the axis, c=51 for the cross-rim, x_e for the retained times, C for cycle rows of the reduced W5, M=C diag(x) Cᵀ and U=det M. At fixed ear path fraction p and cross subdivision fraction r, the endpoint source shifts are ((1−p),p) at (0,3) and ((1−r),r) at (5,1). The independent parallel fraction contributes the exact beta integral B(3/2,1/2)=π/2. The ordinary series transfer along an unmarked bare subdivision gives x_c times its source from its unique cross-column holomorphic differential; all remaining four retained holomorphic slots exclude the cross column. Its real bridge is centered and that shared column cannot appear a second time, so it disappears before the reduced real Wick sum. Thus the retained real wedge has five slots, including the cross differential, and one extra axial real Gaussian variable √x_a w_a. Each retained current is affine in p,r. Integration in p,r is exactly the uniform degree-at-most-four polynomial average. The direct original 13-edge matrix check uses five exact interior rational nodes for each fraction and freshly computes all cycle quantities; it does not depend on the sparse coefficient algorithm.

The normalized real covariance formula is

    covariance(w_e,w_f) = (δ_ef/x_e − c_eᵀ M⁻¹ c_f)/2.

Five wedge slots and the extra axial variable require three covariance pairs. Only the axial diagonal can occur. The four holomorphic currents each have a U denominator, and the original measure contributes U^(−3/2). The natural reduced scalar pole is therefore q=17/2; after compensating the possible axial diagonal, the finite shape kernel is proportional to

    x_c x_a^(−1/2) P(x) / (8 U^(17/2))

with P polynomial, and with exact uniform fraction integrals and orientation included. At x_c=0 the cycle matrix M stays positive definite (cross contraction preserves loop rank), and all cross covariances are off diagonal. Thus a_c≥2 in every surviving Schwinger term. The slice P|_(x_c=0) gives exactly the whole set with a_c=2. The original signed check after dividing out x_c gives

    69361773084659270920231685 / 17854394882835437354214418425294

after removing the common (π/2) U^(−3/2) factor at times (1,2,4,5,7,11,13,17,19,0), U=1243709. A sign from the oriented cross split is fixed by this original chart comparison.

The sparse replay independently assembles the same slice with fundamental cycle minors and integer tree-current polynomials. For complementary sets A (five real columns, one of them the cross) and B (four holomorphic columns), it uses det(C_A) det(C_(c,B)) and the exterior shuffle sign, then all 15 real Gaussian pairings. In the bare balanced source the shifted current numerator is linear in p,r, so each monomial p^i r^j uses the exact uniform moment 1/((i+1)(j+1)). The 3600 scaling clears all such denominators. The integer convolution uses eight independent time exponents; each slot has radix 8, except for the compensated axial slot of radix 9. The replay verifies each no-carry exponent inequality and the full accumulated coefficient l1 bound 2,775,022,575,800,160 < 2^63 before exact int64 scatter addition. It finds 484,321 nonzero monomials. All resulting raw a values pass the positivity and individual upper-pole checks. The earlier Hepp absolute-convergence argument applies to the exact summed residual and makes every surviving monomial individually convergent.

## Physical angular log witness, with two exact shape evaluations

For each scalar term use the position dictionary with β_e=q−a_e in D=17 and fix z₀=0,z₃=e₁. Integrate rim vertices 2 and 4 using their three-terminal formulas. The raw powers on these six links are integers; hence each satellite has three half-integer β powers. The only half-integer **raw** a is the compensated axis. All terms therefore share the same pi normalization in the satellite/propagator dictionary, and their signed rational coefficients can be summed in a single channel before the angular integration.

Write the two off-axis terminals as z₁=(x,r₁ n), z₅=(y,r₅ m). All factors after the satellite integrations are independent of u=n·m except the cross propagation. Define A=(x−y)²+r₁²+r₅², B=2r₁r₅, and δ=A−B. The original relative azimuth factor for a_c is

    I_(a_c)(δ) = integral_0^2 [v(2−v)]^(13/2) (δ+Bv)^(−(17/2−a_c)) dv,

with v=1−u. For j<a_c−1 the j-th derivative in δ is integrable at δ=0. The derivative of order a_c−1 contains the first endpoint logarithm: on v>>δ its leading integrand is a nonzero constant times v^(-1). More explicitly for a_c=2,

    I_2(δ) = I_2(0) + (13/2) 2^(13/2) B^(−15/2) δ log δ + O(δ),

at fixed B>0. This follows by differentiating once, splitting at a fixed small v and at v of order δ, and integrating the leading 1/v term. For a_c>2 no term δ log δ can occur because the first derivative is continuous. Along a concrete real radial path with x=y and r₅−r₁=t, δ=t²; B and all non-angular factors are real analytic at t=0, since the three terminal distances for each star remain positive and form a strict triangle. Hence no analytic factor or a_c>2 term can cancel the t² log|t| coefficient.

At the limiting coincidence z₁=z₅ the two star factors have the same three side lengths. The code computes the coefficient directly from its a_c=2 polynomial: evaluate the exact two satellite Laurent-perimeter formulas at those side lengths, multiply the three direct Gamma factors and direct powers, and sum the **signed** integer-monomial coefficients. For axis distance 1 and shared-terminal distances (s,t) to the two ends of the axis, the two exact values in the code's raw common-normalization convention are

    (s,t)=(1,1):  −68028488951304985/653184,
    (s,t)=(2,5/2): +26734785045632114474426742387/46479864884992000000000000.

The common omitted factors include the positive cross Gamma, axial/series normalization, sphere measure and the denominator clearing scalar; both signs are relative to the tested original chart. This certifies survival of the first logarithmic angular coefficient, not merely a nonzero unintegrated Wick numerator.

For δ>0 use w²=A−Bu and Y²=(w²−(A−B))((A+B)−w²). Every differential in the above finite sum is a coefficient independent of w times w^(−2k)Y^13 dw with integer 0≤k≤6. They are all of the second kind and live on the same smooth genus-one quartic. At finite branch points they are regular; at zero and infinity the Laurent expansions cannot contain a residue because the relevant exponents are even. The physical interval is half the real oval, with the usual reversal of sheet/orientation. A nonzero t² log|t| term proves that the signed oval integral is not identically zero, so the differential is not exact for generic remaining shape. Residue-free Liouville log terms cannot change this conclusion (trace/norm as in the companion azimuth note). This demonstrates surviving elliptic geometry at an actual integration step. It does not prove survival after the remaining integrations, which might still give a simpler global constant.

## Replay

Place hepp_w5_angular_coalescence.py on the same PYTHONPATH as pinned explore/circuit-general/cores from a2a2f09724735498075b8050a9ec0b02d33f87c7. Python 3, NumPy and SymPy are required. The lower independent original check is hepp_w5_scalar_elliptic_leading_asym.py, from the same directory. Numerical quadrature and integer-relation fitting are not used.
