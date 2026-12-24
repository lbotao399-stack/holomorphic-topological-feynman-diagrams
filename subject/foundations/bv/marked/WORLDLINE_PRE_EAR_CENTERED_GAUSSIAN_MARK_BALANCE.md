# Exact centered-Gaussian mark-balance criterion before reduction

This is a precise pre-reduction statement in the established real worldline normal form, not a claim about every marked nonbridge ear in entry 10. It gives a sharp obstruction to deducing pre-ear covariance from any post-reduction radial multiplier theorem.

## One parallel collision wall: weighted marks

Let P_t(x)=erf(x/(2√t))/2, G_t=P_t'. For m parallel oriented copies, factor out the common product of orientation signs (restore it at the end). The distinguished mark on physical edge i is the smooth density
     
    D_i,t(x)=G_(t_i)(x) ∏_(j≠i) P_(t_j)(x).
     
Define its mass M_i(t) by the integral over the normal line, and keep all t_j positive but independent. For m even every individual D_i is odd, M_i=0 exactly, and D_i tends to zero distributionally with normal first-moment error O(√t_i). For m odd each D_i is nonnegative, and product differentiation gives ∑M_i=J=2^(1−m), exactly for every positive tuple. At equal times they are all J/m. Every M_i depends only on width ratios, by the common scaling of x.

If t_i is much larger than the other normal times, it captures essentially all the contact mass. More quantitatively, for odd m≥3,
     
    0≤J−M_i≤(2^(2−m)/π) Σ_(j≠i) √(t_j/t_i).
     
To see this, replace each |P_(t_j)| by 1/2 by a positive telescoping product deficit, bounding the other m−2 factors by 1/2. The expectation of an individual deficit under G_(t_i) is at most ||G_(t_i)||∞·||P_(t_j)−sgn/2||₁ = √(t_j/t_i)/π. The sign agreement on either half-line follows from odd m. Thus by choosing t_i=h and all remaining t_j=h³, every vertex of the nonnegative mass simplex is obtainable as a limiting mass vector J e_i. This is a statement about extremal vectors, not surjectivity onto the entire simplex.

For fixed real weights w_i, the **single weighted contact coefficient** Σw_i M_i is ratio-independent iff all w_i coincide, for odd m. Necessity follows from the dominant-width paths, and sufficiency from product differentiation. More sharply, if the weights are not constant, the actual weighted coefficients for positive width ratios fill precisely (J min w,J max w), with the extremes in the closure. Each M_i>0 at every positive tuple; the ratio space is connected, the coefficient continuous, and the two dominant-width paths approach the two endpoints. Divergence of ratios is not required to disprove invariance: m=3, w=(1,0,0), widths (h,h,h) and (3h,h,h) give 1/12 and arcsin(3/4)/(2π) respectively. The dominant path (h,h³,h³) instead tends to 1/4 with deficiency ≤h/π. Alternating width choices can prevent a distributional limit although every individual heat kernel is centered and every t_j→0.

## Uniform local normal-change estimate, including tangential spectators

Fix one wall l(x)=0 and local coordinates x=(s,y) with s=l(x), constant Jacobian. Suppose there are other linear worldline differences q_f not proportional to l, and bounded centered primitives for those factors. Put the remaining smooth test/spectator factor into a compactly supported C¹ function W_i(s,y) (edge-dependent real or complex weights allowed). Then, for compact support fixed uniformly, the integral with D_i,t(s) and all spectator primitives differs from its contact replacement by O(√max t), **uniform in every ratio**:
     
    M_i(t) ∫ W_i(0,y) ∏_(f not on l) (sgn q_f(0,y)/2) dy,
     
with the fixed linear Jacobian and orientation/differential factors understood. Proof in three elementary steps:
1. The marked normal mass is at most 2^(1−m) in absolute value, and its first normal moment is bounded by 2^(1−m)·2√(t_i/π). Replacing a compact C¹ test by its wall trace costs the first-moment bound. Integrating the trace over all s is justified by the marked Gaussian domination.
2. For each spectator q_f, the pair (l,q_f) is linearly independent. In a tangential coordinate where q_f has nonzero slope, the L¹ primitive-to-sign deficit is 2√(t_f/π) times a fixed inverse slope and compact slice bound. Telescope the finitely many bounded factors and integrate the selected normal G, obtaining a ratio-uniform error.
3. Replacing s by zero in each tangential sign changes it only in a slab of tangential width O(|s|), since q_f is affine in s and has the same nonzero tangential slope. Use the same normal first moment. Coincidences between distinct tangential walls have zero wall measure and no new term is introduced.

In particular ratio invariance for **all localized tests** of a selected odd wall under smooth edge-dependent weights requires equality of their wall traces wherever the product of the surviving spectators is nonzero: dominant-width limits distinguish any two unequal traces. Equality of wall traces is also sufficient here, and the weights can differ off the wall. This criterion concerns the *sum of the marks present in the proposed amplitude*. It cannot be imposed after collapsing their relative normal scales unless those marks were shown to be balanced first. For time-dependent tests or spectator kernels the estimate carries their uniform compact support and C¹ trace bounds; blow-up of these bounds, or independent singular factors in the same normal, is not covered.

## Consequence for a proposed pre-ear Gaussian substitution

For a **specified commuting wall-reduction test** the previous estimate is enough: the pre-ear substitution must pull a fixed post-ear test back to compactly supported C¹ normal/tangential data with uniform bounds, preserve the wall coordinates up to a fixed nonsingular linear change, and assign a common wall trace to every coincident marked edge in each odd bundle (or include exact additional contact terms compensating unmatched traces). Then the weak contact limit commutes with the reduction for arbitrarily independent centered widths, with O(√max t) error on compact tests. For noncompact amplitude tests one additionally needs a separate uniformly small far-tail bound to pass from compact tests to the graph integral. For a mixed bridge, the already proved independent-coordinate tensor factorization is an alternative route: it gives the canonical delta on the bridge with unit flux when the other component distributions have been defined independently. It is not a license to multiply overlapping nonbridge distributions.

No such identification or uniform trace bounds have been proved here for all actual entry-10 pre-ear kernels. Centered Gaussians alone are insufficient, because the explicitly defined triple-parallel normal substitution above changes a contact coefficient without changing post-reduction pointwise limits. Likewise a subsequent post-reduction O(√ε_u+√ε_v) multiplier theorem cannot repair this loss of wall data. The result is a normal-form criterion and sharp local obstruction with exact ratio limits, not a claim of a discovered unmatched bundle in the specific entry-10 graph.

## Sharpness of the uniform-test hypothesis: a derivative contact in the even pair

The bounded-test hypothesis matters independently of mark balance. Take the even parallel pair, one lower mark, fixed a,b>0, and multiply its density by ε^−1/2. The signed mass is still zero, but the first moment is exactly

   ∫ x G_(aε)(x) P_(bε)(x) dx
     =2aε∫ G_(aε)(x)G_(bε)(x) dx
     = a√ε / √(π(a+b)).

The first equality is Gaussian integration by parts, the second is Gaussian convolution at zero. Taylor expanding a compact C² test through its linear term, with remainder bounded by ||φ''||∞ x²/2, gives the exact distributional limit

   ε^−1/2 G_(aε) P_(bε) → −a δ' / √(π(a+b)),

with O(√ε) error for fixed a,b. Signs use δ'(φ)=−φ'(0). Even the balanced two-mark sum under the same amplification has the nonzero limit −√((a+b)/π) δ'. Thus the unamplified even-wall vanishing is not uniform under the ε^−1/2 growth that can model a singular spectator or test after a nonbridge rescaling. This is a concrete mathematical obstruction to interchanging a contact limit with an unbounded ear map; it does not assert that the actual entry-10 ear supplies that scaling.
