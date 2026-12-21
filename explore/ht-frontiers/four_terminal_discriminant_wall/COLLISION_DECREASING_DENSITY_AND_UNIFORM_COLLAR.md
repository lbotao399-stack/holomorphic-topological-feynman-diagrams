# Exact collision density and a fold-free collar for every compact ratio set

For the corrected, regularly normalized four-terminal coefficient at the analytic pin boundary t=1, set z=1/b∈(0,1). Its **entire real phase profile is the Laplace transform of one explicitly decreasing density**. The boundary profile has exactly one simple real zero if its normalized left constant C_coll>0, and no real zero if C_coll≤0. Therefore every compact ratio interval in b>1 admits a positive-width uniform finite-pin collar t>1−ε in which the real profile has exactly one simple root for C>0 and no real roots for C≤0. No effective numerical cutoff ε is asserted, and the analytic extension is not identified with a separately evaluated directly coalesced graph. Complex phase and b→1 or b→∞ are outside this theorem.

## Collision pushforward

Use precisely the regular corrected U_j and P_j=U_j/x^j of the pin-boundary properness proof. At t=1, q_0=(1+z)/2 and P_3=0. Set
`W(x)=(1−x)^(−1/2)(1−q_0x)^(−3/2)`, `A_j=P_jW`, and `I_j(y)=∫_y^1 x^(−3/2)A_j(x) dx`.
The exact collision polynomials have P_j=O(x²) at x=0 and P_j=O(1−x) at x=1. The angular substitution y=xv therefore gives
`F_s(ξ,z,1)=(1/π)∑_{j=0}^2 ξ^j ∫₀¹ y^j I_j(y)e^(ξy)dy.`
Integrate by parts j times. The needed boundary terms vanish: at y=0, I_j is bounded and the factors y^j give the vanishing orders; at y=1, I_j=O((1−y)^(3/2)), so both I_j and its first derivative vanish. This gives F_s=∫₀¹ρ(y)e^(ξy)dy with the integrable signed density
`πρ=I_0−I_1+2I_2+y^(−1/2)(A_1−(5/2)A_2)−y^(1/2)A_2′.`
Direct rational cancellation gives the elementary expression
`ρ′(y)=−[(1−z)²(1+z)/(4π)] √[y(1−q_0y)]/(1−y)^(3/2).`
For verification, put w=W′/W and T=P_1−(5/2)P_2−y(P_2′+wP_2). Then the rational quotient of πρ′ by y^(−3/2)W is
`−P_0+P_1−2P_2+yT′+(yw−1/2)T = −y²(1−z)²(1+z)(1−q_0y)²/[4(1−y)]`.
The standalone symbolic replay checks this identity and all endpoint vanishing factors against the independently derived corrected physical jet.

In particular, ρ is strictly decreasing in 0<y<1, ρ(0)=C_coll by the left Laplace endpoint (or by the finite integral of I_0−I_1+2I_2 there), and ρ→−∞ as y↑1 with integrable square-root singularity. If C_coll≤0 the transform is strictly negative on the whole real phase line. Otherwise ρ changes sign exactly once at y_0∈(0,1). Differentiate the weighted transform e^(−ξ y_0)F_s: its derivative is the integral of (y−y_0)ρ(y)e^(ξ(y−y_0)), which is strictly negative for every real ξ. The positive left and negative right tails guarantee exactly one crossing, and the strict derivative makes it simple.

## Uniform physical collar

Use the independent uniform tail theorem through the analytic collision boundary. Around each fixed b_0>1 at t=1, choose common left and right phase fences. If C_coll(b_0)>0, choose the left fence far enough that S(s)=sF_s(−s)>0 there. This strict sign persists for nearby parameters, and positivity of S′ on the remaining left ray excludes any other left zero. The unique simple finite root persists in the compact phase interval; the right tail remains strictly negative. If C_coll(b_0)<0, the entire profile similarly remains zero-free, since the compact middle remains negative and the left S increases to C<0. If C_coll(b_0)=0, the compact middle is again strictly negative at the boundary and nearby. The left S then increases from a strictly negative fence value to C, giving exactly one simple tail root for C>0 and none otherwise; the right side has no zeros. A finite subcover of any compact b interval makes this physical collar uniform in ratio. No monotone-density assertion at finite t below the earlier threshold is used.

Exact replay: [collision density and threshold checker](verify_collision_density_and_two_thresholds.py). Required tail input: [uniform pin-boundary properness](REAL_PROPERNESS_THROUGH_BOTH_PIN_BOUNDARIES.md) and its cheap exact collision jet replay.

## Exact phase sign in the normalized collision fiber

Let q=q_0=(1+z)/2, and denote the normalized arcsine tilted mass and mean by M(q)=E_arc[(1−qx)^(−1/2)] and m(q)=E_arc[x(1−qx)^(−1/2)]/M(q). With the positive factor g=(1−z)²(1+z), exact integration by parts also gives
`C_coll=g M(q)[2q m(q)−1]/4`,
`F_s(0,z,1)=g M(q)[(8q−1)m(q)−4]/12`.
To verify these without evaluating elliptic integrals, let L=x(1−x), and write the two residual numerator polynomials as L(15q²x²−24qx+8) and xL(35q²x²−60qx+24), over 1−qx, against the tilted arcsine measure. Drop the endpoint-exact derivatives of x^i√[L/(1−qx)] as verified in the symbolic replay. The remaining affine polynomials are 1−2qx and [4−(8q−1)x]/3 respectively, with the common sign and normalization given above.

The mean m strictly increases with q: its derivative is one half of the covariance of x with x/(1−qx), strictly positive for this nondegenerate positive measure. Also m(q)→1 as q↑1, since the denominator diverges while the integral weighted by 1−x stays bounded. Consequently both 2q m(q) and (8q−1)m(q) increase strictly, with one threshold q_C solving 2q_C m=1 and another q_O solving (8q_O−1)m=4. At q_C the second expression is 4−m(q_C)<4, so q_O>q_C. The exact outward rational brackets are q_C∈(0.826114765,0.826114767) and q_O∈(0.907502803,0.907502804), proved by positive-series rational moment enclosures in the replay. Convert to b_C=1/(2q_C−1)≈1.533202578 and b_O=1/(2q_O−1)≈1.226985424. Thus the single real collision zero is positive for 1<b<b_O, sits at ξ=0 for b=b_O, and is negative for b_O<b<b_C. For b≥b_C there is no finite real zero in this normalized collision fiber. These signs are about the collision limit, not the finite-width collar at each b.

**Global phase graph along the analytic collision boundary.** Division by g=(1−z)²(1+z)>0 makes the profile strictly increasing in q for every fixed real ξ. Indeed the normalized density is
`ρ(y)/g = M(q)[2q m(q)−1]/4 − (1/(4π))∫₀ʸ √[x(1−qx)]/(1−x)^(3/2) dx.`
The first term is strictly increasing with q: before integration against the ordinary arcsine measure the derivative of (2qx−1)(1−qx)^(−1/2) is x(3/2−qx)/(1−qx)^(3/2)>0. The negative integral is also strictly increasing with q. It follows that the unique real root is a strictly increasing analytic function of q on (q_C,1), hence strictly decreasing in b on (1,b_C), with no reversal. As q↓q_C it tends to −∞ by the collision tail escape (or compact exclusion at C=0). As q↑1, the normalized constant term diverges positively because M(q)→∞ and m→1, while the remaining double integral against e^(ξy) stays bounded for each fixed ξ (bound its numerator by √x). Thus the root tends to +∞, and the collision root graph traverses the entire real phase axis once.
