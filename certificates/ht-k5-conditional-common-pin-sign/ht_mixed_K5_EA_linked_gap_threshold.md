# Exact finite axial gap interval from the weighted kernel triangle

For sorted physical axial gap variables 0≤a≤b, put p=exp(a/2), q=exp(b/2), z=p². This note determines the full-height sign sector certified by one strengthened linked triangle (a sufficient test, not a necessary sign classification). It is exact for all physical k and requires no height integration.

## Weighted triangle and reduction to one scalar test

Use the earlier fixed-axial-gap kernel triangle K_k(a;·,·). For each fixed pair of heights, the exact Fermi derivative dD/dd≥tanh(d/2), and d log f_k(D)/dD≥1/2 for f_k=exp(D/2)J_k. Hence K_k(d)≥K_k(a)cosh(d/2)/cosh(a/2) when d≥a. Label the axial extremes and middle as i=1,2,3 in order, so the opposite gaps are b,a+b,a. The smallest-edge mark's linked bound is
 B_3 ≤ α B_1+β B_2,
 α=cosh(a/2)/cosh(b/2),   β=cosh(a/2)/cosh((a+b)/2).
This is strictly sharper in most shapes than the unweighted triangle B_3≤B_1+B_2.

As before U_3≤0. In fact U_2+U_3>0 unless a=b=0. For an elementary verification, multiply U_2+U_3 by 4p³q³/[(q+1)(p²q+1)]. The resulting polynomial shifted q=p+x has ascending coefficients
 (p−1)²(2p⁶+p⁵+p⁴+p²+p+2),
 (p−1)(8p⁶−p⁵−p⁴−4p³−p+3),
 (p−1)(12p⁵+3p⁴−p³−4p²−2p−2),
 p²(p−1)(8p²+5p+1),
 p²(2p²−1).
The two non-immediate brackets have all-positive coefficients after p=1+y; small exact algebra is included in the checker. Thus U_2+βU_3>0 on each nontrivial sorted axial triple. It remains only to ensure U_1+αU_3≥0, or equivalently U_1 cosh(b/2)+U_3 cosh(a/2)≥0. The actual linked permutation score then satisfies
 Σ_i B_i U_i ≥ B_1(U_1+αU_3)+B_2(U_2+βU_3)>0
at every height tuple. The full conditional regular A−E sign is consequently strictly negative when the axial pin law is defined.

## Exact gap threshold

Define the following even polynomial in q:
 F_p(q) =
 p⁴(z−2)q⁸ +(p⁸+2p⁶−p⁴+2p²)q⁶
 −(2p⁸+p⁶+p²+2)q⁴ +(2p⁶−p⁴+2p²+1)q² −2p⁴+p².
This is exactly −8p⁴q⁴[U_1 cosh(b/2)+U_3 cosh(a/2)]. The certified sector is:
 * p=1: every q>1.
 * 1<p<sqrt(2): q≥q_*(p), where q_*(p)>p is the unique root of F_p in (p,∞).
 * p≥sqrt(2): empty for this particular sufficient test (does not establish the opposite physical sign).

Proof of uniqueness: write q=p+x. The first four ascending coefficients are
 2p²(p²−1)²(p²+1)²(p⁴−p²+1),
 2p(z−1)(z+1)(7z⁴−6z³+2z²+2z−1),
 (z−1)(43z⁵+5z⁴−16z³+16z²+9z−1),
 4p(z−1)(19z⁴−z³−7z²+3z+2).
All are strictly positive when p>1 by expansion at z=1. Coefficients at degrees 4,5,6 have signs of
 R4=85z⁵−112z⁴−16z³+30z²−z−2,
 R5=31z³−50z²−3z+6,
 R6=29z³−54z²−z+2,
respectively. Their signs can change only in the positive-to-negative direction as degree increases: R4−2z²R5 has strictly positive coefficients after z=1+y, and R5−R6=2z³+4z²−2z+4>0 for z≥1. The degrees 7,8 are 8p⁵(z−2), p⁴(z−2). Hence for 1<p<sqrt(2) F_p(p+x) starts positive, has one coefficient sign variation and ends negative, so it has exactly one positive zero by Descartes and continuity. At p=1 the coincident-gap exact family applies. At p≥sqrt(2), the numerator of −4p²q³ U_1 is z(z−2)q⁶+q⁴+z²q²+1−2z, strictly positive for q≥p; neither weighting can make U_1+αU_3 nonnegative.

Exact rational brackets and a comparison to the plain triangle:
 p=9/8: 2<q_*<5/2; at q=5/2 the unweighted test U_1+U_3<0.
 p=5/4: 3<q_*<4; at q=4 the unweighted test fails.
 p=4/3: 5<q_*<6; at q=6 the unweighted test fails.
All are finite, open strict examples at the listed upper q's. As p→sqrt(2)^−, write ε=2−p² and q=κ/sqrt(ε). Then ε³F_p(q)→−4κ⁸+32κ⁶; uniqueness and bracketing imply q_*(p)~sqrt(8/ε). The enhanced linked triangle therefore has a precise, nonvacuous widening even near the frontier. No assertion of necessity for actual physical amplitudes outside this certified sector, no quadrature, and no whole-period endpoint change.
