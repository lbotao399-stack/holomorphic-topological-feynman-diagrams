# Complete physical elliptic line family: pointwise strict sign on its entire range

In the physical signed Q/8 wheel fix a=1 and scan b>1/2; take the complete line segment x+z=1/2 and y=1/(2b). Its symmetrized even-in-(x−z) split numerator is strictly negative **pointwise** for every b>1/2 and every 0≤q≤1, q=(4x−1)². Hence its full conditional integral is strictly negative on the entire family, including the two ends b↓1/2 and b→∞ as limiting open directions. This is the very same conditional family with scalar minimal order six. The original split numerator need not have this pointwise sign before combining the two exactly matched points x,z exchanged; the complete unit-cube fibre and full wheel period are not decided by this line theorem.

## Exact proof by two global Bernstein rectangles

The whole physical source produces two rational polynomials W_0(b,q), W_1(b,q) with numerator W_0+Phi(1+2b)W_1 and common positive physical factor. Complements give 2^(5−m_y)(4b−2)^(5−n_y) after clearing the y dressing. The integer source polynomial has b degree at most 18 and q degree at most 14 after collecting cancellation. Set u=2/(1+2b), so 0<u<1. Clearing the powers of b=(2−u)/(2u) by multiplying by (2u)^18 gives two exact rational bivariate polynomials T_0(u,q), T_1(u,q); positive scales from angular factors are not included in them.

The exact outer angle lies between
    P_-(u)=sum_(j=0)^9 (−u/2)^j/(2j+1),
    P_+(u)=P_-(u)+(u/2)^10/21
on the whole rectangle 0≤u,q≤1, by the alternating arctan series. There is no need to assume a sign for T_1. The physical normalized numerator is pointwise between the two directed polynomial evaluations T_0+T_1 P_− and T_0+T_1 P_+. Both have the exact common factor u^4; its removal does not affect the sign in the open b direction. For these two cleared polynomials the exact tensor Bernstein degrees are (23,14) and (24,14), respectively. Every Bernstein coefficient is nonpositive on the entire unit rectangle; in each of their q=0 and q=1 columns there is a strictly negative coefficient. Since all degree-23 or degree-24 Bernstein basis weights in u are strictly positive for 0<u<1, this proves strict negativity at both q edges and throughout their interior. There is no adaptive mesh or approximate numerator evaluation.

The companion standalone reconstructs the 16,810-row physical quotient, the exact angular split and the two coefficient matrices; all directed signs and the u multiplicity are hard-asserted. The expression is valid at the exact conditional line labels only. Compare the already exact pointwise ordinary sign at the single b=2 example and its global-order-six structural proof.

[Exact complete signed reconstruction and Bernstein certificate](ht-contact-H2-wheel-physical-offbalance-line-global-pointwise-sign-2026-12-21-replay.py). See the [minimal order-six theorem](ht-contact-H2-wheel-physical-offbalance-line-exact-order-six-2026-12-21.md) for the same conditional family.
