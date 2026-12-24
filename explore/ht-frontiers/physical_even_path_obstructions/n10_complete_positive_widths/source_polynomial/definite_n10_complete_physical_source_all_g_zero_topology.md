# Complete physical source zero topology for all positive g on the original fully definite n10 fixture

This supplements the preceding g≥1 result by covering **every** positive fixed g. All nine original varied physical widths still range independently over (0,∞); no additional source is integrated and no amplitude is replaced by a moving-endpoint or de Rham class. Use the same pure Λ polynomial whose coefficients were reconstructed/directly integrated before taking any cube-source moment. Its separately directed coefficient intervals, not triangular inversion of integrated interval-valued data, are the exact input to the following finite proof.

## Result

There are two fixed positive charge-scale thresholds
\[
 20/231<g_{\min}<10/109,\qquad
 579<g_{\mathrm{crit}}<1373.
\]
For original strictly positive ξ (the ξ=0 boundary is **excluded**):
- \(0<g\le g_{\min}\): no positive ξ zero. The complete stripped value is strictly negative.
- \(g_{\min}<g\le g_{\mathrm{crit}}\): exactly one positive ξ zero, simple. The complete stripped value is positive before it and negative after it.
- \(g>g_{\mathrm{crit}}\): exactly two distinct positive ξ zeros, both simple; the complete stripped signs are negative, positive, negative across the three intervals.

At \(g=g_{\min}\), the only boundary zero is ξ=0 and there is no positive zero. At \(g=g_{\mathrm{crit}}\), ξ=0 is a boundary zero alongside an already existing simple positive one; again the boundary zero is not counted. At both thresholds a simple root enters through ξ=0 transversely when g increases. Neither is a collision of positive roots. The relative signs/counters are those for the same nonzero physical prefactor stripping, so zeros/nonvanishing are insensitive to that convention.

The previously proved derivative inequalities \(1/g^2<d\xi_*/dg<2/g^2\) for both branches are retained **only when g≥1 and branch exists**, not inferred in this supplement for g<1.

## Below g=1: ordered roots of the source polynomial coefficient functions

Let \(t=\xi/1000,\ u=1/(1000g)\), and \(F(t,u)=\mathbb E_v R(t+uv)=\sum_{\ell=0}^7 C_\ell(u)t^\ell\), for the exact normalized cube-slice law \(v=U_1+U_2\). Here
\[
 C_\ell(u)=\sum_{k=\ell}^7r_k\binom{k}{\ell}m_{k-\ell}u^{k-\ell},
 \qquad m_h=\frac{2^{h+2}-2}{(h+1)(h+2)} .
\]
For the low-g case \(u\ge1/1000\), every coefficient function \(C_\ell\), 0≤ℓ≤6, has exactly one sign-changing zero \(u_\ell\) in the following disjoint named rational brackets, ordered \(u_6<u_5<\cdots<u_0\):

| ℓ | lower numerator /100000 | upper numerator /100000 |
|---:|---:|---:|
|0|1090|1155|
|1|965|1031|
|2|840|900|
|3|712|761|
|4|575|620|
|5|435|465|
|6|270|292|

For each row three exact finite tests prove this assertion on the full semi-infinite u range. (i) All degree-(7−ℓ) Bernstein lower controls of \(C_\ell(u)\) on \([1/1000,a_\ell]\) are strictly positive. (ii) Every nonconstant coefficient of \(C_\ell(a_\ell+s)\) has a strictly negative upper bound; therefore the function strictly decreases for all \(u\ge a_\ell\), without any requirement to cut off large u. (iii) The value \(C_\ell(b_\ell)\) has strictly negative upper bound. Coefficients are enclosed using the pure R interval table and gains here are real signed amplitude bounds. The constant \(C_7=r_7\) is strictly negative for all u.

It follows that for \(1/1000\le u<u_0\) the list \((C_0,\ldots,C_7)\) has one positive-to-negative sign variation (zeros at individual \(u_\ell\) deleted). There is exactly one simple positive t root: equivalently let m be the index of its first strictly negative coefficient. Then \(F(t,u)/t^m\) is strictly decreasing for \(t>0\), since all earlier terms have nonnegative coefficients with negative exponents (and C0>0), and all later terms have nonpositive coefficients with positive exponents, and its endpoint limits have opposite signs. This proves both uniqueness and simplicity independently of a bare Descartes counting reference. For \(u\ge u_0\), \(C_0\le0\) and all later \(C_\ell<0\), hence no positive t root and strict sign negative. Since \(g_{\min}=1/(1000u_0)\), the stated exact g bracket follows by reciprocals. At \(u=u_0\), \(F(0,u_0)=0\), \(F_t(0,u_0)=C_1(u_0)<0\), and \(F_u(0,u_0)=C_0'(u_0)<0\), making the entry transverse as g increases.

## g≥1 case and second threshold

The earlier exact partition using R′,R″ positive on [0,.003], positive bivariate controls on \(t\in[.001,.016], u\in[0,.001]\), and strictly decreasing high region \(t\ge.016\) proves a unique high source root and at most one low. The low root first becomes positive when \(F(0,u)=0\), on the strictly increasing normalized inverse-source range \(0<u\le.001\). Its unique critical g was already bracketed (500,2000); two exact bisection endpoint evaluations with the same pure receipt give the stronger bracket: \(F(0,1/(1000\cdot579))>2.5195\times10^{-37}\) and \(F(0,1/(1000\cdot1373))<-6.9729\times10^{-38}\). At this boundary \(F_t>0,F_u>0\), so the low root enters transversely as g increases. No other positive roots are omitted, because the low, middle, high subdivisions partition all t>0 for g≥1, and the coefficient proof covers all t>0 for g≤1. The cases agree at g=1.

## Minimal rational and full pure-source replay

A standalone standard-library checker reconstructs the exact pure coefficient intervals from the eight pinned dyadic centers, their separate envelope constants and the mathematical 74×79×79×90 error theorem; then verifies every bivariate control, threshold sign/monotonicity, and critical bracket above. It consumes the small **pure** source receipt, not the g=1 shifted-source interval proof. The direct pure raw coefficient replay uses the exact original Λ-valued B lattice with \(\widetilde B_{n,k}=1260\cdot1000^k B_{n,k}\) (no averaging). The alternative exact triangular deshift only serves as a cross-check on the signed integer control data; it is **not interval inversion** or a numerical prerequisite. The resulting pure period integrator uses its own eight coefficient envelopes, including the tiny absolute r0 margin. The raw gauge/source formulas, sign normalization, and original positive Schwinger measure are unchanged.

No numerical sampling proof, no fixed-period arithmetic claim, and no general statement about other physical graphs.

## Refined critical bracket

An independent directed repeat recomputes only pure coefficients r0 and r1 at exact orders 86×91×91×102. The refined root-checking result is the strict interval **872.05 < g_crit < 873.82** (exact rational endpoints 17441/20 and 43691/50). The original wider enclosure remains independently valid. This uses coefficient integration rather than interpolation of apparent root locations. The small [refined receipt](refined_constant_linear_receipt.json) and [rational checker](source_critical_refine.py) give strict endpoint signs.