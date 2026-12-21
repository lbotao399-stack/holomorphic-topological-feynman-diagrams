# Reduced mixed coarea sign flip and quantitative active monotonicity

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

Use the anisotropic K4 Gaussian coarea conventions and original heat normalizations in [K4_ANISOTROPIC_GAUSSIAN_COAREA_EXACT_ENDPOINT.md](K4_ANISOTROPIC_GAUSSIAN_COAREA_EXACT_ENDPOINT.md). This note concerns (i) a stronger obstruction on the exact four-dimensional deleted-network reduction, and (ii) a quantitative improvement on the active-coarea lower bound. Neither decides the integrated named physical mixed sum.

## Mixed sign survives exact integration of the reflected edge

Take the native one-reflection mixed response with source (-1,0,1,0), slice x2=0, only coordinate x0 marked. This is the mixed term in the named active-neighbor anisotropy after the permutation described in [K4_GAUSSIAN_COAREA_NAMED_PARITY_REDUCTION.md](K4_GAUSSIAN_COAREA_NAMED_PARITY_REDUCTION.md). At fixed deleted conductances (b,c,d,e,f), let
\[
 I(b,c,d,e,f)=\int_0^\infty
 \frac{u_n P_0}{\tau_o^4D^2\sqrt{A_{00}}}a^{1/2}da.
\]
The positive external factor ∏_{g≠a} g^(3/2) and common orientation prefactor are omitted, and do not change a sign comparison. This quantity has both signs at genuinely finite positive deleted conductances, even though the reflected conductance a has already been integrated over its full range.

At (b,c,d,e,f)=(1,1,1,1,1) the exact P_0 polynomial in a is 200a+340a²+192a³+36a⁴. Thus I>0 without any estimate. For the negative construction first use b=d=0, c=e=1 and f>0, as a limit only. All required deleted matrices remain positive definite since the remaining path and terminal links are connected. Direct determinant reduction gives
\[
 \tau_o=f(2a+1),\qquad D=(2f+4)a+f,\qquad A_{00}=a(f+2)+f+1,\qquad u_n=f,
\]
\[
 P_0=a[(2f-4)a+f]\,[a(f+2)+f+1]^2.
\]
Hence the rescaled density f³ times that of I is
\[
 a^{3/2}\frac{[f-(4-2f)a][a(f+2)+f+1]^{3/2}}
 {(2a+1)^4[(2f+4)a+f]^2}.
\]
For 0<f≤1/2 it is bounded in absolute value by a constant times a^(1/2)/(1+2a)^(5/2): bound the signed linear factor by f+4a, the second denominator below by (f+4a)^2, and the cofactor by (3/2)(1+2a). Dominated convergence as f↓0 yields the limiting integral
\[
 -\frac14\int_0^\infty\frac{a^{1/2}}{(1+2a)^{5/2}}\,da = -\frac1{12\sqrt2}.
\]

There is a strict rational finite-f sign already at f=1/100 on the deletion boundary. The positive range lies in a≤f/3; there the cofactor power is <3, the signed linear factor is at most f, and the D denominator is at least f². With sqrt(a)≤1/10 the positive mass is ≤(3/(10f))∫_0^(f/3)a da=f/60=1/6000. On [1,2] the negative linear factor has magnitude >3, cofactor power >5, and denominator ≤625·81, so its negative mass is greater than 1/3375. All other parts not in the positive range are nonpositive. For this fixed positive f, continuity of I as b,d→0 follows from the finite a-polynomial formula: τ_o,D and A_00 have uniformly bounded positive intercepts and positive slopes near b=d=0, while u_nP_0 has a-degree ≤4 and bounded coefficients. The integrable a envelope follows directly from these affine powers. Thus an open set of finite positive b,d near zero still gives I<0. Projective rescaling preserves signs, so either example can be moved to any positive gauge f=1. No claim is made that the two opposite signs have determined relative integrated weight in the remaining four variables.

## Exact passive-coordinate monotonicity of the active E block

For the native active reflected-01 term with slice x0=0, write the sign-corrected resolvent contraction as G=N/D^(3/2), with matrix H+z diag(h1,h2,h3), where h_i are squared inverse widths on the other coordinates. For either passive i=2,3 the polynomial numerator 3N ∂_i D−2(∂_i N)D has exactly 1252 positive monomials, by exact sparse determinant expansion. This gives ∂_i G<0 when z>0 and all conductances are positive, including when h_i is increased from zero (nonzero surviving polynomial terms). Thus increasing either passive h_i strictly increases the absolute signed coarea holding h1 and the other passive variable fixed, by the Laplace norm representation. The derivative criterion in the *active* h1 direction does not have coefficientwise positivity and is not asserted globally here. In particular equal widths b=(1,1,1) have |T_E|>|T_E(1,0,0)|=5/96, a considerable strengthening of the compact-box lower bound. These signed-channel inequalities do not pass automatically through the mixed physical sum.

The exact checker constructs the active resolvent determinants and both reduced mixed specializations symbolically, then checks the rational separation and beta value. Negative boundary b=d=0 is used solely for continuity of a compactly parameterized integrated scalar; the assertion of opposite signs is for actual finite positive conductance rays.


The exact polynomial and normalization checker was independently replayed.
