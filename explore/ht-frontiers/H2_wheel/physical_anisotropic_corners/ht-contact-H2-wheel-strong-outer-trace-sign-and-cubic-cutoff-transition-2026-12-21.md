# Strong outer trace: opposite signs and a cubic cutoff transition

Use the actual physical wheel Q/8 source, stripped of its fixed exterior phase, and the x-wall convention \(u=(ax,by,z)\). On the fixed outer ray \(b=1\), as \(a\to\infty\), the naive wall face and the omitted atom have different growth orders:
\[
 I_\mathrm{face}(a,1)=a^{5/2}(A+O(a^{-1})),\qquad
 I_\mathrm{layer}(a,1)=-a^{7/2}\left({34816\sqrt2\,\pi\over1157625}+O(a^{-1})\right),
\]
where
\[
 A=\frac{1024\pi}{5462832375}(5598751-3950032\sqrt2).
\]
Exact directed bounds give \(7397/10^6<A<7398/10^6\). In particular the two post-reduction trace limits have robust opposite signs for every sufficiently large \(a\), not just the separately certified value \(a=100\).

## Source expansion and exact face primitive

For each compact physical row, let \(v_1\) denote its first complementary monomial exponent, \(p_V\) its remaining nonnegative V power, and \(k,l\) its angular labels. The exact angle weight at \(b=1\) is \(a^k(c_{kl}+O(a^{-1}))/16\). The replay obtains all positive rational \(c_{kl}\) by expanding the two angular numerator polynomials against \(\Phi(2a+1)=\sum_{n\ge0}(-1)^n/[(2n+1)(2a+1)^n]\); every angular power above \(k+4\) cancels before dividing by \(\sqrt{2a+1}\,[2(a+1)]^{7/2}\). The common leading denominator of the face is \(a^{11/2}(2-y-z)^{11/2}\). Only rows with \(v_1+p_V+k=8\) survive in the leading face; every row's \(v_2+v_3+p_V\ge5\) controls the opposite corner. The relative perturbation of \(V/a=2-y-z+(1-y)(1-z)/a\) is bounded uniformly by \(C/a\), so the exact row-wise leading limit and error can pass through the integral. The four layer polynomials similarly have largest \(v_1+k=9\); the degree-nine part gets support from the three exponent triples \((2,3,4),(2,4,3),(3,2,4)\) with exact angular-combined numerator coefficients \(-4980736/11025,-262144/2205,-1048576/1575\), respectively, before the common factor \(1/16\) and \(T^{-11/2}\). Their ordinary beta moments give the displayed layer limit.

To compute the face constant exactly, let \(y=r^2,z=s^2\), symmetrize under exchanging \(r,s\), and divide the resulting leading polynomial by \((2-r^2-s^2)^3\), an exact factor. In the ordered half \(r\ge s\), use the slope \(t=s/r\in[0,1]\) and radial variable \(q=r^2+s^2\in[0,1+t^2]\). The two ordered halves give the factor \(dq\,dt/(1+t^2)\). The remaining radial denominator is \((2-q)^{5/2}\), and the integrand has a polynomial numerator in \(q\); its elementary endpoint primitive is found by integrating each power of \(2-q\). For the top endpoint use \(t=2h/(1+h^2)\) with \(0\le h\le1\), making the one-dimensional integral rational. The bottom endpoint is rational in \(t\) already, times \(\sqrt2\). The replay explicitly differentiates both rational-plus-arctangent primitives back to the two endpoint integrands. At the upper endpoint \(h=1\), the rational contribution vanishes. The two positive arctangent arguments are reciprocal and their angles sum to \(\pi/2\); the separate \(\arctan h\) term has angle \(\pi/4\). The signs and displayed bounds follow by integer-square-root bounds and alternating Machin series for \(\pi\); no floating comparison is used. The upper endpoint is one, because the slope descends from \(t=\sin\psi\) with top \(\psi=\pi/2\).

## Cubic transition scale in the smooth diagonal two-cutoff ratio

Keep the normalized probe \(\rho(X)\) and monotone smooth exclusion \(\chi\) of the two-cutoff packet. At each fixed large \(a\) with \(b=1\) there is one strictly simple limiting ratio zero \(\tau_*(a)\). Define \(D_\rho=\int_0^1\sqrt X\,\rho(X)\,dX\), \(D_\chi=\int_0^\infty t^{-3/2}\chi(t)\,dt\). Both are finite and strictly positive for the specified profiles. With \(d>0\) specified below,
\[
 \lim_{a\to\infty}\frac{\tau_*(a)}{a^3}
 = \left[\frac{d\sqrt2\,D_\rho D_\chi}{A}\right]^2 .
\]
For proof take \(\tau=\lambda a^3\) with fixed \(\lambda>0\), so the cutoff size in scaled coordinates at probe position \(X\) is \(R=\lambda a^2/X\). In the wedge \(0<Y\le Z\), put \(Z=Rt\). For a critical factor with \(k=4\), the tail is asymptotic to \(R^{-1/2}D_\chi B(j+1,9/2-j)\). The dilation gives \(Y^j(1+Y)^{-11/2}t^{-3/2}\chi(t)\) after multiplication by \(R^{1/2}\); domination follows from \(W\ge Z(1+Y)\) and the cutoff support forces \(t>1/2\) on this wedge. For \(k<4\) the same bound carries the extra vanishing factor \(R^{k-4}\). The exchanged wedge gives the analogous nonzero contribution only for \(j=4\). This proves the tail limit uniformly under the compactly supported smooth \(X\) probe. The exact \(d\) is the positive sum of the three corresponding beta weights times their negated leading source coefficients, divided by 1024 (the overall \(1/(16\,2^{11/2})\) equals \(\sqrt2/1024\)). It follows that \(\mathcal R_a(\lambda a^3)/a^{5/2}\to A-d\sqrt2\,D_\rho D_\chi/\sqrt\lambda\). Evaluating on either side of its unique zero and using strict monotonicity at finite \(a\) traps \(\tau_*(a)/a^3\) and proves the limit. All order-of-limits and profiles here are post-reduction; this is not a statement about pre-ear heat regulators or about the complete unweighted wheel period.

The exact tail coefficient is d = 311296/3472875. The standalone companion replay builds the graph source and verifies the two primitive derivatives, the directed face sign, the layer coefficient, and this tail coefficient from the three source rows.

The corrected b=1 face, atom and tail constants are checked by specializing the [independently replayed generic surviving-rate formulas](ht-contact-H2-wheel-generic-strong-face-exact-positive-polynomial-2026-12-21.md). No joint endpoint claim is made.
