# Single-valued arithmetic of the one-fixed-edge pure star sum

Let \(N=2q-1\ge3\), \(n=N-1\), and \(\mathscr G_{q,N}\) be the exact positive integer-weighted sum of strict graphs having one fixed unit edge and \(N\) simplex-degree-lift leaves. The [positive degree-lift normalization](period_positive_degree_lift_bare_master_realizations.md) and the radial Stokes identity below give
\[
 \mathscr G_{q,N}=\frac{(-1)^{q-1}N}{(2q-2)!}A_n[Y],
 \qquad A_n[Y]=\int_{\mathbb C} F^nY \frac{d^2z}{\pi z\bar z}.
\]
The complete \(A_n[Y]\) has a canonical motivic single-valued lift in weight \(2N\). In particular it is an ordinary MZV sum of products of strictly lower positive weights. This is stronger than pure ordinary membership but does not say that all factors are individual single zetas.


## Exact radial reduction for the one-edge graph sum

Put \(s=z-\bar z\), \(X=\log |z|^2\), and \(B=|1-z|^2\); write \(F=4iD_{\rm BW}\). In the weighted degree-lift sum the \(N\) stars supply \((F/s)^N\). Angular projection supplies \((-1)^{q-1}s^{2q-2}/(2q-2)!\) in the normalized plane measure, and the fixed unit edge has distance one. Thus the complete graph sum is \((-1)^{q-1}J_N/(2q-2)!\), where \(J_N=\int_{\mathbb C}F^N/s\,d^2z/\pi\).

For \(E=z\partial_z+\bar z\partial_{\bar z}\), differentiating the defining dilogarithm gives \(EF=-sX/B\). Hence the sum of divergences of \(zF^N/s\) and \(\bar z F^N/s\) is \(F^N/s-NF^{N-1}X/B\). It integrates to zero. Indeed, near zero or one \(F=O(|\operatorname{Im}z|(1+|\log r|))\), where \(r\) is distance to that puncture; by inversion it is \(O(|\operatorname{Im}z|(1+\log|z|)/|z|^2)\) at infinity. On the real axis away from the punctures the quotient extends smoothly. These bounds make the small and large circle fluxes vanish for odd \(N\ge3\). Reflection \(z\mapsto1-z\) exchanges the two logarithmic insertions and leaves \(F^{N-1}\) fixed. Therefore \(J_N=NA_{N-1}[Y]\). At \(q=3\), the [complete census](period_q3_five_star_census.md) independently gives \(1890\zeta(3)\zeta(7)-2100\zeta(5)^2\).

## Normalized holomorphic primitive and its value at infinity

Use positive hyperlog forms \(dz/z,dz/(1-z)\) and Brown's single-valued HPL generating series \(L(z)=\sum_w L_w(z)e_w\), with the left KZ system and empty word 1. The stated conventions give \(F=L_{01}-L_{10}\) and \(Y=-L_1\): the length-two expression expands into the dilogarithm difference and \((\log z+\log\bar z)\big(\log(1-z)-\log(1-\bar z)\big)\). Shuffle \(F^nY=\sum_w c_w L_w\), and put \(H=\sum_w c_w L_{0w}\). Then \(\partial_z H=F^nY/z\) exactly, since the left KZ equation prepends 0.

Integrate \(\partial_z(H/\bar z)\) against \(d^2z/\pi\). In the punctured-plane Stokes orientation,
\[
 \int \partial_z(H/\bar z)\,d^2z/\pi
 =-\frac{1}{2\pi i}\oint H\,d\bar z/\bar z .
\]
The circle near 1 contributes zero (polylog growth and no simple pole there); the constant term on the circle near 0 is zero by tangential normalization. On the outer circle, \(-d\bar z/(2\pi i\bar z)\) is positive normalized angular measure. Every power of \(\log R\) must cancel in the finite limit because \(F^nY/(z\bar z)\) is absolutely integrable, and all positive inverse-radius terms vanish. Consequently the scalar is precisely \(\operatorname{reg}_{z=\infty}H\).

## Inversion is controlled by the single-valued associator at 1

Let the algebra homomorphism \(\phi\) of noncommutative letters be \(\phi(e_0)=-e_0+e_1,\ \phi(e_1)=e_1\). This follows directly by pulling back the positive forms under \(z=1/w\):
\(dz/z=-dw/w\) and \(dz/(1-z)=dw/w+dw/(1-w)\). Then
\[
 C(w)=\phi(L(w))^{-1}L(1/w)
\]
has vanishing \(\partial_w\), because the two factors have the same left KZ differential. Its coefficients are single-valued antiholomorphic away from \(0,1,\infty\), with at most powers of logarithms at all three points. The growth excludes all negative Laurent powers, so the coefficients extend to the sphere and are constant. Taking the constant term at \(w=1\) gives
\(C=\phi(S)^{-1}S\), \(S=\operatorname{reg}_{z=1} L(z)\).
Indeed the log variables at \(w=1\) and \(1/w=1\) differ by \(-\log|w|^2\), which vanishes to positive order, and positive-power log series have multiplicative constant terms. Taking the constant term at \(w=0\) now gives \(\operatorname{reg}_{z=\infty}L(z)=\phi(S)^{-1}S\). This reduces the complete scalar to a rational homogeneous polynomial in regularized single-valued MZVs at 1, without a general GSVH theorem.

## Even-weight consequence

Brown's formula for the motivic single-valued map in the odd \(f\)-alphabet is \(w\mapsto\sum_{uv=w}u\shuffle\widetilde v\), where tilde denotes reversal; \(\zeta^{\mathfrak m}(2)\) is mapped to zero. Modulo all lower-positive-weight products, only \(w+\widetilde w\) remains. The shuffle antipode is \(w\mapsto(-1)^{\ell(w)}\widetilde w\), and acts as negative identity on indecomposables, so this vanishes for an even number of letters. All \(f\)-letters have odd weight, hence even total weight implies even length. Products from the polynomial \(\phi(S)^{-1}S\) do not change this conclusion. Its numerical image is a sum of lower-weight ordinary products. This does not require numerical Hoffman independence.

Reference: Francis Brown, [Single-valued periods and multiple zeta values](https://www.ihes.fr/~brown/SVZ5.pdf), single-valued map and its \(f\)-alphabet realization. The all-even-weight decomposability concerns this fixed-letter pure family, not the diagonal B moments, for which a higher-weight primitive can occur.
