# Exact scalar erfcx series for directed finite-width shape transport

This is an independent exact evaluation route for each finite set of covariance-weighted native Wick transforms. It avoids the X–BetaPrime rectangle quadrature from the previous finite equality/ratio packets and leaves the physical probability law unchanged. It is not a new amplitude sign result.

For an auxiliary polynomial \(p(X)=\sum_{k=0}^d q_k X^k\) from MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md, define exact rational moments
\[
M_n=\int_0^1 p(X) X^{n/2}dX=\sum_{k=0}^d\frac{2q_k}{n+2k+2}.
\]
Let \(e_0=1,\ e_1=-2/\sqrt\pi,\ e_n=2e_{n-2}/n\) for integers \(n\ge2\). For real \(B\ge0\), the true weighted Wick transform is the entire scalar series in \(x=\sqrt B\)
\[
\int_0^1 p(X) E_{Z_1}e^{-BXZ_1}dX
   =\sum_{n=0}^\infty (n+1)e_nM_n x^n,\qquad
 Z_1\sim{\rm BetaPrime}(3/2,1/2).
\]
Indeed \(E(x)=e^{x^2}\operatorname{erfc}x\) solves \(E'=2xE-2/\sqrt\pi\) and \(E(0)=1\), giving the stated entire series. The exact Laplace kernel is \((1+2x^2)E(x)-2x/\sqrt\pi\), whose n-th coefficient is \((n+1)e_n\), also for n=0,1. Absolute locally uniform convergence permits the polynomial moment integration term by term.

When \(p\ge0\), as certified by exact Bernstein coefficients for each of the finite-degree covariance polynomials in the previous packets, the left side is nonincreasing in \(B\). Thus on a compact B-panel one evaluates only its two endpoints by the convergent scalar series; the interval proof never evaluates large alternating Taylor terms over a variable x-box. For a signed polynomial the same scalar series is exact, but monotonicity is not asserted. In either case \(|M_n|\le\|p\|_{L^1}\). After taking n terms, a directed natural remainder simply sums the first omitted even and odd terms, multiplied by this norm, with geometric ratio controlled from
\[
\frac{(j+3)|e_{j+2}|\,x^{j+2}}{(j+1)|e_j|\,x^j}
 =\frac{2(j+3)x^2}{(j+2)(j+1)} .
\]
On \(x^2\le6,\ j\ge104\), this ratio is \(<1/4\). An arbitrarily accurate rational enclosure of \(\pi\) can be obtained from the alternating Machin expansion \(16\arctan(1/5)-4\arctan(1/239)\), preventing loss of precision from the alternating erfcx terms.

## A directly coupled pin-deficit enclosure

Let \(\ell(B)=1-E[\Phi(B/z)]\) under the actual mixed marginal, and \(k=4E\sqrt X/\sqrt\pi\). Then \(\ell(B)-k\sqrt B\le0\) and this deficit is nonincreasing in \(B\). Indeed the exact positive BetaPrime transform gives \(\ell(B)=E(1-e^{-BX Z_1})\). Its independent \(Z_1\)-density satisfies
\((2/\pi)q^{1/2}/(1+q)^2\le(2/\pi)q^{-3/2}\). Differentiate at \(B>0\) and integrate the latter pure power explicitly:
\[
 \ell'(B)\le (2/\sqrt\pi)E\sqrt X\,B^{-1/2}=(k\sqrt B)'.
\]
The deficit vanishes at zero by continuity. This proves a tight endpoint enclosure of the deficit without subtracting two unrelated interval boxes.

For the finite-ratio separated transfer let \(B=wb,\ t=L+b/w,\ \alpha=(w-1)^2\), \(S=e^{-\alpha t}\mathcal B_w(b)\), and \(S_0=e^{-t}k\sqrt{wb}\) for the cusp subtraction. Then
\[
S-S_0=e^{-\alpha t}\big[\mathcal B_w(b)-k\sqrt{wb}
 +k\sqrt{wb}(1-e^{-(1-\alpha)t})\big].
\]
For the first deficit on the right, keep the actual old j=0 loss as the monotone deficit just proved, and add the already covariance-weighted positive orders in the cosh sum:
\[
\mathcal B_w(b)-k\sqrt{wb}
=e^{-2b}(\ell(wb)-k\sqrt{wb})+
 k\sqrt{wb}(e^{-2b}-1)+e^{-2b}\sum_{j\ge1}
 \frac{(2b)^{2j}}{(2j)!}\big[\mu_{E,j}-E_P(c^{2j}\Phi(wb/z))\big].
\]
This shows how to preserve the leading exact pin cancellation in a directed calculation instead of independently rounding the two \(O(\sqrt b)\) terms. The statement itself has no assumption about the sign of the remaining amplitude.
