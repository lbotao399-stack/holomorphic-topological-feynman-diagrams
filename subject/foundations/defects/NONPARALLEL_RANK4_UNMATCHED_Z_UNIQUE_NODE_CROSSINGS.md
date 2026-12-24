# Unique finite z crossings for the full unmatched branch, without bounding a3

Use the genuine unmatched z assignment (only d3 Neumann) and compatible fixed junction profiles F even, G odd. The three-wave formula of the [generic unmatched source calculation](NONPARALLEL_RANK4_UNMATCHED_Z_GENERIC_A3_BRANCH.md) separates every z-frequency dependence exactly:
\[
K(R)=C\,\sin R-D\,I(R),\qquad
C=\mathcal A_3[F,G]-\frac{4\pi^2}{9}F(A)G(A),\quad
D=\frac{2\pi^2}{3}F(A)G(A).
\]
The c-only Bessel estimates for the a3 magnitude are **not used** below. Suppose \(D\ne0\), as for the named active waves \(P=\pi/3,Q=\pi/2\). Then the **fully removed** unmatched branch has exactly one root, and that root is simple, in **every** interval \((n\pi,(n+1)\pi)\) for \(n\ge1\). The statement holds even if the fixed unknown a3 coefficient C were very large. It is not established here for the entire first interval \((0,\pi)\). The threshold equation further supplies monotone inversion and localization when the junction frequencies are small.

## Exact Laplace form and derivative condition

The known full-frequency Si formula for the odd split scalar, by integration by parts at arbitrary R (not only a node), gives
\[
I(R)=-\frac{\sin R}{2R^2}+\frac32 R^2\int_R^\infty \frac{\sin t}{t^5}dt
=A(R)\sin R+B(R)\cos R ,
\]
\[
 A(R)=-\frac{1}{2R^2}+\frac{R^2}{16}\int_0^\infty\frac{x^5e^{-Rx}}{1+x^2}\,dx,\qquad
 B(R)=\frac{R^2}{16}\int_0^\infty\frac{x^4e^{-Rx}}{1+x^2}\,dx>0 .
\]
The second equality is just the positive Laplace representation \(t^{-5}=(1/24)\int_0^\infty x^4e^{-tx}dx\), followed by the elementary damped sine integral. Fubini is valid for \(R>0\) because the original sine/tail pairing is absolutely bounded by \(t^{-5}\) and the Laplace kernel is positive. Derivatives of A and B follow under their exponentially decaying integrals.

In each interval between nodes set \(f(R)=I(R)/\sin R=A(R)+B(R)\cot R\). Its endpoint limits are \(+\infty\) on the left and \(-\infty\) on the right, because B is strictly positive. It suffices to prove \(f'<0\) there. With
\[
J_k(R)=\int_0^\infty \frac{y^k e^{-y}}{1+y^2/R^2}\,dy,\qquad
a=A'/B=1-\frac{8}{J_4}+\frac{2J_5}{R^2J_4},\qquad
b=B'/B=(2-J_5/J_4)/R ,
\]
we have
\[
f'(R)/B =a+b\cot R-1-\cot^2R
\le a+b^2/4-1 .
\]
The expression for a uses the exact relation \(J_6=R^2(24-J_4)\) after differentiating A. This square-completion estimate makes the sign test independent of the distance to the trigonometric poles.

## Unconditional decreasing ratio for every R≥π

For \(R\ge4\), Cauchy–Schwarz gives \((J_5-2J_4)^2\le J_4(J_6-4J_5+4J_4)\); hence a sufficient condition is
\[
4J_5+(4-R^2)J_4<8R^2 .
\]
This follows from \(J_4\ge24R^2/(R^2+30)\), \(J_5=R^2(6-J_3)\le120R^2/(R^2+20)\). Indeed these are Jensen's inequality for the convex reciprocal \(y^2\mapsto (1+y^2/R^2)^{-1}\) under the Gamma laws of shapes 5 and 4. Since \(4-R^2<0\), the left side divided by \(8R^2\) is at most
\[
\frac{60}{R^2+20}+\frac{3(4-R^2)}{R^2+30},
\]
which is strictly decreasing in \(R^2\) and is already \(<0.885<1\) at \(R=4\).

On the remaining compact part a fixed-point dyadic certificate covers the larger interval [3.10,4.00], thus includes pi without needing an approximate value for pi in the quadrature. The checker check_unmatched_z_ratio_monotonicity_interval.py uses 90 equal R slabs with rational endpoints. For each slab, J4,J5 are monotone increasing with R; in y integrate to 40 with exact mesh 1/256. The rational factor \(y^kR^2/(R^2+y^2)\) is monotone increasing in y for k≥2, while \(e^{-y}\) decreases, so endpoint products give independent Darboux lower and upper integrals. The exponential grid uses outward integer recurrence from the alternating Taylor bracket for \(e^{-1/256}\); its positive tail is bounded by the exact elementary incomplete-Gamma polynomial times the computed upper \(e^{-40}\). Only the displayed decimals use floating point. If \(J_{k,\mathrm{lo}},J_{k,\mathrm{hi}}\) denote outward slab bounds, and \(R_-\) its left endpoint, the code verifies \(J_{5,\mathrm{lo}}/J_{4,\mathrm{hi}}>2\) and \(N=-8+2J_{5,\mathrm{hi}}/R_-^2<0\), and then uses
\[
a+b^2/4 \ \le\
1+N/J_{4,\mathrm{hi}}+\tfrac14[(J_{5,\mathrm{hi}}/J_{4,\mathrm{lo}}-2)/R_-]^2 <1 .
\]
The maximum certified upper bound is below 0.945. This check is of a positive nonoscillatory Gamma integral, not a numerical evaluation of a3 or of a zero in R.

Thus \(f\) is strictly decreasing on each interval in question. The equation \(f=C/D\) has exactly one solution there, and \(K'=-D\sin R\,f'\) at any solution is nonzero. This proves a full finite crossing bracket \((\pi,2\pi)\) with **uniqueness and simplicity** for the original named waves, and applies to all the later brackets as well. It does not by itself narrow that particular root to a fixed practical subinterval independent of C. It instead removes the need for an absolute bound on C to prove the crossing structure. For D=0 the formula reduces to \(K=C\sin R\) and this distinct root classification does not apply.

## New root localization when the two junction waves are small

The generic a3 tail theorem of NONPARALLEL_RANK4_UNMATCHED_Z_GENERIC_A3_BRANCH.md gives, for F=cos p, G=sin q with \(0<Q\to0,\ |P|\le C_0Q\),
\[
C/D=-\frac{116}{105}\log(1/Q)+o_{C_0}(\log(1/Q)).
\]
Here \(\mathcal A_3=-(232\pi^2/315)Q\log(1/Q)+o(Q\log)\), \(D=(2\pi^2/3)Q[1+o(1)]\), and the atomic part of C is O(Q). This turns the monotone inverse into an exact, practical-scale **asymptotic localization** for each fixed \(n\ge1\). If \(R_n\) is the unique crossing in \((n\pi,(n+1)\pi)\), then
\[
\boxed{\quad ((n+1)\pi-R_n)\log(1/Q)
\longrightarrow \frac{105}{116}\,B((n+1)\pi)
=\frac{105}{116}|I((n+1)\pi)| .\quad}
\]
In fact the ratio equation forces \(R_n\) to the upper endpoint as its right-hand side tends to \(-\infty\); there the simple pole of f has residue \(B((n+1)\pi)>0\) by the exact Laplace integral. This gives the negative displacement from the upper node without using a uniform sign guess for \(\mathcal A_3\). The same localization holds for a local root immediately below pi: on a fixed sufficiently small left neighborhood the pole's derivative is strictly negative by smoothness of A,B and positivity of B(pi), irrespective of whether f has additional extrema farther toward zero. For the uniform small-wave wedge this gives the first-order width in a three-active-wave setting, not an explicit onset threshold at the earlier fixed P,Q. The result is scoped to the normalized signed lower chain, not an assertion about renormalized physical counterterms.
