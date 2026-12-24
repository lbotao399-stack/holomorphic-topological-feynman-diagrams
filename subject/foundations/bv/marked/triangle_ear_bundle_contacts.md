# Exact bare mixed contact for a triangle with arbitrary edge-ear bundles

Start with a base triangle on \(0,x,y\). On its edges \((0,x),(0,y),(y,x)\), independently attach \(a,p,q\) new degree-two sites, each adjacent to both endpoints of the edge it decorates. There are no additional edges. This is Laman, of loop number \(L=1+M\) with \(M=a+p+q\), in \(H=T=1\). Use the anti-\(d'\)-then-holomorphic-volume contact convention. Every normalized bare signed local coefficient (dividing out \(i^{L+1}\pi^{2L+3/2}\)) is rational. If \(a,p,q\) are **all odd**, the contact vanishes identically, even when the bundles are all different and the loop number is even. This goes beyond the single 3-sun zero and is not just its automorphism calculation. The result is only for the stated scalar family.

## Reduction of the full local polynomial to base-linear tests

Tight-graph locality and scaling give all-holomorphic jets of degree \(L=M+1\). Select any base edge as heat mark and send other propagators to time zero first by the selected-edge reduction. An ear on edge from \(b\) to \(b+d\), with relative site \(v\), supplies the alternating factor
\[
B(d;v)=R_0(|v|)R_0(|d-v|)(u_v\bar z_d-u_d\bar z_v).
\]
Use a compact radial bump centered at \(v=d/2\) for its test; this is an allowed local test prescription, equal to 1 near total coincidence. The branch constant moment is exactly zero by \(v\leftrightarrow d-v\), which reverses \(B\). Its first holomorphic moment without the bump is \(-4\pi u_d/|d|\), as in [the independent Gaussian calculation of the four-loop reduction](four_loop_quadratic_contact_reduction.md); the bump changes it by \(O(|d|)\) as \(d\to0\). The quadratic holomorphic moment in the **absolute** leaf coordinate \(z_b+z_v\) is \((z_b+z_{b+d})\) times the first moment, since subtracting the two reflected squares leaves exactly twice the endpoint sum times the odd centered first jet. This identity holds already with the centered cutoff; there is no need to define an independent divergent quadratic leaf moment.

Thus a degree-\(M+1\) monomial missing any ear variable vanishes. The other possibilities are all ears linear plus one base coordinate, or one repeated ear and the rest linear. Each repeated ear reduces to the linear combination of its two endpoint insertions. It suffices to evaluate the two base-linear tests \(\prod_{\rm ears}z_v\,z_x\) and \(\prod_{\rm ears}z_v\,z_y\) in absolute site coordinates with root 0. In each case mark the corresponding base edge. For the remaining core branch one has \(\int |B(x;y)|dy\le C/|x|\), \(\int |B(x;y)z_y|dy\le C\), by scaling and the alternating zero at each endpoint. All ear first moments are uniformly bounded, even with the bump. With Gaussian centering on the marked base displacement, these estimates and rescaling justify ordinary dominated convergence for the required base-linear tests, even when a repeated leaf was reduced to an endpoint sum. The bump errors carry one extra small base or branch displacement on bounded rescaled regions and vanish there; the displayed absolute bounds control the tails.

## Finite beta sum

Take order consisting of the three base factors \(P(x),P(y),P(x-y)\), then the ear pairs \(P(v)P(d-v)\) in the stated local displacement coordinates. For the base-linear \(z_x\) test mark \(x\). Its \(a\) ears give \((-4\pi u_x/|x|)^a\); the other \(p,q\) bundles leave the core integral
\[
I_{p,q}(x)=\int
\frac{(u_y\bar z_x-u_x\bar z_y)\,u_y^p u_{x-y}^q}
 {|y|^{3+p}|x-y|^{3+q}}\,dy .
\]
The remaining core is absolutely integrable at both endpoints by the alternating factor, and at infinity also after multiplying by an extra base \(z_y\) if needed for a reflected repeated-ear test.

For \(i\le p,j\le q\) with \(i+j\) odd, let \(h=(i+j+1)/2\), \(\nu=(p+q+3)/2-h\), \(A=(p-i+j+1)/2\), \(B=(q+i-j+1)/2\), \(D=M-i-j\). If \(D\) is odd its angular prefactor is zero; otherwise use \(g_D=2/[(D+1)(D+3)]\). The normalized pairing on the base-linear test is
\[
-\frac{\sqrt\pi}{2\,\Gamma((p+3)/2)\Gamma((q+3)/2)}
\sum_{\substack{0\le i\le p,\ 0\le j\le q\\i+j\ \mathrm{odd}}}
(-1)^j{p\choose i}{q\choose j}\,
(2h-1)!!\,2^{-h}\,\Gamma(\nu)\,
\frac{\Gamma(A)\Gamma(B)}{\Gamma(A+B)}\,g_D .
\]
This sign is for the stated natural base-first order; take the edge-permutation sign to compare other orders. Exchange the base roles \(x,y\) to get the second test, with the corresponding base order sign. If \(M\) is even the sum vanishes by the real-axis reflection, as it must at odd loop number.

For the derivation, use Schwinger exponents \((p+3)/2,(q+3)/2\) for the two denominator powers. Set \(B_0=s+t,\alpha=t/B_0\) and complete the square \(y=\alpha x+\xi\). Then
\(J(x,y)=u_\xi\bar z_x-u_x\bar z_\xi\).
The complex residual term is unpaired and dies. Expanding \(u_y^p u_{x-y}^q\) gives powers \(u_\xi^{i+j}\), and its real Gaussian moment against \(u_\xi\) is \((2h-1)!!/(2B_0)^h\) for \(i+j\) odd. The \(B_0\) gamma integral gives \(\Gamma(\nu)\). The two remaining auxiliary exponents are \(A-1,B-1\), both integrable. Multiplying by the marked-base test \(z_x\) and the \(a\) marked-base ear factors leaves angular moment \(E[n_u^D(1-n_u^2)]=g_D\) on the real three-dimensional heat sphere. The \((-4\pi)^M\) from the ears, heat sign, \((-2i)^{M+2}\) volume factor and \((\pi/8)^{M+1}\) from the core and ear wedges give normalized prefactor \(-1/(2\pi)\) times the Gaussian branch scalar, yielding the formula. For \((a,p,q)=(1,2,0)\) it is \(-4/45\) in this natural order, independently agreeing with the asymmetric ear sample after its sorted-edge sign conversion.

## Odd-odd exact cancellation and rationality

When both \(p,q\) are odd, fix the odd value \(i+j\). The gamma factors \(\Gamma(A)\Gamma(B)\) are proportional to Gaussian moments of \(X^{p-i+j}Y^{q+i-j}\) for independent centered equal-variance real Gaussians \(X,Y\); both exponents are even. The denominator \(\Gamma(A+B)\) and all other radial/Wick factors for a fixed \(i+j\) are common. Therefore the sum over \(i,j\) for that fixed value is proportional to the coefficient of \(t^{i+j}\) in
\[
E[(X+tY)^p(Y-tX)^q].
\]
The two linear combinations are independent centered Gaussians of identical variance, so the expectation is identically zero for odd \(p,q\). This cancels every auxiliary coefficient of \(I_{p,q}(x)\), before the angular average. If all three bundles are odd, either marked base choice has both of its other counts odd. The two base-linear tests vanish; the leaf-jet reduction proves the full contact is zero.

If \(p,q\) are both even, the beta arguments are integers, \(\nu\) is a half-integer and both external Schwinger gamma factors are half-integers; their powers of \(\sqrt\pi\) cancel the stated normalized prefactor. If \(p,q\) have mixed parity, the beta ratio again has rational value (one argument integral and one half-integral), \(\nu\) is integral, and the only exterior half-integral gamma factor cancels \(\sqrt\pi\). Combined with the exact odd-odd zero, this proves rationality for both base-linear tests and therefore every Taylor coefficient in the family. No corresponding assertion is made for nonlocal or separately marked observables, real derivative decorations, or arbitrary Laman graphs.
