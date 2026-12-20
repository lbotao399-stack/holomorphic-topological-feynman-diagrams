# Exact high-z-frequency non-atomic coefficient and crossing displacement

This concerns the opposite-block mixed D/N graph of the [mixed three-wave](NONPARALLEL_RANK4_EXACT_MIXED_THREE_WAVE.md) and [root uniqueness](NONPARALLEL_RANK4_MIXED_BLOCK_UNIQUE_CROSSING.md) calculations, not the e-only graph. Keep the two bounded continuous real profiles F,G fixed with compatible parities and \(|F|,|G|\le1\). Vary the independent even z wave \(\cos(kz)\). Write \(R=A|k|\ge0\), \(H_0=F(A)G(A)\); rescale all position coordinates to A=1 in the formulas below, so the profiles in the rescaled integrals are \(F(Au),G(Au)\). The exact full period obeys
\[
\boxed{\quad
K(R)=-\frac{4\pi^2}{9}H_0\cos R+\mathsf C(F,G)\frac{\sin R}{R}+o(R^{-1}),\qquad R\to+\infty .
\quad}
\]
This is a leading coefficient of the actual fully non-atomic term, not merely a growth bound. In particular whenever \(H_0\ne0\) the unique sufficiently high roots satisfy
\[
R_n=R_{n,0}-\frac{9\mathsf C(F,G)}{4\pi^2 H_0R_{n,0}}+o(R_{n,0}^{-1}),\qquad R_{n,0}=(n+\tfrac12)\pi.
\]
If \(\mathsf C\) is zero, the formula is a cancellation at leading order and makes no claim about the next coefficient.

## Explicit scalar and endpoint proof

In the half-square coordinates of the preceding contrast theorem put \(d_\tau=\sqrt{D_\tau}\), \(\xi_+=\xi,\ \xi_-=\eta\), \(L_B=\xi+B\eta\), and \(w_C(+)=1,w_C(-)=C\). Then
\[
\mathsf C(F,G)=\frac{5C\pi^2}{48}
\int_{\xi+\eta>0}F(u)G(u)L_B^2
\sum_{\tau=\pm}w_C(\tau)\frac{1-\xi_\tau^2}{d_\tau}\,d\xi\,d\eta.
\]
The coordinate u here is the merged e-singleton coordinate, not an independent w. All scalar weights are integrable by the previously checked inverse-distance half-square moment. The total coefficient is orientation-sensitive through C; changing the outer image label without its original normal coefficient would give the wrong sign.

For fixed half-square point away from measure-zero boundaries, put \(r=Rd_\tau\), \(a_s=\sqrt{s(1-s)}\), \(\ell=s-1/2\), \(W_s=\ell^2+1/6\), and \(m_\tau=1-s(1-\tau u)\). The two endpoints of s contribute separately:
\[
r^2\int_0^1 W_s e^{-r a_s}\sin(Rm_\tau)\,ds
=\frac56\big[\sin R+\sin(R\tau u)\big]+o(1).
\]
The errors are in absolute value (not relative to a sine zero). On \(s\le1/2\), set \(v=r\sqrt{s}\); then \(r^2ds=2v\,dv\) and the damping tends to \(e^{-v}\) with majorant \(e^{-v/\sqrt2}\). The phase difference from the endpoint is bounded for fixed rescaled \(v,u,d_\tau\) by \(R|1-\tau u|v^2/r^2\to0\). The weight tends to \(W_0=5/12\); hence the factor \(2W_0=5/6\). The other endpoint follows by \(s\mapsto1-s\) with phase \(R\tau u\). The majorant holds independently of the endpoint sine value and therefore works without taking any subsequence in R.

In the exact e formula the ordinary fold is o(\(R^{-1}\)) after the half-square integration. Indeed its fixed-point split integral is O(\(r^{-2}\)), and the R-multiplied integrand is dominated by the ordinary inverse-distance moment via \(\int|\ell|e^{-r a_s}ds\le1/r\). For the split fold use the exact \(hJ_C=\tfrac12\sum w_C(\tau)(1-\xi_\tau^2)r e^{-r a_s}\sin(Rm_\tau)\). Multiply by R and apply the endpoint result with residual factor \(1/d_\tau\). Its uniform domination follows from \(r^2\int_0^1 W_se^{-r a_s}ds\le10/3\) and the integrable \((1-\xi_\tau^2)/d_\tau\) weights. Thus the remaining s=1 sine has an absolutely integrable u density: apply the half-square change of coordinates back to (u,h) and Tonelli to the absolute bound. Its contribution tends to zero by Riemann–Lebesgue. The s=0 endpoint gives the displayed coefficient from the original factor \(C\pi^2/4\) multiplying \(hJ_C W_s\) and the new factor \(5/12\). There are no other non-atomic groups in this assignment; the z return term is O(\(R^{-2}\)) by the elementary bound for U. This proves the box without interchanging an unbounded asymptotic with an unbounded conditional integral.

For fixed nonzero \(H_0\), the preceding derivative and error inequalities give uniqueness and simplicity in every sufficiently high bridge \([n\pi+\pi/3,n\pi+2\pi/3]\), since the non-atomic derivative has the following sharper high-frequency bound. In the first split-derivative term, use \(\int W_s r e^{-a_s r}\,ds\le10/(3r)\), rather than a pointwise supremum in \(r\). The inverse-distance moment then bounds this term by \((1+1/R)(5/12)(1/3+5\pi/16)\pi^2/R\). The second split-derivative term and the ordinary derivative already have \(O(1/R)\) bounds. The full non-atomic derivative therefore tends to zero. In each such bridge the root satisfies \(R_n-R_{n,0}=O(R_{n,0}^{-1})\) by the absolute error bound and the slope of cosine near the midpoint. Substituting into the boxed asymptotic gives the stated displacement. This argument only needs \(H_0\ne0\) at high frequency, not the earlier uniform low-index product condition.

## Proven nonzero signs and concrete pure wave benchmark

For B=N,C=D the coefficient has an elementary signed radial interpretation
\[
\mathsf C=-\frac{5\pi^2}{48}\int_{\mathbb R}F(u)G(u)\,S(u)\,du,\quad
S(u)=\int_0^\infty
\frac{h^2 L_B(u,h)^2}{(D_+D_-)^{3/2}}
[ D_+^{-3/2}-D_-^{-3/2}]\,dh .
\]
The kernel is odd and strictly positive on \(u>0\). Thus F odd and positive for u>0 and G even nonnegative give \(\mathsf C<0\), provided the profiles do not vanish on each other's support. If \(H_0>0\), the high roots move to the **right** of half-integer pi. For B=D,C=N the same formula instead has a positive prefactor and a sum of the two inverse powers, a positive even kernel. Two odd profiles of the same sign on each half-line give \(\mathsf C>0\) and, if \(H_0>0\), a left shift. These are exact profile signs, not derived from the first two finite crossings numerically.

For a **pure-wave** right shift in B=N,C=D, take \(F(u)=\sin(Pu),\,G(u)=\cos(Qu)\) with dimensionless \(P=1/10000,\ Q=1/20000\). Then \(H_0>0\). A simple explicit integral comparison certifies \(\mathsf C<0\) even though these waves oscillate on the full line. On \(1/2\le u\le 3/4,\,1\le h\le2\), \(D_\pm\le6\), \(L_B^2\ge3/8\), \(h^2\ge1\), and \(D_+^{-3/2}-D_-^{-3/2}\ge3/6^{5/2}\) by the mean value bound over a difference \(4u\ge2\). Thus
\[
\int_{1/2}^{3/4}uS(u)du\ge\frac18\frac38\frac3{6^{11/2}}>10^{-6}.
\]
For \(u\ge2\), the plus fold has \(|L_B|\le2h/( (u-1)^2+h)^{3/2}\) and the difference of inverse powers is at most \(6u/((u-1)^2+h)^{5/2}\). It follows that
\[
S(u)\le24u\int_0^\infty\frac{h^4\,dh}{((u-1)^2+h)^{17/2}}\le3072\,u^{-6}.
\]
The last Beta integral is at most one after scaling. For \(M=1000\) the discarded first-moment tail is at most \(768/M^4<10^{-9}\). On the entire interval \(0\le u\le M\), \(\sin(Pu)\cos(Qu)\ge Pu/4\); the absolute tail beyond M costs at most \(P\int_M^\infty uS(u)du\). Therefore the full signed pairing is strictly positive, and the coefficient \(\mathsf C<0\). For this explicit pair of low, unequal nonzero source waves, all sufficiently high z crossings shift right at the definite order \(1/R\).

For the earlier named P=pi/2, Q=4pi branch, the coefficient formula is equally exact (and the higher roots are unique), but its sign has only been evaluated numerically here: three Sobol estimates of the half-square scalar are about \(-0.1157,-0.1172,-0.1162\). The explicit benchmark above proves a pure-wave sign without requiring an interval certificate for this illustrative oscillatory pairing. No physical counterterm interpretation is asserted.


[Exact prefactor and sign replay](check_mixed_block_high_frequency_shift.py) · [Independent numeric coefficient diagnostic](check_mixed_block_high_frequency_shift_numerics.py).

