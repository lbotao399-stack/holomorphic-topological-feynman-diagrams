# Certified unique crossing and robust high-frequency bands in the opposite-block graph

Use the opposite-block mixed amplitude of the [opposite-block calculation](NONPARALLEL_RANK4_EXACT_MIXED_THREE_WAVE.md) and its finite-frequency sign contrast. With B=N,C=D, put \(P=\pi/2,Q=4\pi\), and vary the dimensionless z frequency R. The corresponding admissible choice for B=D,C=N is \(P=\pi/2,Q=5\pi/2\). In either assignment \(F(A)G(A)=1\). The full normalized boundary period has **exactly one** zero in \((2\pi,3\pi)\), and it lies strictly in
\[
\boxed{\quad 5\pi/2-9/20<R_*<5\pi/2+9/20.\quad}
\]
Throughout the central interval \([7\pi/3,8\pi/3]\), \(K'(R)>0.04\pi^2\); thus its first and only crossing in the stated interval is simple. Numerics below are diagnostic, not needed to prove existence, sign, or uniqueness. The proof also gives uniform alternating signs and unique transition roots in all high-frequency bands for phases with \(|F(A)G(A)|\ge19/20\).

## Exact derivative and absolute inverse-distance moments

Scale the real anchor to one. Write \(H_0=F(A)G(A)\) and keep bounded \(|F|,|G|\le1\) fixed while varying R. The true full period is
\[
K(R)=\pi^2H_0[-4\cos R/9+2U(R)/3]+E(R).
\]
The exact e singleton after the half-square coordinate map is governed by
\[
 E=-\frac{C\pi^2}{2}\int_{\rm half}d\xi\,d\eta\int_0^1 ds\
 F(u)G(u)(\xi+B\eta)^2\left[\ell T_C-\frac12(\ell^2+1/6)\,hJ_C\right],
\]
with \(\ell=s-1/2\) and the same ordinary and split folds as the finite sign theorem. The w profile becomes G(u) on this merged junction; H_0 belongs only to the atomic/return part. Write \(d_\tau=\sqrt{D_\tau}\), \(\xi_+=\xi,\xi_-=\eta\), \(a_s=\sqrt{s(1-s)}\), \(r_\tau=Rd_\tau\), \(m_\tau=1-s(1-\tau u)\). Then \(|m_\tau|\le1+s d_\tau\) and \(h/D_\tau=1-\xi_\tau^2\). The inverse distance can be bounded in the half-square by
\[
d_+^{-1}\le (|\xi|+|\eta|\sqrt{1-\xi^2}/\sqrt{1-\eta^2})/2
\]
and its exchanged version for minus. This follows from the exact formula \(\sqrt h=2/(\xi/\sqrt{1-\xi^2}+\eta/\sqrt{1-\eta^2})\). Consequently the two weighted moments needed here satisfy
\[
\int_{\rm half}(\xi+B\eta)^2 \sum_\tau|\xi_\tau|/d_\tau \le \frac{4}{3},\qquad
\int_{\rm half}(\xi+B\eta)^2 \sum_\tau(1-\xi_\tau^2)/d_\tau
\le \frac13+\frac{5\pi}{16}.
\]
For example the first bound after using the exchange symmetry consists of the half-square weighted integrals of \(\xi^2\) and \(|\xi\eta|\sqrt{1-\xi^2}/\sqrt{1-\eta^2}\), giving \(28/45+32/45\). The second consists of those of \((1-\xi^2)|\xi|\) and \((1-\xi^2)^{3/2}|\eta|/\sqrt{1-\eta^2}\), giving \(1/3+5\pi/16\). To check each, replace the half-square by half the full square via simultaneous negation; the remaining cross term odd in one coordinate integrates to zero and all factors separate into the displayed elementary Beta moments. Both inequalities are independent of B.

## Uniform size and derivative bounds

By endpoint comparison \(\int_0^1e^{-r a_s}ds\le8/r^2\) for r>0, as follows from symmetry and \(a_s\ge\sqrt{s/2}\) on the lower half. Hence \(\int|\ell|e^{-r a_s}ds\le\min(1/4,4/r^2)\le1/r\). Put \(W_s=\ell^2+1/6\le5/12\). With both terms of W_s retained, the absolute ordinary and split size after the half-square estimates gives
\[
\frac{|E(R)|}{\pi^2}\le \frac{D}{R},\qquad
D=\frac23+\frac5{12}\left(\frac13+\frac{5\pi}{16}\right)
\qquad(R>0).
\]
The first term uses the inverse distance weighted by \(|\xi_\tau|\), the second uses the split integrand \(r_\tau e^{-a_s r_\tau}(1-\xi_\tau^2)/2\) and \(\int W_sr e^{-r a_s}ds\le(10/3)/r\).

To differentiate, the ordinary image term has absolute derivative bounded by
\[
|\xi_\tau|\,e^{-a_s r_\tau}\big(1+(a_s+s)r_\tau/R\big).
\]
The derivative of the split image term \(hJ_C\), including the whole original split correction, has bound
\[
\tfrac12(1-\xi_\tau^2)e^{-a_s r_\tau}
\big[(1+1/R)r_\tau+(a_s+s)r_\tau^2/R\big].
\]
These follow directly by differentiating the physical dampings and phases using \(|m_\tau|\le1+s d_\tau\). Use \(re^{-a_sr}\le1/(\mathrm e a_s)\), \(\int|\ell|(a_s+s)/a_s\,ds=3/4\), and \(\int W_s/a_s=7\pi/24\). Also \(\int W_s(a_s+s)r^2e^{-a_s r}ds\le10/3\), since the positive symmetric weights average the s factor to 1/2 and \(a_s\le1/2\), followed by the endpoint bound. Thus
\[
\frac{|E'(R)|}{\pi^2}\le D_1(R):=
\frac{2/3+5/(8\mathrm e)}{R}
+\frac{8}{45}\left[(1+1/R)\frac{7\pi}{24\mathrm e}+\frac{10}{3R}\right].
\]
These majorants also justify the derivative exchange: on a compact positive R interval the same pointwise functions can use its lower endpoint in the exponential and constant multiples in successive r powers; the demonstrated half-square moments and split integrals dominate the difference quotient. For the return bubble, the split integral yields \(|U(R)|\le 2/R^2,\ |U'(R)|\le4/R^2\) (the latter uses \(2a_s+|1-2s|\le2\)). In particular the analytic remainder in the total formula is no larger than
\[
M(R)=D/R+4/(3R^2)
\]
in units of \(\pi^2\), uniformly for all the admissible input profiles of supremum norm at most one.

## Root bracket and high-frequency robustness

At H_0=1, outside \([7\pi/3,8\pi/3]\) within \([2\pi,3\pi]\) the oscillatory atomic term dominates M(R): on \([2\pi,9\pi/4]\), \(\cos R\ge\sqrt2/2>7/10\) and \(R>6\); on \([9\pi/4,7\pi/3]\), \(\cos R\ge1/2\) and \(R>27/4\); on \([8\pi/3,3\pi]\), \(-\cos R\ge1/2\) and \(R>8\). These comparisons give the respective negative, negative and positive signs. Inside the central interval, \(\sin R\ge\sqrt3/2>17/20\), R>7, and
\[
K'(R)/\pi^2\ \ge\ (4/9)\sin R-\frac{8}{3R^2}-D_1(R)>0.04
\]
using \(\pi<22/7,\mathrm e>8/3\) and rational arithmetic. The unique crossing follows by the intermediate value theorem and strict derivative sign. At \(R=5\pi/2\pm9/20\), \(|\cos R|=\sin(9/20)\ge9/20-(9/20)^3/6\), with respective positive/negative signs; using \(\pi>31/10\) gives R>73/10 and the exact bound \(M(73/10)<(4/9)[9/20-(9/20)^3/6]\). This tightens the bracket without a numerical zero search.

For arbitrary fixed compatible waves, or bounded admissible profiles at u,w, suppose \(|H_0|\ge19/20\). On \(R\ge7\), every interval \(|R-n\pi|\le\pi/3\) has the alternating sign \(-\operatorname{sgn}(H_0)(-1)^n\): its minimum atomic magnitude \((19/20)(2/9)\) is greater than \(M(7)\). In each transition interval \(R\in[n\pi+\pi/3,n\pi+2\pi/3]\) with R≥7 throughout, \(K'\) has strict sign \(\operatorname{sgn}(H_0)(-1)^n\), because
\[
(19/20)\left(17/45-8/(3\cdot7^2)\right)>D_1(7).
\]
With signs from the two adjacent windows, that gives exactly one simple root in every such high-frequency bridge (in particular for n≥2). These comparisons hold uniformly over the P,Q phases satisfying the product criterion. They do not assert root uniqueness at lower R, for small \(H_0\), or in other label classes. This is an actual finite-frequency topology consequence using the analytic derivative of the full oriented period, not a statement inferred from the return factor alone.


[Exact inequalities replay](check_mixed_block_unique_crossing.py) · [Numerical root diagnostic](check_mixed_block_unique_crossing_numerics.py).

