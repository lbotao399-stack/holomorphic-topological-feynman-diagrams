# A nonzero linear small-frequency law for a mixed three-site, three-loop graph

Use the normalized rank-three parallel-junction graph: central edge N, first two long branches N/N and **sourced**, third long branch D/D and **unsourced**, \(A>0\), \((\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(0,1,1,1)\). Then the junction projection is \(i\sin(pu)\), and the two branch projections are \(\cos(q_i x_i)\). For \(v=A(|p|+|q_1|+|q_2|)\downarrow0\),
\[
\mathcal K(A;p,q_1,q_2)=i\,C\,pA+O\!\left(v^2[1+\log^3(1/v)]\right),\qquad C=\frac{2\pi^{3/2}}{9}>0.
\]
Uniformity includes all directions and frequency axes, with all three literal waves unwindowed. This is a mixed graph but both sourced branches are Neumann; it is **not** the previous example with one sourced D/D pair, and it does not give the first branch-dependent coefficient. For every fixed direction with all three components nonzero it gives the leading unwindowed three-site term.

## The regular one-site scalar and its sign

Scale to \(A=1\). Set \(f=(1-u)/\sqrt{(1-u)^2+s}\), \(g=(1+u)/\sqrt{(1+u)^2+s}\), \(B_+=f+g,\ B_-=f-g,\ C_+=-\partial_s B_-\). The one-site reduction has scalar
\[
k(u)=-\int_0^\infty B_+^2 B_-\partial_s B_-\,ds,\quad
C=\frac{\pi^{3/2}}4\int_{\mathbb R} k(u)\,du .
\]
Here \(k\) is even, is bounded, and has \(O(u^{-2})\) tails, as follows also from the identities below. For \(0<u<1\) both residuals are positive and \(B_+\) is strictly positive and decreasing in s. The endpoint product \(B_+^2B_-^2\) vanishes at both s endpoints. Integrating by parts gives
\[
k(u)=\int_0^\infty B_+\,(\partial_sB_+)\,B_-^2\,ds <0 .
\]
For \(u>0\) invert \(u\mapsto1/u\), rescale the target radial variable by \(s\mapsto s/u^2\), and take \(u\in(0,1)\) as the reference. Then \((f,g)\mapsto(-f,g)\), so \((B_+,B_-)\mapsto(-B_-,-B_+)\). Substitution in the exact scalar integral gives \(k(1/u)=-\int B_-^2B_+(\partial_sB_+)ds=-k(u)\). Near \(u=0\), \(|B_-|\le C u\) uniformly in s by the normalized heat factor mean-value estimate (both residuals lie between \(1/2\) and \(3/2\)), and \(\int B_+|\partial_s B_+| ds=2\), so \(|k(u)|\le C u^2\). On the rest of \((0,1)\), boundedness follows from the same monotone integral and \(|B_-|\le2\). Thus the tails from inversion are \(O(u^{-2})\) and
\[
\int_{\mathbb R}k(u)\,du=2\int_0^1 k(u)(1-u^{-2})\,du>0.
\]
The coefficient evaluates exactly. Put \(r=(1-u)/(1+u)\), \(y=s/(1+u)^2\) in the interior integral, so \(f=r/\sqrt{r^2+y}\), \(g=1/\sqrt{1+y}\), \(0<r<1\). Then
\[
(u^{-2}-1)|du|=\frac{8r\,dr}{(1-r^2)^2},\qquad
(f-g)^2=\frac{(1-r^2)^2 y^2}{(r^2+y)^2(1+y)^2(f+g)^2}.
\]
Also \(-\partial_y(f+g)/(f+g)=(1-f^2+fg-g^2)/(2y)\). Using the previous inversion formula gives
\[
\int k(u)du=8\int_0^1r\,dr\int_0^\infty
(1-f^2+fg-g^2)\frac{y\,dy}{(r^2+y)^2(1+y)^2}.
\]
First at fixed y use \(d(r^2)y/(r^2+y)^2=2f\,df\), then \(dy/(1+y)^2=-2g\,dg\). The domain becomes \(0<f<g<1\), giving
\[
16\int_0^1 dg\int_0^g df\;fg(1-f^2+fg-g^2)=8/9 .
\]
Thus \(C=2\pi^{3/2}/9\), with no oscillatory fit. The one-site formula uses \(i p\cos(pu)\) against k with prefactor \(\pi^{3/2}/4\). Since \(k\) is integrable with \(O(u^{-2})\) tails, \(\int |\cos(pu)-1|\,|k|\,du=O(|p|)\) by splitting at \(1/|p|\), and hence the one-site error is \(O(p^2)\).

## Uniform control of switching on both literal branch waves

The two sourced N/N branches have the centered first-edge gain even when their source is differentiated (MULTISITE_NEUMANN_BRANCH_PLANE_WAVES.md). The third unsourced D/D branch and central N do not affect this estimate. The fixed-u group integral I of either sourced branch is bounded by \(C H(u)\) on bounded intervals, \(H=1+\sum_\pm\log_+|u\pm1|^{-1}\), and by \(C(1+\log|u|)/|u|\) outside \(|u|\ge3\). In a cosine replacement \(|\cos(qx)-1|\), the changed branch mass is both \(\le2I(u)\) and \(\le C |q| H(u)\). To see the latter, on \(|x|\le3\) use the elementary cosine difference and the integrable logarithms, and outside integrate \(\min(1,q^2 x^2)/x^2\), since the centered gain and \(R\ge c|x|\) give \(C/x^2\). This estimate is independent of the other branch delays and remains after multiplying the product envelope. Accordingly
\[
\int I(u)\min(2I(u),C |q|H(u))\,du
\le C |q|\,[1+\log^2(1/|q|)]
\]
by splitting at \(|u|=1/|q|\), with value zero at \(q=0\). In the junction derivative terms telescope the two cosine replacements and retain the factor \(|p|\) from \(g'\). This bounds their change by \(C|p|\sum_i |q_i|[1+\log^2(1/|q_i|)]\).

If a branch derivative is present, the source coefficient is at most \(|q_i|\), and the undifferentiated junction parity factor is \(|\sin(pu)|\le\min(1,|p u|)\). The same two centered branch gains bound the term by \(|q_i|\int \min(1,|p u|)I(u)^2\,du\). The compact part is \(O(|p|)\). Between 3 and \(1/|p|\) integrate \(|p|(1+\log u)^2/u\), giving \(C|p|[1+\log^3(1/|p|)]\); beyond this cutoff the bound is smaller. Thus the branch derivative terms cost \(C|p|\sum_i |q_i|[1+\log^3(1/|p|)]\), exactly zero at p=0. These are estimates on the actual full removed image-folded kernel because its absolute bulk and nonzero-vector upper limit are already established; no arbitrary treatment of a conditional tail, or of the exact zero mode, is used (which in this example is zero by odd junction parity).

Combining both estimates with \(O(p^2)\) on the one-site regular mass gives the stated uniform remainder. Indeed for sufficiently small \(v\) each \(x[1+\log^j(1/x)]\) is increasing on \(0<x\le v\), \(j\le3\), and \(p,q_i\) are bounded in magnitude by v in the normalized anchor units. Restore \(A\) by the exact homogeneity in MIXED_PARALLEL_JUNCTION_ORIGIN_CONTINUITY.md.
