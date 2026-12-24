# Contiguous physical positivity on \(23/20\le w\le2\) at \(B/x=1\)

For the same two original compensated DN labels, orientation, odd marks and exact finite tanh marker, with \(\Delta=B/x=1\) and \(a=-\gamma\in[.57,.62]\), the actual uncut density obeys
\[
xF_{\rm DN}(w)>3/10^4\qquad (23/20\le w\le2).
\]
In particular this applies at the true cusp tuner, whose independent source bracket is in the published equality packet. With the separately verified ratio-two theorem this establishes strict positivity at every \(w\ge23/20\) (the numerical lower bound here only extends to 2). No sign is extrapolated into \((1,23/20)\). The result uses the full continuum finite-ratio domain on each of the seven adjacent panels below, not a grid of point samples.

The proof follows the exact finite-ratio separated transfer and uses the same finite angular normalization as the equality computation, with panel-specific \(w_\ell,w_h\). The shape side now evaluates the rigorous scalar erfcx endpoint series of MIXED_EAR_DN_ERFCX_SCALAR_DIRECTED_TRANSFER.md, not the auxiliary X–BetaPrime quadrature. For each \(b\)-panel, the inner Wick argument enters as \(wb\), and monotonicity of the exact finite list of Bernstein-positive covariance transforms gives their upper/lower by evaluating \(w_\ell b_\ell,w_h b_h\). The entire series is kept through order 127 in \(x=\sqrt{wb}\), with exact rational polynomial moments and the geometric even/odd remainder. On the actual \(wb\le16\) range the first omitted parity ratios are \(<1/3\). Directed Machin-series \(\pi\) avoids cancellation from loose transcendental constants. The remaining damped even covariance-tail bounds are \(1/200\) and \(7/200\), exactly as in the earlier ratio proof.

The q-ear table still covers 186 adjacent \(q=\sqrt L\) panels and uses the exact physical \(D_w,P_w\) on every panel; for \(Y\in[0,4]\) it uses two-node Gauss–Legendre on each of 96 subintervals, for each of the two Gaussian signs. The fourth-derivative remainder is bounded by the subinterval length to the fifth power times the supremum of the fourth derivative divided by 4320. The directed caps for the derivatives of the Gaussian through degree four are 1, 2, 6, 32, 100; those for tanh are 1, 1, 2, 4, 40, and for its derivative are 1, 2, 4, 40, 16. The last bound follows from the identity that the fourth derivative of sech² is (16−120u²+120u⁴)sech² with u=tanh. The interval variance contributes its corresponding power in each derivative. The absolute Gaussian mass tail above 4 is bounded by 10⁻⁷. The compact angular/source signs are not substituted by a far-tail bound. In the outer integral the stationary \(b=4wL\) rule for the derivative kernel and the monotonic primitive kernel are retained with actual interval \(w\). The compact \(b\)-range \([.02,8]\) has 558 panels and carries the genuine two-sided shape, ear and finite-\(w\) damping bounds. The actual small b sector is bounded using the positive exact pin loss and the source-uniform \(O(\sqrt L)\) primitive envelope, not dropped.

For the far ear bound, put \(A=a_{\max}(1+a_{\max}^2/4)\) with \(a_{\max}=.62\). Then
\[
P_w^+(L)\le A(1+w_h)e^{-4w_\ell L},\qquad
P_w^-(L)\le A(w_h-1)+ A(1+w_h)e^{-4w_\ell L}.
\]
These inequalities need no sign on the minus Gaussian primitive. The q-table encloses \(P_w\) directly on each compact panel. For \(L\ge16\), either use the literal latter bound with the extremal damping \((w_\ell-1)^2\), or the uniform favorable primitive integral bound \(A\sqrt\pi\) plus the separately bounded exponentially suppressed other ray: the actual factor \((w-1)\int_0^\infty e^{-(w-1)^2 L}L^{-1/2}dL=\sqrt\pi\) for \(w>1\), and this ray vanishes exactly at \(w=1\). The replay takes the smaller valid upper. The small-q bound uses
\[
D_w(L)\le4.7\sqrt L,\qquad
 |P_w(L)|\le 4\sqrt\pi\,a_{\max}w_h^2(1+3a_{\max}^2/8)\sqrt L,
\]
as follows from the true symmetric Gaussian convolution and the arcsine source moments. All bounds apply uniformly on the panel, not only its endpoints.

For \(b\ge8\), the active adverse tail uses the one-sided primitive mass and the exact active Beta endpoint upper integral, with the retained \(e^{-b(w_\ell-1)^2/w_\ell}\). The mixed absolute tail uses the already independently certified \(S(8)<.019\) from the complete equality packet and the uniform angular-kernel upper. This \(S(8)\) bound depends only on \(|\Phi|\le1\) and the actual correlated covariance law, so it remains valid at every finite w. All omitted domains are included in the final lower guard.

The full standalone replay, with seven parallel Node workers and no input files, cold-verifies the following strict *raw* lower enclosures before multiplication by \(5/(96\sqrt\pi)\):
\[
\begin{array}{c|r}
[1.15,1.20]& .01134085697\\
[1.20,1.25]& .03568831986\\
[1.25,1.30]& .05178921206\\
[1.30,1.40]& .04997144872\\
[1.40,1.55]& .05258234303\\
[1.55,1.75]& .05067871444\\
[1.75,2.00]& .04344801783
\end{array}
\]
Each worker guards a strict raw value greater than .011. This proves the common \(3/10^4\) physical margin over the union. In addition to the new standalone replay, the only external sign inputs are the already verified rigorous same-scale tuner bracket (to identify the actual source) and the prior equality mixed absolute-mass bound \(S(8)<.019\) (for the uncut tail); no equality amplitude sign is used.

[Cold full signed replay](MIXED_EAR_DN_POSITIVE_FINITE_RATIO_115_TO_TWO_REPLAY.js) and [independent erfcx transfer tests](MIXED_EAR_DN_ERFCX_SCALAR_DIRECTED_TRANSFER_REPLAY.js). The original [finite-ratio identity](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md) specializes to the independently verified [equality density and source bracket](MIXED_EAR_DN_EQUAL_RATIO_TOTAL_POSITIVE.md).
