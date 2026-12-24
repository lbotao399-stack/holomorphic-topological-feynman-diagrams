# Strictly negative full physical half-ratio at the equality-scale tuner

For the same two original compensated equal-chord DN physical labels, in the common established orientation, take \(w=|x_1/x|=1/2,\Delta=B/x=1\). At the unique exact physical cusp tuner,
\[
xF_{\rm DN}(1/2)<-2.8\times10^{-5}.
\]
The proved uniform enclosure is the stronger conditional statement \(xF_{\rm DN}(1/2)-C(a,1)/2<-2.8\times10^{-5}\) on the **entire closed source bracket** \(57/100\le a=-\gamma\le62/100\). Here \(C(a,1)\) is the exact normalized leading physical ratio coefficient, not a numerical fit. The independent published cusp endpoint bracket and global uniqueness put the actual tuner in this source interval and give \(C=0\). No finer .605 source bound is needed.

Combined with the verified positive equality response, a true sign-changing zero occurs in \((1/2,1)\). The complete positive-side theorem excludes all zeros at or above 1, and the prior small negative interval excludes sufficiently small positive ratios. This does not assert uniqueness, locate the zero numerically, or preclude other zeros below \(1/2\).

## Replay and exact domain partition

Run MIXED_EAR_DN_HALF_RATIO_TUNED_NEGATIVE_REPLAY.js with Node.js. It is standalone (only built-in worker threads, no file inputs, no external engine). It replays the coupled finite physical density **minus the exact cusp term** under the separated \(b,L\) master. For the strictly positive prefactor \(5/(96\sqrt\pi)\) omitted by the replay, the compact source-polynomial upper is \(-.0019937334084\) after projecting over the entire centered interval \(a-.595\in[-1/40,1/40]\). This is not inferred from sign tests at several source values. The two endpoint tests are only in the already independent uniqueness/bracket proof.

The finite core is \(b\in[.001,12]\) (13,788 relative octave panels) and \(q=\sqrt L\in[q_{25},4]\), \(q_i=4(i/640)^2\) (615 panels). Use exact covariance-polynomial erfcx endpoint series for the true Wick factor; both pin and finite Gaussian ear functions are evaluated with checked midpoint/Gauss errors and the coupled addition formulas. The explicit outer q-midpoint remainder is \(<.000324549694\). The remaining directed upper pieces are \(q<q_{25}:\ .000229812710\), \(q>4:\ .000000799213\), \(b<.001:\ .000041\), \(b>12:\ .000279328212\). They cover all omitted physical regions and use the one-sided actual primitive sign where appropriate. The analytical b-midpoint error \(<.00016\) is proved below. Together these bounds give a raw full upper \(<-.0009582\); the replay checks the conservative strict guard \(-.000955\), yielding the physical margin above.

For the original separated kernel and exact cusp subtraction see MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md. The analytic ear/corner estimates and all tail constants are detailed in MIXED_EAR_DN_HALF_RATIO_DIRECTED_STRATEGY.md. The finite covariance-weighted old shape and scalar transform are in MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md and MIXED_EAR_DN_ERFCX_SCALAR_DIRECTED_TRANSFER.md. The independent \(S(8)<.019\) absolute mixed mass guard enters only the far-b sector. The q derivative and exact finite/pin tanh identities are in MIXED_EAR_DN_FINITE_RATIO_MIDPOINT_ERROR_IDENTITIES.md. No previous sign result at another ratio is used inside this proof.

## Sharp analytic b-midpoint error, with the full relative mesh and Jacobian

This estimate replaces any absolute-padding evaluation of a cubic panel width. On each compact q midpoint, put \(G=b^4/(b+q^2/2)^5\), \(t=q^2+2b\), so the one-dimensional b integrand is \(G\) times the marker/shape expression. There is **exactly** a \(2\,dq\) factor, because \(dL/\sqrt L=2\,dq\), and no further \(w\)-dependent Jacobian: the factors of \(w\) cancel in the separated physical kernel. The common external \(5/(96\sqrt\pi)\) is not included in the following raw error.

For b derivatives, \(b|G'/G|\le4,\ b^2|G''/G|\le25\). The exact normalized shape derivative caps are \(|\mathcal B_w|\le2,\ b|\mathcal B_w'|\le2.6,\ b^2|\mathcal B_w''|\le6.1\) from the explicitly scaled active/mixed exponential derivatives. On the whole source bracket, \(|D_w|,|D_0|\le1.2,\ |P_w|,|P_0|\le1.36\) by \(\int F^4<1.2,\ a\int F^3<.68\) and the actual fair-ray weights. If \(R=D-tP\), then \(|R|\le1.2+1.36t,\ b|R'_b|=2b|P|\le1.36t,\ R''_b=0\).

For the finite un-subtracted portion, let \(s=t/4\). The relative exponent derivative satisfies \(b/2\le s\). The product rule, using the preceding caps and \(e^{-s}\), gives
\[
 \frac{b^2}{G}\,\left|\partial_b^2(G e^{-t/4}\mathcal B_w R)\right|
 \le e^{-s}\big[(76.9+21.2s+2s^2)(1.2+5.44s)
                    +(21.2+4s)5.44s\big] <400.
\]
Indeed the polynomial is \(92.28+559.104s+139.488s^2+10.88s^3\); use \(s^j e^{-s}\le(j/e)^j\), bounded above by \(.37,.55,1.35\) for \(j=1,2,3\), respectively. These bounds are pointwise on each full b cell and do not sample a ratio or source.

For the pin portion use \(K_{\rm pin}=k\sqrt{b/2}\le.57\sqrt t\), \(b|K'|=K/2,\ b^2|K''|=K/4\). The relative exponent derivative now obeys \(2b\le t\). Thus
\[
 \frac{b^2}{G}\,\left|\partial_b^2(G e^{-t}K_{\rm pin} R_0)\right|
 \le .57 \sqrt t\,e^{-t}
     [35.1+62.82t+16.16t^2+1.36t^3] <40.
\]
Use the elementary caps \(.5,.5,1,3\) on \(t^{1/2},t^{3/2},t^{5/2},t^{7/2}\) times \(e^{-t}\). This proves the uniform combined constant \(440\,G/b^2\) for the second derivative of the actual cusp-subtracted integrand before \(2\,dq\).

Each b-octave is divided into 1024 equal panels; if its exact endpoints are \(b_\ell,b_h\) and \(h_b=b_h-b_\ell\), then \(h_b/b_\ell\le1/1024\), \(b_h/b_\ell\le1025/1024\), also for the last truncated panel. For the b-midpoint error at any fixed q,
\[
 \frac{h_b^3}{24}\sup_{\rm cell}440 G/b^2
 \le \frac{440}{24\cdot1024^2}h_b(1025/1024)^4G(b_\ell,q).
\]
This proves the bound over the entire relative mesh, including its smallest panels; no absolute-sized artificial width is used. For fixed \(b_\ell\), \(G\) is decreasing in q. The q-midpoint weighted sum is bounded by the left Riemann sum, hence by the full positive integral plus a single telescoping variation term using \(\max h_q<1/80\):
\[
 \sum 2h_qG(b_\ell,q_{\rm mid})
 \le\frac{{\rm B}(1/2,9/2)}{\sqrt{b_\ell/2}}
         +\frac1{40\,b_\ell}
 < \frac{1.22}{\sqrt{b_\ell}}+\frac{.025}{b_\ell}.
\]
Summing over the b mesh, \(\sum h_b/\sqrt{b_\ell}<7\) and \(\sum h_b/b_\ell<9.5\) by integrating the respective decreasing functions on \([.001,12]\) and using their maximum intra-cell factors \(\sqrt{1025/1024}\) and \(1025/1024\). Therefore the total b-midpoint error is bounded by
\[
 \frac{440}{24\cdot1024^2}(1025/1024)^4(1.22\cdot7+.025\cdot9.5)
 <\frac{440\cdot8.82}{24\cdot1024^2}<.00016 .
\]
The separate q-midpoint error is taken on the exact continuous b integrand before this b-midpoint replacement. Adding the two absolute errors is rigorous and requires neither mixed derivatives nor stochastic sampling.

Independent cold replay, including the joint source bracket, exact centered projection and complete error budget, returned an outward upper value −0.0009582435812547917 before multiplication by the known positive 5/(96√π). Both the physical negative bound and the bracket for at least one sign-changing zero concern the original full observable.
