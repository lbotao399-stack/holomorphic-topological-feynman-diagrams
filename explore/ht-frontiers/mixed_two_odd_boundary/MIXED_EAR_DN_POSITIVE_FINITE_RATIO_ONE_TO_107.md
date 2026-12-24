# Closing the physical positive-side gap: all \(1\le w\le1.07\) at \(B/x=1\)

For both actual original ungated compensated DN labels with the common orientation and finite tanh marker, at \(\Delta=B/x=1\) and throughout the independently certified exact-source bracket \(a=-\gamma\in[.57,.62]\), the total original \(xF_{\rm DN}(w)\) obeys
\[
xF_{\rm DN}(w)>49/10^5\qquad(1\le w\le107/100).
\]
This is uniform on the six closed ratio panels listed below, including equality. Combined with the established actual positive panels \([1.07,1.15]\), \([1.15,2]\) and the ratio-two continuation, the tuned normalized density has **no zero on \([1,\infty)\)** at \(B/x=1\). The result makes no sign claim below equality and no uniqueness claim for zeros there. This is independent of the logarithmic equality-cusp asymptotic, which is not used as an extrapolation.

## Sharper directed compact core

Use the exact separated finite-ratio kernel \(b=wt(1-R),\,q=\sqrt{tR}\). The 558 \(b\)-panels on \([.02,8]\) use the exact covariance-weighted polynomial/Laplace transform with its elementary entire erfcx endpoint series, retaining the \(wb\) argument for the full \(w\)-panel. Its errors, finite Bernstein guards, covariance tail and b-corner sign bounds are the same as in MIXED_EAR_DN_POSITIVE_FINITE_RATIO_115_TO_TWO.md.

The q midpoint rule now uses 503 adjacent cells between \(q_9\) and 4, \(q_i=4(i/512)^2\), with the analytically controlled small/far q complements. At a q-node first tabulate the independent **equality** ear components \(D_+,D_-,G,M\) in the exact near-equality comparison note. This keeps the reflected actual source weight and the favorable \(w-1\) factor correlated. Then bound the physical finite \(D_w,P_w\) everywhere on the w panel using those exact comparison inequalities (positive derivative shift \(e^{\pm 2(w-1)}\), Lipschitz shifted primitive with \(Q_a<.55\)); it does not assume the primitive is nonnegative.

For the node marker quadrature, pair the two actual \(\theta\) and Gaussian signs. Use 320 \(\theta\)-cells on \([0,1/2]\); use interval cells for \(L\le.008\) and otherwise a midpoint rule whose second derivative bound is from the Gaussian heat identity \(\partial_v\bar f=\frac14\overline{f''}\), \(v=\theta(1-\theta)/L\). The simple uniform polynomial bounds on the (zeroth, first, second) \(\theta\)-derivatives are \((1.6,2.4,5.1)\) for \(1+6u^2+u^4\), \((2.6,2.4,4.7)\) for \(F_\theta^3+F_{1-\theta}^3=2(1+3u^2)\), and \((2,4.1,1.5)\) for \(F_\theta^3-F_{1-\theta}^3=6u+2u^3\) on that half interval, with \(u=a(1/2-\theta)\). Integrate the resulting second-derivative bound using the elementary averages \(1/2\) and \(1/3\) of \(|1-2\theta|\) and \((1-2\theta)^2\) (add their explicit Lipschitz cell allowances). For each Gaussian average use the validated two-node Gauss rule on 96 subintervals, shortening the tail only after both arguments are at least 9 in magnitude and opposite in sign, as in the preceding quadrature notes. All omitted Gaussian pieces have the proper two-sided error.

Unlike a natural interval q-box sum, the outer q midpoint uses analytic second-derivative error. For a bounded Gaussian marker \(\bar f\), the q derivatives are bounded by \(2\|f\|/q\) and \(6\|f\|/q^2\) by the exact Gaussian density scores. Apply the product rule to the original finite ear, the actual \(e^{-(w-1)^2t}\), and \(b^4/(b+wq^2)^5\), using the rational kernel derivatives recorded in MIXED_EAR_DN_FINITE_RATIO_MIDPOINT_ERROR_IDENTITIES.md. The q error is \(h^3/24\) times the second derivative supremum (including the true factor \(2dq\)). These are error bounds for the original physical q-dependence, not finite differences of the comparison table. The exact active Beta band and every residual b-tail are handled separately.

## Complete tail and cold lower margins

Use MIXED_EAR_DN_POSITIVE_FINITE_RATIO_107_TO_115.md for the directed tail architecture: \(b=.02\) corner handled analytically, finite active adverse part on \([8,64]\) retained using the actual \(J_w\) lower on 560 b-panels of width .1, active beyond64 bounded by the exact Beta endpoint powers and the damped primitive mass. For all mixed \(b\ge8\) use the proven correlated absolute tails \(S(8)<.019,\ S(16)<.0083,\ S(32)<.0077\) from its independent replay, with the finite-shell angular supremum bounds. The far q derivative upper uses \(D_{\max}(b/(b+16w_\ell))^4/(16w_\ell)\), preserving the \(b\) dependence rather than losing it in a pure inverse power. The far favorable plus primitive is controlled by the actual \(w-1\) factor and its Gaussian radial damping; the exponentially suppressed other ray receives its own bound. At \(w=1\) the plus primitive vanishes exactly, so the same bound remains valid at the closed endpoint. The replay includes all these complement regions.

Cold raw lower outputs before \(5/(96\sqrt\pi)\) are:
\[
\begin{array}{c|r}
[1,1.002]&.01764070872\\
[1.002,1.005]&.01854701437\\
[1.005,1.01]&.01870614163\\
[1.01,1.02]&.01851172487\\
[1.02,1.04]&.01835005112\\
[1.04,1.07]&.02146702283
\end{array}
\]
The standalone density replay requires every raw bound to exceed .017, proving the stated physical margin. External dependencies are the published equality source bracket and exact scalar/native laws, the mixed-tail replay of the \(1.07\)–\(1.15\) packet, and the analytic near-equality ear comparison and midpoint identities. No fixed-value equality sign is used to bridge the interval.

An independent cold run of the corrected standalone verifier reproduced all six directed bounds. The smallest raw lower value is 0.01764070872804855, strictly above the retained guard 0.017. The full-interval phase second derivative uses the upper q² bound in its positive numerator; the lower q² is used only to bound damping and inverse factors in their appropriate directions.
