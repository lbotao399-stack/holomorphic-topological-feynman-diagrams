# A positive lower-endpoint collar for the actual a=−1 Gaussian root bracket

For the fixed physical Gaussian at signed source \(a=-1\), write \(\mathcal A=(96\sqrt\pi/5)xF_H\). In the real observation interval \(9/10\le w\le91/100\), the original integrated response satisfies the direct derivative magnitude bound
\[
|\mathcal A'(w)|<10^4 .
\]
Thus the independently verified value \(\mathcal A(.9)> .037\) implies actual positivity throughout \([.9,.900003]\), and the previously proved strictly negative equality collar gives at least one root in \((.900003,1-10^{-8})\). This derivative estimate is absolute; it certifies a sign of the value away from the lower endpoint, not a sign of the observation derivative or uniqueness.

## Radial bound with all signed terms retained

At fixed native \(b,L\) use the exact separated expression and notation from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_FINITE_EQUALITY_BRIDGE.md, with \(s=1-w\), \(\alpha=s^2/w\), \(v=b/w\). Here \(s\ge.09\), \(\alpha>1/125\), and \(|\alpha'|=w^{-2}-1<1/4\). The earlier absolute shape integrals give \(\int|\mathcal B|<14,\int|\partial_w\mathcal B|<5\). Also
\[
\int b\,|\mathcal B_w(b)|e^{-\alpha b}db
\le 4+4\sqrt{125\pi}<84,
\]
by the positive native shape envelope \(8\sqrt b\) below 1 and \(4b^{-3/2}\) above. The exact prefactor \(1/w\) costs \(<10/9\), its relative derivative \(<2\), and the relative derivatives of \(K_D,K_P\) cost \(<5\).

For fixed \(b\) the absolute \(L\)-integrated ear, with its attenuation retained, is \(<29\): the derivative and minus terms cost \(21/4+30/2\) as in the finite-equality bridge, and the plus primitive costs at most \(\int 4sL^{-1/2}e^{-s^2L}dL<8\). Thus the differentiated \(b\)-attenuation contributes less than \((10/9)(84/4)29\), and the differentiated physical shape less than \((10/9)5\cdot29\). Relative kernel/prefactor derivatives cost \(<(10/9)14\cdot7\cdot29\).

The absolute integrals of explicit Gaussian mean and ray derivatives, before differentiating radial attenuation, are at most \(60/4+150/2+100=190\) at fixed \(b\). The first two are the derivative and minus-primitive caps already proved. For the plus use \(4(1+s)L^{-1/2}\) as a bound after differentiating its explicit \(s\) and the Gaussian mean, whose absolute primitive mean derivative is \(\le1\). Its \(L\) integral against \(e^{-s^2L}\) is \(<100\). For the derivative of \(e^{-s^2L}\), the derivative-ear contribution is at most 3 using \(\sqrt L D_s\le6\), \(2s\sqrt L e^{-s^2L}\le2\), and \(\int K_D=1/4\). The minus term costs at most \(6\int L e^{-2L}dL=3/2\). The plus term costs at most \(8\Gamma(3/2)/s<89\) using \(K_P\le1\). All three cost less than 95 at each \(b\). Thus the entire integrated derivative is bounded by
\[
\frac{10}{9}\left((84/4)29+5\cdot29+14[7\cdot29+190+95]\right)<10^4.
\]
These are genuine dominated differentiated integrals on a fixed compact observation interval away from equality; the exact observation cusp has not been differentiated into this estimate. Since \(10^4(.900003-.9)=.03\), the sign follows from the directed endpoint.

## Portable dependency chain for the bracket

1. Exact folded shape and native normalization: MIXED_EAR_DN_ZERO_SHELL_EQUALITY_TWO_MOMENT.md and its namesake _REPLAY.js provide the moment ordering; MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md specifies the original shape, phases and positive-width ear.
2. Lower endpoint: MIXED_EAR_DN_GAUSSIAN_REFLECTED_MINUS_ONE_OBSERVATION_09.md and namesake _REPLAY.js give the full actual \(.9\) sign (one standalone replay; no other width hard-coded as a prerequisite to that run). The present absolute derivative bound then gives the strictly positive collar through \(.900003\).
3. Upper endpoint: MIXED_EAR_DN_GAUSSIAN_BOUNDED_ROOT_SIGNS.md and namesake _REPLAY.js, mode `eqone` only, give the strictly negative actual \(a=-1,w=1\) value. MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_FINITE_EQUALITY_BRIDGE.md gives the analytic negative terminal exclusion through \(1-10^{-8}\), with no replay of its own.
4. These bounds and physical value continuity produce a root in the stated open bracket. The far quartic, first bifurcation, and numerical critical-source resultant theorem are not dependencies of this bracket.
