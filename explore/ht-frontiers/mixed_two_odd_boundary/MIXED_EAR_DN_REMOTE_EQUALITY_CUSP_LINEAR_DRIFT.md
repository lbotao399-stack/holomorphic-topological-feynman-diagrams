# Positive regular drift for the pure equality cusp of distant markers

For the single translated positive derivative family at its exact tuner, **both physical one-sided slopes are strictly positive for all sufficiently large \(P\)**, so the actual value is strictly increasing through its pure equality cusp. The regular linear coefficient \(B(P)\) is the mean of those slopes, and the exact bounds below prove it is larger than the positive even-cusp coefficient. No sign of the full equality value is asserted. The support and marker conventions are in [the translated marker theorem](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_TUNER_AND_PURE_EQUALITY_CUSP.md). Its even cusp coefficient is separately positive.

Let \(S_w(b)=\mathcal B_w(b)\) be the exact covariance-weighted shape in [the separated physical kernel](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md), and put \(A=35/1024\). Then
\[
\lim_{P\to\infty}P^2 B(P)
=A\int_0^\infty\Big[\partial_w S_w(b)\big|_{w=1}(1/b-4/3)+(8/3)S_1(b)\Big]\,db
\ \ge \ \frac{35}{3072}.
\]

## Derivative identification without exchanging cusp limits

In the separated kernel, first remove \(e^{-(w-1)^2 (L+b/w)}\), defining the undamped expression only in a fixed neighborhood of equality. All Gaussian means \(\mu_\pm\) stay in a bounded interval entirely inside the plateau of the translated primitive, and the smoothed insertions/first mean derivatives decay in \(L\) as in [the translated equality-value proof](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_EQUALITY_VALUE_SCALE.md). The radial factor in \(b\) is bounded by \(1/b\) for the derivative term, and a fixed constant for the primitive. Its \(w\) derivative has the same bounds; differentiating the ear phase or \(L+b/w\) introduces controlled powers of \(L\) or a factor bounded by a constant times \(L+b/w\), respectively. The shape and its \(w\) derivative are \(O(b^{-3/2})\) at infinity from the exact native negative-moment bounds. At zero \(S_w=O(\sqrt b)\) uniformly: use the pin deficit and the difference of bounded-rate phases. Also \(\partial_wS_w=O(\sqrt b)\) at zero: the physical Wick factor has \(|x\Phi'(x)|\le C\min(1,x)\); the exact pin marginal gives \(E[\min(1,b/z)]=O(\sqrt b)\) by its \(Z_0/X\) representation and the elementary BetaPrime tail. Thus the undamped expression is \(C^1\) here, with absolutely convergent differentiated integral.

The coefficient \(B(P)\) is the derivative of this undamped expression at 1. Indeed the difference on restoring damping has even leading order \(A_{\rm even}(P)|w-1|\); evaluate at \(w=1\) inside its integrable shape, ear and derivatives using dominated convergence as in the equality proof, so the variation from \(w=1\) and changing \(b/w\) instead of \(b\) costs \(o(|w-1|)\). The \(L\) cutoff part is \(O((w-1)^2)\) since the translated smoothed insertions decay there and carry an integrable first \(L\) moment. Thus no odd linear term is hidden in the damping.

Now apply \(L=z/P^2\) directly to the differentiated undamped integral. Its joint domination is the same support-Gaussian bound as before, even with the extra \(L\) powers. Derivatives of the shifted Gaussian convolutions scaled by \(P\) tend to the derivatives of \(2g\) and \(2\mu_\pm g\) in the respective means; this follows by differentiating the exact paired threshold integral directly, with Gaussian derivative majorants (all needed means are bounded), not by differentiating a limit. At \(a_P\to2\), the same angular constants thus give the derivative at 1 of \(\int S_w(b)[1/b-2/w+2w/3]\,db\), times \(A\). This is the claimed formula and contains the derivative of the physical Wick argument \(wb/z\), not merely the phase derivative.

## Exact sign through one inverse-moment estimate

Write the mixed rates \(u=1/z>0,\ v=4V\) or \(4(1-V)\) with equal probabilities, \(s=u+v\), \(c=u/s\in(0,1)\), exactly as in the covariance-preserving physical law. Since \(\Phi(bu)=(1-2bu)e^{-bu}\),
\[
\partial_wS_w(b)|_1=E[b u(3-2bu)e^{-bs}].
\]
Elementary Laplace integration of the formula for \(B\) gives \(P^2 B(P)/A\) in the limit as
\[
\frac{16}{5}+E\left[c(3-2c)+\frac{-8/3+4c/3+16c^2/3}{s}\right].
\]
Here the active inverse rate mean is \(6/5\). The expectation is bounded below by \(-\frac83 E(1/v)\), since \(c(3-2c)\ge0\), the reciprocal numerator is at least \(-8/3\), and \(s\ge v\).

For the exact native mixed law \(V=YU\), \(Y\sim{\rm Beta}(7/2,3/2)\) independent of \(U=P_{\rm poly}/\tau_0\), the identity \(E U^{-1}=2\) is elementary. In the normalized native four-conductance measure \((3/\pi)P_{\rm poly}(c_{\rm e}d_{\rm e}e_{\rm e}f_{\rm e})^{3/2}\tau_0^{-7/2}\prod d\log\) of [the exact radial master](MIXED_EAR_DN_EQUAL_RATIO_EXACT_RADIAL_MASTER_AND_SIGN_OBSTRUCTION.md), insertion of \(U^{-1}\) cancels \(P_{\rm poly}\) and leaves exponent \(-5/2\). Write \(D_0=c_{\rm e}+e_{\rm e}+c_{\rm e}e_{\rm e}\) and \(\tau_0=d_{\rm e}[D_0+(1+c_{\rm e})f_{\rm e}]+f_{\rm e}D_0\). Integrating \(d_{\rm e}\), then \(f_{\rm e}\), gives coefficients \(B(3/2,1)=2/3\) and \(B(1/2,1)=2\), leaving \((c_{\rm e}e_{\rm e})^{3/2}D_0^{-2}(1+c_{\rm e})^{-1/2}\) under the two log measures. The \(e_{\rm e}\) integral gives \(B(3/2,1/2)=\pi/2\), and the remaining \(c_{\rm e}\) integral is \(\int_0^\infty dc_{\rm e}/(1+c_{\rm e})^2=1\). The product with \(3/\pi\) is exactly 2. Thus \(E V^{-1}=16/5\).

For the other ray use the pointwise chord inequality \(1/(1-YU)\le1-U+U/(1-Y)\), by convexity in \(U\in[0,1]\); independence, \(E[1/(1-Y)]=8\), and \(EU=22/35\) (from exact native \(EV=11/25\) and \(EY=7/10\)) give \(E(1-V)^{-1}\le27/5\). Therefore \(E(1/v)\le43/40\), and the displayed expectation plus its constant is at least \(16/5-(8/3)(43/40)=1/3\). All reciprocal Laplace integrations are absolute because \(s\ge v\) and \(0<c<1\); the native inverse-ray bound is also an independent integrability check.

This initial coarse drift lower does not itself compare with the even-cusp coefficient; the following sharper bound does.


## Stronger result: both physical one-sided slopes are positive

A sharper exact bound resolves the slope comparison for these single remote profiles. In the same notation,
\[
\frac{1}{A}\lim_{P\to\infty}P^2 B(P)
\ge\frac{324101356819}{147603456000}
=\frac{32}{15}+\frac{9213984019}{147603456000}
>\frac{32}{15}.
\]
Since \(P^2 A_{\rm even}(P)\to7/96=A(32/15)\), both actual one-sided slopes are strictly positive for sufficiently distant fixed translated markers. The differentiated version of the cusp theorem even gives strict local monotonicity through equality (with a genuine unequal slope jump and no logarithmic term). This supersedes the inconclusive weaker comparison above, but still does not determine the full equality value or the sign outside that local interval.

First sharpen \(E[(1-V)^{-1}]\) using monotone summation and independence of \(V=YU\). Keep powers \(0\) through \(N=12\) exactly. The tail is bounded by \(E[U^{12}]E[Y^{13}/(1-Y)]\) because \(0<U<1\); the first factor is \(E[V^{12}]/E[Y^{12}]\), and the other is \(8(7/2)_{13}/(4)_{13}\) by a positive Beta tilt. The exact native Mellin moment computation therefore gives upper \(23752537033/9840230400\), and \(E(1/v)\le55241274313/78721843200\). These rational quantities are independently replayed in [the exact dominance check](MIXED_EAR_DN_REMOTE_EQUALITY_CUSP_LINEAR_DRIFT_REPLAY.js).

For the positive part discarded in the first comparison, use \(1/s=(1-c)/v\). The displayed dimensionless drift becomes \(16/5-\frac83E(1/v)+E[\mathcal L_u(v)]\), where
\[
\mathcal L_u(v)=c(3-2c)+\frac4{3v}(3c+3c^2-4c^3),\qquad c=\frac{u}{u+v}.
\]
For every fixed \(u>0\), this is convex on \(0<v<4\). Indeed set \(z=v/u\). The two second \(z\)-derivatives are \(6(z-1)/(1+z)^4\) and, before multiplication by \(4/(3u)\), \(2(9z^4+45z^3+20z^2+10z+2)/[z^3(1+z)^5]\). If \(z\ge1\) both are nonnegative. If \(z<1\), use \(4/(3u)\ge z/3\) since \(v\le4\); the positive common-denominator numerator is at least \(36z^4+90z^3+22z^2+20z+4\). Jensen's inequality applies to the exact paired rates \(v=4V,4(1-V)\) at each fixed native \(u,V\); it needs no independence. The result is \(\mathcal L_u(2)=5c_0-\frac83 c_0^3\), \(c_0=u/(u+2)\).

Use the exact marginal \(u\overset{d}=X T\) where \(T\sim{\rm BetaPrime}(1/2,1/2)\) independently in this auxiliary marginal, and set \(r=\sqrt{X/2}\). Then \(E[c_0\mid X]=r/(1+r)\), by the elementary reciprocal Cauchy integral. With \(D=(r/2)d/dr\), \(D E[c_0]=E[c_0(1-c_0)]\) and \(E[c_0^3]=(1-\frac32D+\frac12D^2)E[c_0]\) conditionally. Hence the conditional lower function is \(r(12+21r+7r^2)/[3(1+r)^3]\ge4r-5r^2+3r^3\). To verify the inequality, subtraction of \(4r-5r^2\) gives \(r^3(15r^2+33r+16)/[3(1+r)^3]\). Its coefficient is at least 3 on \(0\le r\le1/\sqrt2<71/100\), since \(7+6r-12r^2-9r^3\) is concave there and strictly positive at both larger interval endpoints. Finally \(E\sqrt X=256/525,\ EX=7/25,\ EX^{3/2}=1024/5775\) exactly. Substituting \(1/\sqrt2>707/1000\) in the positive odd terms gives the quoted rational drift margin. The standalone replay computes the exact pin and native moments and verifies this margin (no numerical phase or profile assumptions).


An independent exact rational replay reproduced the drift lower bound and its strictly positive gap over the even cusp. The formula and sign here are for the specified single translated finite marker family; there is no finite-distance threshold or all-ratio monotonicity assertion.

## Uniform remote-support extension

The slope comparison also applies to the whole [remote-support marker cone](MIXED_EAR_DN_REMOTE_TAIL_PROFILE_SELECTION_RULE.md), without a fixed bump or an upper support edge. In the differentiated coefficient proof replace the translated bump by a single threshold \(s\to\infty\), \(L=z/s^2\). The paired Gaussian expressions are the same with unit threshold mass; the dominating \(s^{-2}\) coefficient bound and its uniform in-source convergence follow from exactly the mean-derivative estimate already used there. In particular \(s^2B_s(a)\to B_\infty(a)\) uniformly for \(a\) in a closed collar of 2. The leading even coefficient similarly satisfies \(s^2 A_{{\rm even},s}(a)\to A_\infty(a)\) uniformly there by its explicit paired arctangent formula. An arbitrary remote \(H\) has exact tuner \(a_H=2+O(P^{-1})\). Its two coefficients are the integrals of the shell coefficients against \(H(s)ds\) with \(a=a_H\): suprema over \(s\ge P\) control the convergence error, and multiply it by \(M_2=\int H(s)s^{-2}ds>0\). The absolute derivative envelopes and the Gaussian leakage explain the exchange, even if \(H\) has no global derivative bounds. Thus for all sufficiently remote profiles, \(B(a_H;h)/M_2\) is bounded from below by the same limiting strict margin up to an error tending uniformly to zero, while \(A_{\rm even}(a_H;h)/M_2\to7/96\) uniformly. Both physical one-sided slopes are positive for each such profile; the size of the neighborhood on which the exact response increases is not quantified.
