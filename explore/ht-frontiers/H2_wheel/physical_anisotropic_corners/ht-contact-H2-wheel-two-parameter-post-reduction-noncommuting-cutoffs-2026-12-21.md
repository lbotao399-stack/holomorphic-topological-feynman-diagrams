# Two cutoff limits do not commute in the actual wheel split trace

Work at the fixed finite physical outer pair \((a,b)=(100,1)\), stripping the usual fixed exterior phase. Use the two-split wall notation of the adjacent theorem. Let \(\rho\ge0\) be smooth of integral one, with compact support in \(0<X<1\). Let \(\chi\) be any smooth nondecreasing cutoff that equals zero on \([0,1]\), one on \([2,\infty)\), and has strictly positive derivative on \((1,2)\). Consider the real response
\[
 R(h,\epsilon)=\int_{[0,1]^3} h^{-1}\rho(x/h)\,\chi((y+z)/\epsilon)\,
      F_\mathrm{density}(100,1;x,y,z)\,dx\,dy\,dz .
\]
This is explicitly a **post-reduction split-coordinate measurement**. It is not an arbitrary pre-ear heat regulator or the complete unweighted wheel period.

The cold-certified face and layer bounds imply the strictly opposite iterated limits
\[
\lim_{\epsilon\downarrow0}\lim_{h\downarrow0}R(h,\epsilon)=I_\mathrm{face}>0,
\qquad
\lim_{h\downarrow0}\lim_{\epsilon\downarrow0}R(h,\epsilon)=I_\mathrm{face}+I_\mathrm{layer}<0 .
\]
In the first order the fixed cutoff kills the limiting atom before its support shrinks. The face is absolutely integrable; in the second order dominated convergence removes the cutoff at fixed positive \(h\), and the ordinary transverse trace theorem applies.

**A genuine ratio-dependent sign transition.** Fix \(0<\tau<\infty\) and take \(\epsilon=\tau h\). The limiting response exists and is exactly
\[
\mathcal R(\tau)=I_\mathrm{face}+\frac1{bT^{11/2}}
 \sum_{j,k}C_{i,j,k}
 \int_0^1\rho(X)\,dX \int_{(0,\infty)^2}
 \frac{Y^j Z^k}{(Y+Z+YZ)^{11/2}}
 \chi\!\left(\frac{aX(Y/b+Z)}{\tau}\right)\,dY\,dZ ,
\]
with \((i,j,k)\) running over the four physical critical triples, all \(C_{i,j,k}<0\), and \(a=100,b=1,T=201\). This follows by setting \(x=hX\), \(y=(ax)Y/b,z=(ax)Z\) in each critical term and using its finite beta moment. The regular terms have the same dominated limit as the wall, since \(\chi\) tends to one at every transverse point except the vertex. The estimates used for the wall also give \(O(h^\delta)\) for \(0<\delta<1/2\), locally uniformly in positive \(\tau\): for the regular face, the omitted region \(y+z\le2\tau h\) has mass \(O(h^{J+2-11})\) with \(J\ge10\), hence \(O(h)\); for the critical moment the bounded cutoff can be left inside the same scaled error estimate.

The function \(\mathcal R\) is continuous and strictly increasing. By bounded convergence it tends to \(I_\mathrm{face}+I_\mathrm{layer}\) as \(\tau\downarrow0\) and to \(I_\mathrm{face}\) as \(\tau\to\infty\). Strict monotonicity follows from the negative coefficients, the positive density throughout \(Y,Z>0\), and the positive-measure sets on which the two cutoff arguments at different ratios have distinct values. More strongly, differentiate under the integral: \(\chi'\) is supported where \(aX(Y/b+Z)/\tau\in[1,2]\), the derivative is bounded by \(2\|\chi'\|_\infty/\tau\), and the open transition annulus is nonempty for every \(X>0\). Thus \(\mathcal R'(\tau)>0\) everywhere. There is exactly one simple limiting zero; fixed ratios on either side of it certify both signs for all sufficiently small finite \(h\). No numerical value or uniform physical pre-ear cutoff threshold is claimed.

**Actual simple finite-width zero locally.** The convergence of \(R(h,h\tau)\) to \(\mathcal R(\tau)\) is in \(C^1\) on every compact positive ratio interval, with the same \(O(h^\delta)\) for \(0<\delta<1/2\). For the critical terms, derivative in \(\tau\) is just multiplication by \(-v\chi'(v)/\tau\) in the scaled integral, where \(v=aX(Y/b+Z)/\tau\); this bounded factor does not change the absolutely convergent majorant or truncation estimate. The regular derivative likewise has this uniform bound and support \(y+z\le 2h\tau\), so the face component contributes \(O(h)\), and the nonleading contribution is \(O(h^\delta)\) by the wall proof. Hence for all sufficiently small positive finite \(h\) there is exactly one simple zero in a fixed sufficiently small ratio neighborhood of the limiting root, shifted from it by \(O(h^\delta)\). This is a local uniqueness statement and does not exclude other finite-width zeros escaping to \(\tau=0\) or \(\tau=\infty\).

The signed trace limit uses the [already independently verified full transverse wall theorem](ht-contact-H2-wheel-two-split-marginal-face-plus-signed-corner-2026-12-21.md). The [exact elementary density](ht-contact-H2-wheel-exact-corner-ratio-one-dimensional-elementary-profile-2026-12-21.md) and the [finite outer cutoff ratio bracket](ht-contact-H2-wheel-two-parameter-finite-outer-ratio-threshold-bracket-2026-12-21.md) give independent directed checks of the limiting transition.
