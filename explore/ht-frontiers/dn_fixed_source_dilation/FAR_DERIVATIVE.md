# Direct first far derivative and nonescape of fixed-source r↓1 crossovers

Keep the original fixed signed source a=-1, the same \(H=e^{-p^2}\), and the actual normalized unsubtracted amplitude \(\mathcal A=(96\sqrt\pi/5)xF_H\). Put \(I(t)=t^{-2}\mathcal A(1/t)\), \(F(w)=w^2\mathcal A(w)\), and \(t=1/w>0\). This proof establishes \(I'(t)\to c_1<0\) by the angular endpoint layer itself, not differentiation of a value error. In particular \(F'(w)=-c_1w^{-2}+o(w^{-2})>0\) for all sufficiently large w. The already proved \(c_1=-719\sqrt\pi[e^{-1}+\sqrt\pi\,\operatorname{erf}(1)]/277200\) is reused exactly.

## Derivative of the Gaussian endpoint layer

Use the exact published far compactification in [the physical far compactification](../../../certificates/ht-dn-minus-one-full-positive-width-root/FAR_COMPACTIFICATION.md), whose canceling regrouping is spelled out in [../DN_GAUSSIAN_MINUS_ONE_EXACT_FAR_COEFFICIENT.md](../DN_GAUSSIAN_MINUS_ONE_EXACT_FAR_COEFFICIENT.md). With \(y,z\) the fixed rescaled radial variables, the two kernels \(K_D=z^4/(z+y)^5,K_P=z^4/(z+y)^4\) have no t dependence. Set \(d=\theta(1-\theta)\), \(\epsilon=t^2y\), \(D=d+\epsilon\), \(a_\theta=1-\theta\), \(R=(y\theta^2+\epsilon a_\theta^2)/D\), and \(X(t)=D^{-1/2}e^{-R}\). The exact derivative is
\[
X'(t)=tyD^{-3/2}e^{-R}\big[-1+2(R-a_\theta^2)\big],
\qquad |X'(t)|\le C\,tyD^{-3/2}.
\]
The angular integral of this bound is at most \(C'\sqrt y\): split the two endpoint halves, use \(d\ge\theta/2\) on the left and \(d\ge(1-\theta)/2\) on the right, and integrate \((\epsilon+u/2)^{-3/2}\) in the endpoint distance u. More directly, change \(\theta=\epsilon x\) or \(1-\theta=\epsilon x\) on those halves. In both charts the transformed derivative divided by \(\sqrt y\) is bounded by \(C(1+x)^{-3/2}\) after extending by zero beyond the moving cutoff. For every fixed \(y>0\), the right chart tends to zero since \(R\to+\infty\) and \((1+R)e^{-R}\to0\); in the left chart the pointwise transformed limit is
\[
 (1+x)^{-3/2}e^{-1/(1+x)}[-3+2/(1+x)].
\]
The angular weight \((1/2+\theta)^4\) tends to \(1/16\) on the left and is bounded globally. Substitute \(s=(1+x)^{-1/2}\); this limit integrates to
\[
 J=-2\int_0^1 e^{-s^2}(3-2s^2)\,ds=-2e^{-1}-4\int_0^1e^{-s^2}\,ds,
\]
which is the same J as in the prior first far *value coefficient* calculation (not the unit-cutoff equality finite part).

The actual prefactor multiplying X is \(E=e^{-(1+t^2)y}\cosh V\), \(V=2t^3y^2/D\). For \(0<t\le1/4\), \(0\le V\le2ty\), \(|V'|=(2t^2y^2/D)(3-2\epsilon/D)\le6y\), and hence \(E\le e^{-y/2}\), \(|E'|\le 7ye^{-y/2}\). For each interior angle, \(E'\to0\) and \(X\le d^{-1/2}\), so \(\int E'X\to0\) by angular dominated convergence. In the X′ endpoint chart, \(E\to e^{-y}\) even at the moving left endpoint (\(V\le2ty\)). Result: the full angular Gaussian derivative converges to \(e^{-y}\sqrt y\,J/16\) and has uniform angular bound \(C(\sqrt y+y)e^{-y/2}\).

## Primitive and exterior derivatives

The paired signed primitive angular derivative converges to zero for each \(y>0\). For completeness, after absorbing phases, its building block is \(H_\pm=y^{-1/2}\int_0^{m_\pm\sqrt y/\sqrt D}e^{-s^2}ds\), \(m_\pm=t a_\theta\pm\theta\). The derivative has one term dominated by \(d^{-1/2}\), and another dominated by \(C t\sqrt y/(d+t^2y)\) using \(|s|e^{-s^2}\le C\). Its angular integral is at most \(4C t\sqrt y\log(1+1/(4t^2y))\), uniformly bounded and tending to zero for fixed y. The pointwise t=0 primitive derivative cancels between the two rays by the exact phase pairing (equivalently the paired expression is even). Phase and other factors give angular bound \(C(1+y)e^{-y/2}\), as in the prior exact c1 note. The exterior exact linked pin series \(M=e^{-(1+t^2)z}\sum_{j\ge0}(2tz)^{2j}R_j(z)/(2j)!\) with \(0\le R_j\le1\) has \(M\le e^{-z/2}\), \(|M'|\le C t(z+z^2)e^{-z/2}\) by \(\sinh(2tz)\le 2tz e^{2tz}\). The undifferentiated angular quantities are bounded by \(Ce^{-y/2}\). For z>0 the full y masses of the kernels are \(1/4,z/3\), so all derivative envelopes are integrable: polynomial-exponential y factors can be bounded before integrating the positive kernels, then integrate the exponential-polynomial z factors. Differentiation for positive t and dominated limit at zero therefore hold without any residual y=0 or z=0 chart assumption. The exact derivative limit is \((J/16)\iint e^{-z-y}R_0(z)\sqrt y K_D\,dy\,dz=c_1\).

## Consequences for the dilation branches

Now \(F'(w)>0\) eventually independently of the dilation size. Every \(r>1\) then has \(F(rw)>F(w)\) for all w above that common (non-effective) threshold. At the small-width end \(F'(w)>0\) follows directly from \(c_L>0\) and the physical differentiated endpoint. For all \(r\) sufficiently close to 1, no crossover escapes either endpoint, and the same equality collar from [NEAR_ONE.md](NEAR_ONE.md) excludes centered comparisons there. Thus the small-dilation crossover set is globally in bijection with odd-order stationary points of F on the two open branches, with one locally simple crossover per such point (not a numerical stationary census). There are finitely many points, since all stationary points lie in fixed compact analytic intervals where F′ is nonzero at the chosen boundaries; at least one lies on each branch. This argument does not assert a specific onset.

Frozen earlier branches: [NEAR_ONE.md](NEAR_ONE.md) and [LARGE_R.md](LARGE_R.md). Pinned equality exclusion and audit log: [EQUALITY_EXCLUSION.md](EQUALITY_EXCLUSION.md), immutable eqone source at fc682a3b86d54a8ca668e15edd8865a1171dfd80. 
