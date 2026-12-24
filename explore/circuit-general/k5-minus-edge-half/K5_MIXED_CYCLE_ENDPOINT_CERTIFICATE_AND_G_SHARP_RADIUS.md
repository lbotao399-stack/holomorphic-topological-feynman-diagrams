# Certified δ=1 connection and sharp radius of the regular angular series

This concerns only the symmetric angular family in K5_MIXED_CYCLE_ORIGIN_RECURRENCE_SHARP_CONTINUATION.md. Retain \(E=G+H\log\delta\), physical positive angular \(F=E-O\), \(h=(5+\delta+\sqrt{\delta^2+6\delta+25})/2\), and \(s=\sqrt h\).

## Adjacent singularity of G, with the lateral phases explicit

Take \(\delta=-4+\tau,\ \tau>0\) and \(h_*=(1+\sqrt{17})/2,\ s_*=\sqrt{h_*}\). In the slit Stieltjes form for E, the portion \(0<u<4-\tau\) has upper/lower reciprocal square-root phases \(-i,+i\), respectively. The complementary portion is real and the same on both sides. Concretely
\[
 E_+(-4+\tau)=R(\tau)+i\pi H(-4+\tau),\qquad
 E_-(-4+\tau)=R(\tau)-i\pi H(-4+\tau),
\]
where
\[
 R(\tau)=\tau s\int_0^1
   \frac{\sqrt{4-\tau y}\sqrt{y/(1-y)}}{h-\tau+\tau y}\,dy .
\]
The shift \(u=4-\tau y\) explicitly isolates this real endpoint leg. Its integrand has a holomorphic germ in τ with integrable fixed weight; thus R is analytic through τ=0 and \(R'(0)=\pi/s_*\). Subtracting the upper/lower principal logarithm of δ cancels exactly the two lateral imaginary terms. The continued regular series therefore equals \(G=R-H\log(4-\tau)\) on this real seam.

At the endpoint the semicircle integral gives the exact value
\[
 H_*=\frac{4s_*}{\pi}
 -\frac{2s_*\sqrt{h_*+4}}{\pi}
       \operatorname{atanh}\!\left(\frac{2}{\sqrt{h_*+4}}\right).
\]
For instance at δ=−4 the integral reduces to
\(-16s_*/\pi\int_0^1 x\sqrt{1-x^2}/(h_*+4x^2)\,dx\), which evaluates by \(y=\sqrt{1-x^2}\). The already proved adjacent boundary expansion is
\(H(-4+\tau)=H_*+\tau\log\tau/(\pi s_*)+O(\tau)\). It follows that the regular branch has the exact singular strength
\[
 G(-4+\tau)=-H_*\log4-\frac{\log4}{\pi s_*}\tau\log\tau+O(\tau).
\]
Because \(\log4\ne0\), the regular connection series itself has sharp Taylor radius four, not only the logarithmic series. This is a statement about the origin decomposition and its analytic continuation, not a claim of singularity for any fully integrated constant.

## Certified endpoint moment recurrence at δ=1

At δ=1, \(h=3+2\sqrt2,\ s=1+\sqrt2\). Let \(\langle\cdot\rangle\) denote normalized semicircle measure \(2\sqrt{1-x^2}\,dx/\pi\) on \([-1,1]\). The exact angular reductions are
\[
 G(1)=E(1)=\frac{\pi s}{\sqrt6}
     \left\langle\frac{(1+2x/3)^{-1/2}}{1-x/\sqrt2}\right\rangle,\qquad
 H(1)=\frac{\sqrt5}{2s}
     \left\langle\frac{(1-x^2/5)^{1/2}}{1-(3-2\sqrt2)x^2}\right\rangle.
\]
The first follows by \(u=2(1+x)\) in the shifted radial E integral; the second follows from the direct H integral. Both are integrated by their exact coefficient recurrences, not by a quadrature error estimate. Odd x moments vanish and \(\langle x^{2n}\rangle=C_n/4^n\), with moment ratio \((2n+1)/(2n+4)\).

For E let \(b_0=c_0=1\), \(b_n=-(2n-1)b_{n-1}/(3n)\), \(c_n=b_n+c_{n-1}/\sqrt2\); retain the even coefficients through degree \(2m\), \(m=160\). The absolute coefficient bound \(18\cdot2^{-n/2}\) follows from the convolution of geometric majorants \(2/3\) and \(1/\sqrt2\). Thus the full omitted error after normalization is at most \(72\,2^{-m}\). For H use y=x², \(b_0=c_0=1,\ b_n=(2n-3)b_{n-1}/(10n),\ c_n=b_n+(3-2\sqrt2)c_{n-1}\); retain through y-degree \(m=80\). Since \(3-2\sqrt2<0.18<1/5\), the coefficient bound is \(10/5^n\), and the full tail is at most \(3\,5^{-m}\). All prefactors are positive. The portable k5_mixed_cycle_endpoint_certified_series.cjs uses 65-decimal directed BigInt intervals, integer-square-root enclosures, and a Machin arctangent enclosure for π with alternating-term remainder.

The resulting intervals (lower then upper endpoint) are:
- \(G(1)=E(1)\): ["3.54607099848398307490073756069573784711499876565622614218885893149","3.54607099848398307490073756069573784711499876575475494046169765974"]
- \(H(1)\): ["0.47184150375775315775997825563703599085911600269794405504076445757","0.47184150375775315775997825563703599085911600269794405511330000717"]
- Original positive angular \(F(1)=E(1)-2\pi(\sqrt2-1)\): ["0.94349042934683705779426234713335621828009418565505733796795689409","0.94349042934683705779426234713335621828009418575358613624079563894"]

A separate 512-node periodic angle quadrature in 65-digit interval arithmetic was also implemented as an independent numerical check; its discrete values lie inside the certified intervals. Its discretization error is intentionally **not** part of the proof: the tail bounds of the moment recurrence certify the endpoints. These numbers are local symmetric angular connection values, not estimates for any full shape integration.
