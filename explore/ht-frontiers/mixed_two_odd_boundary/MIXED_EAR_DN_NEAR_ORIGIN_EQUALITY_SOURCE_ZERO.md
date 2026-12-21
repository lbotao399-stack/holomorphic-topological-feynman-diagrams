# A unique equality-source zero, distinct from the small-ratio tuner

For the original compensated equal-chord DN labels, each sufficiently near-origin smooth nonnegative even derivative profile has a unique **simple** equality-source root \(a_{\rm eq}\) in the eligible physical magnitude bracket \(0<a_{\rm eq}<2\), in fact \(14/25<a_{\rm eq}<3/4\) by the additional complete signed kernel checks below. Here \(a=-\gamma\) and \(F=1+a(m-1/2)\) is fixed during an observation-ratio scan. This equality source is distinct from the unique linear-cusp tuner near \(a_0\in(489/1000,4891/10000)\). If the reflected source is admitted (both signs \(-2<a<2\) retain positive physical \(F\)), the other equality-source root is exactly \(-a_{\rm eq}\). Within the physical source range the equality value is positive for \(|a|<a_{\rm eq}\) and negative for \(a_{\rm eq}<|a|<2\). The formal endpoints \(|a|=2\) are used only for the continuous polynomial bound. No claim is made about algebraic roots or signs outside \(|a|\le2\), or about observed-ratio zero counts at a fixed source.

## Exact polynomial class and endpoint certificate

At observation ratio \(w=1\), the plus derivative mean is 1, independent of the reflected angular split, while the minus derivative uses means \(1-2\theta\) and its negative. The smoothed derivative is even, and the angular variance is unchanged by reflection, so their source factor pairs \(F_\theta^4+F_{1-\theta}^4\), an even degree-four polynomial in \(a\). The plus physical primitive is absent exactly; the minus primitive is odd under the same reflection and contributes \(a(F_\theta^3-F_{1-\theta}^3)\), again even of degree at most four. The original normalized shape is independent of \(a\). Therefore the entire physical equality response is
\[
xF(1;a)=I_0+a^2 I_2+a^4 I_4
\]
for any such fixed smooth even derivative/odd primitive profile. Absolute equality integrability on the closed source range follows from the same old-shape and smoothed marker bounds, so this is not only a formal expansion or a pointwise angular parity statement.

For the actual positive-width zero-threshold kernel, three directed checks based on [the equality Laplace formula](MIXED_EAR_DN_ZERO_SHELL_EQUALITY_LAPLACE_EAR.md) give normalized signs
\[
I_{\rm dimless}(0)>.21762,\qquad
I_{\rm dimless}(13/25)>.00272,\qquad
I_{\rm dimless}(2)<-1.83157.
\]
The common physical normalization is \(xF=(5/(96\pi))I_{\rm dimless}\). Standalone replays:
- MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_ZERO_REPLAY.js
- MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_MID_REPLAY.js
- MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_TWO_REPLAY.js

The midpoint check uses the full angular/tail comparison of [the positive equality proof](MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_POSITIVE.md), with its ear-positive threshold extended to 2. The endpoint checks use the signed active-minus-mixed panel integration of [the finite-ratio comparison](MIXED_EAR_DN_NEAR_ORIGIN_FOUR_FIFTHS_NEGATIVE.md) specialized to \(w=1\), and handle the omitted Laplace head \(0<t<25/256\) by [the exact active inverse-fifth dominance](MIXED_EAR_DN_NATIVE_SHAPE_SMALL_LAPLACE_DOMINANCE.md). In that head the ear is positive for \(a=0\) and negative for \(a=2\), as verified by its monotonicity and sign at the joining boundary (for \(a=0\), the primitive is zero identically); thus omitting it is a lower and upper operation respectively. The far Laplace tail is included analytically. These are complete signed bounds, not dominance assumptions about the whole old Wick shape.

The signs transfer uniformly to sufficiently near-origin finite smooth profiles by the same positive-width shell continuity proof as the near-origin equality theorem. In \(x=a^2\) the response is a polynomial of degree at most two with opposite signs at 0 and 4. Consequently there is exactly one simple zero in \(0<x<4\): two distinct simple zeros would leave the endpoint signs the same, and a double zero would not change sign. The sharper two-sided source bracket follows from the additional check below. This use of the degree does not bound zeros outside the verified physical interval.

## Actual observation crossing at the equality-source root

Freeze the chosen profile and the particular source \(a=+a_{\rm eq}\) (or \(-a_{\rm eq}\) if admitted); there is no retuning along \(w\). For sufficiently near-origin nonzero nonnegative derivative, its odd primitive obeys \(h(1)=\int_0^1 H(p)\,dp>0\). The original [equality cusp proof](MIXED_EAR_DN_EQUAL_RATIO_NONANALYTIC_PHYSICAL_CUSP.md), with its bounded smooth marker transfer, gives the exact coefficient
\[
A_{\log}=\frac{5a}{192}\,h(1)(1+a^2/4)\ne0
\]
of \((w-1)\log(1/|w-1|)\) in \(xF(w)-xF(1)\). The proof extends to either sign of \(a\) with the physical orientation fixed: the plus primitive supplies the same signed factor \(a\), and the old-shape/radial domination does not depend on its sign. At the equality-source root \(xF(1)=0\) exactly, and the logarithmic term strictly dominates every \(O(|w-1|)\) piece. Thus the actual observation curve is negative immediately below equality and positive immediately above it at \(a=+a_{\rm eq}\) (negative physical \(\gamma\)); the reflected source gives the opposite orientation. This local sign-changing zero at equality is not a claim of global uniqueness in \(w\).


## Sharper bracket \((14/25,3/4)\) with both signed Laplace sectors retained

Additional standalone scripts:
- `node MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_LOWER56_REPLAY.js` gives normalized lower \(>.00165\) at exact \(a=14/25\) (asserts \(>.0016\)).
- `node MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_UPPER75_REPLAY.js` gives normalized upper \(<-.06615\) at exact \(a=3/4\) (asserts \(<-.06\)).

The lower check keeps the full active integral from zero and the full signed mixed body through \(\lambda=4096\), rather than dropping the useful negative-ear mixed sector. On the omitted mixed head \(0<t\le T=25/256\), the ear is still negative and \(-M_5\le(729/2048)E(t+v)^{-5}\); [the native small-Laplace bound](MIXED_EAR_DN_NATIVE_SHAPE_SMALL_LAPLACE_DOMINANCE.md) gives \(E(t+v)^{-5}\le(7/150)t^{-3}+(21\pi/1024)t^{-5/2}\). This bounds the normalized adverse head by below .003153. Both shape tails are truncated at the same place; using \(|S_1(b)|\le6\sqrt b\) gives the complete **difference** \(A_5-M_5\) in modulus at most \(6\Gamma(11/2)t^{-11/2}/24<15t^{-11/2}\). The shape bound uses the pin deficit upper \(4\sqrt b\) plus \(e^{-2b}(\cosh(2b)-1)=\tfrac12(1-e^{-2b})^2\le2b^2\) for \(b\le1\), and the trivial absolute bound 2 for \(b\ge1\). Since \(E^+<20\) at this source and is already positive in that tail, the whole omitted signed tail costs at most \(200/4096^{3/2}\), not the less efficient separate-channel bound. The head and tail corrections are independent.

For the negative check at \(a=3/4\), the head is strictly negative in the ear; the same small-Laplace lemma bounds \(A_5-M_5\) below by the positive part of the exact active transform minus the analytic mixed upper. Integrate this **actual lower magnitude** on the head to sharpen the full upper response. The remaining tail costs at most \(46/16384\), since \(E^+\le2\pi(11/8)^4<23\) and the two scalar phases are bounded by \(t^{-5}\) each. For the formal endpoint \(a=2\) in the earlier checker, use the larger source-safe tail \(256/16384\) (rather than the small-source version); its sign remains strongly negative.

Both sharper signs transfer to sufficiently near-origin finite profiles exactly as the previous endpoints. The strict root sign inside the eligible bracket and the fixed-source log-cusp orientation are unchanged.

A fresh independent directed run passed all four signed source checks: formal endpoint 0 lower 0.217627…, formal endpoint 2 upper −1.831573…, and the tighter two-sided physical source bracket 14/25 to 3/4. Source values are varied between fixed-parameter equality integrals, never inside the observation-ratio crossing proof.
