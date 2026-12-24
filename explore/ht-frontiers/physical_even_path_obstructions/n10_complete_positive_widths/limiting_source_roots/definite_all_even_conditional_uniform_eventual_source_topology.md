# Conditional global eventual physical-source topology from simple positive limiting roots

This general theorem uses the exact fully integrated all-even family, with fixed source parameters chosen between evaluations and all original active widths unrestricted. Let \(Q=-F\) be the audited normalized signed amplitude, \(y=1/g>0\), and \(P_r(\chi,y)=r^{-7}Q(r,r\chi,y)\), so \(\chi=\xi/r>0\). The exact joint polynomial gives
\[
 P_r(\chi,y)=\mathcal R_\infty(\chi+y)+O(r^{-1})
\]
locally uniformly including first derivatives and including the formal boundary y=0, because coefficient convergence holds in fixed finite polynomials. The known uniform positive-source no-root cone states that for a finite common M, \(P_r(\chi,y)<0\) whenever \(\chi+y\ge M\) at physical r; it is applied before doing any compact argument. This has no numerical large-r cutoff claim.

Assume \(\mathcal R_\infty(0)\ne0\) and all its **positive** roots \(\omega_1<\cdots<\omega_m\) are simple and exhaust its positive zero set. Negative or nonreal roots of this real limiting polynomial need not be simple for the theorem. Choose disjoint positive raw bands \([a_i,b_i]\) around each \(\omega_i\) and increase M beyond the last b_i. Choose bands small enough that \(\mathcal R_\infty'\) is sign-definite on each and limiting endpoint values oppose. On the remainder of the compact z-interval [0,M], the limiting polynomial is bounded away from zero. Compact C¹ convergence on the triangle \(\chi,y\ge0,\chi+y\le M\) therefore implies, for all sufficiently large integers r:

1. Every physical root lies in one of the bands \(\chi+y\in[a_i,b_i]\); none escape to larger \(\chi+y\), by the separately proved uniform cone. On each band both partial derivatives \(\partial_\chi P_r\) and \(\partial_y P_r\) have the same strict sign, matching the limiting \(\mathcal R_\infty'\). In particular any physical zero is simple as a source zero.
2. The boundary polynomial \(P_r(0,y)\) has exactly one simple zero \(y_i(r)\in(a_i,b_i)\) for each band, by strict monotonicity and opposite endpoint signs. It has no other nonnegative zero: signs away from bands follow from compact convergence and the uniform no-root cone. In particular the y=0 origin is not an extra zero.
3. For fixed physical y<a_i, the horizontal χ slice of band i has opposite endpoint signs and strict monotonicity, giving exactly one χ>0 zero. If \(a_i\le y<b_i\), its accessible χ interval begins at the excluded boundary χ=0 and ends at \(\chi=b_i-y\); it contains exactly one positive zero iff \(y<y_i(r)\). At equality the only band zero is on χ=0 and is excluded. For y≥b_i the band has no accessible positive zero. Thus the **global all-g eventual source-root count** is
\[
 \#\{\text{positive physical ξ roots at fixed g}\}
 =\#\{i: 1/g<y_i(r)\}.
\]
No additional source roots of smaller than r scale or of faster scale can escape these conclusions; such sequences would have to lie within the same monotone band or violate the cone/compact sign control.

The transition scales \(g_i(r)=1/y_i(r)\to1/\omega_i\) are simple entries through the ξ=0 boundary, not collisions in the physical positive domain. Every positive branch on its entire large-r domain increases with g, because the two partial derivative signs agree; more precisely its derivative is \(r g^{-2}(\partial_yP_r/\partial_\chi P_r)>0\). This global argument includes arbitrarily large g (y→0) through the compact boundary, and arbitrarily small g through the uniform no-root cone. It does not require treating g=∞ as a physical fixed source.

Using the separately established next-order expansion at χ=0, if \(B_i=[\mathcal S_\infty(\omega_i)+\omega_i^2\mathcal R_\infty''(\omega_i)/12]/\mathcal R_\infty'(\omega_i)\) then the simple limiting implicit law additionally gives \(y_i(r)=\omega_i-B_i/r+O(r^{-2})\), \(g_i(r)=\omega_i^{-1}+B_i/(r\omega_i^2)+O(r^{-2})\); those correction constants are not assumed numerically known.

This note is conditional on a certified **exhaustive** positive-root isolation. Independent strict signs at raw z=0,1,∞ establish at least two distinct odd-multiplicity positive limiting roots, **not** the hypotheses above by themselves. Once an exact root proof supplies the number m, the result applies verbatim, whether m=2 or another count.
