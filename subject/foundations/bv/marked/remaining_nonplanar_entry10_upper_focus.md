# Entry 10 upper focus: reflection, exact leading coefficient, and certified local Taylor integration

Use [the entry-10 four-variable chart](remaining_nonplanar_entry10_four_variable.md) and [the lower-focus Taylor note](remaining_nonplanar_entry10_lower_focus.md). This treats full balls about \(v=p\) with \(u\) bounded away from both foci. It makes no assertion about the joint-focus or outer regions and does not certify the sign of the complete amplitude.

Put \(w=rn=p-v\), for real unit \(n,p\). The outgoing first-center star identity in the inherited orientation is
\[
S_0(p-w;p)=S_0(w;p),\qquad
S_1(p-w;p)=z_p S_0(w;p)-S_1(w;p).
\]
In the first-center quadratic numerator \(A(y-v)By\), the substitution \(y=p-y'\) flips both linear factors: \(Bp=0\), and \(y-v=w-y'\). It exchanges the two focus radii, which are scalar factors. The linear holomorphic weight becomes \(z_p-z_{y'}\), establishing both signs without separately changing the edge order. The sibling replay checks this directly against both original perimeter formulas, including the visibly sign-sensitive nonzero leading cases.

Let \(b,P\) and \(B\) have their lower-focus definitions. Its analytic formula for the unweighted star is
\[
r(S_0(rn;p))_A =
-\frac{A\cdot B-(rAn-Ap)r(Bn)(1/(bP)+1/b^2)-(An)(Bn)(1+r/P)}{bP}.
\]
At \(r=0\) its spherical mean is \(-LB/3\). Since \(F(p)=Lp\) and \(rS_1(rn;p)\to0\), the mean upper-focus limit is
\[
\left\langle\lim_{r\to0}rV(p-rn;p)\right\rangle_n
=-\frac{z_p}{3}\det(LB,Lp)
=-\frac{4}{3}z_p\bar z_p^{\,2}.
\]
Here \(LB=((Lp)_1,0)\) from the isotropy of the transverse row, and \((Lp)_1=-2\bar z_p\). This is generally nonzero, unlike the lower-focus sphere coefficient. Thus the sphere mean of
\[
G(r)=r\, H(u,p-rn,p)/|u-p+rn|
\]
at zero is explicitly \(-\tfrac43|z_p|^4 z_u(z_u+z_p)U(u;p)(u_{\mathrm{top}}-p_{\mathrm{top}})/|u-p|\). Multiplication by the local radial measure \(r\,dr\) yields the leading full-ball coefficient with factor \(\epsilon^2/2\). Subsequent simultaneous orientation moments are distinct from the local \(n\)-sphere average already taken.

For complex \(r\) take \(\sigma(u)=\min(1/4,|u-p|/4)\). As in the lower-focus note, \(|r S_0(rn;p)|\le65\) componentwise (use the numerator bound \(145/3\) and \(1/|bP|\le4/3\)), and \(|S_1(rn;p)|\le340\). Thus the reflected \(|r S_1(p-rn;p)|\le150\) per component. The two components of \(L(p-rn)\) are bounded by \(5/4\) and \(5/2\), and \(1/|p-rn|^3\) in its analytic continuation has modulus at most \(64/27\). Consequently \(|r V|\le4000/3\). The continued normal ratio has modulus at most \(5/3\), as in the lower chart with \(|u|\) replaced by \(|u-p|\). We obtain the simple bound
\[
|G(r)|\le M_+(u,p)=2223|u|(|u|+5/4)|U(u;p)| .
\]
For full balls of radii \(\epsilon(u)\le\sigma(u)/2\) and \(u\) in a bounded separated set \(\mathcal A\), integrate its Taylor polynomial through order \(k\) with radial measure \(r\,dr\) and the sphere measure exactly. The absolute error in the normalized affine amplitude is at most
\[
\frac1{128\pi}\int_\mathcal A d^3u\;
\langle M_+(u,p)\rangle
\frac{\epsilon(u)^2}{(k+3)(1-\epsilon(u)/\sigma(u))}
\left(\frac{\epsilon(u)}{\sigma(u)}\right)^{k+1}.
\]
This follows by Cauchy coefficient bounds and termwise integration on the local ball. Each Taylor coefficient is polynomial in \(n\) and needs only rational spherical moments. After its nonzero leading moment is included, the upper-focus error is \(O(\epsilon^3)\) at \(k=0\) rather than \(O(\epsilon^2)\) from discarding the ball, or geometrically decreasing in \(k\) at fixed fractional radius.

The analytic limits and the two reflection signs, not the global amplitude, are replayed against the separate original star routines. The paired focal regions \(u\approx0,v\approx0\) and \(u\approx p,v\approx p\) cannot be made to satisfy a uniform fixed-radius Taylor condition with this argument. They require a separate joint scale, as do any certification of the outer tail and of the full amplitude sign.

[Root-replayed analytic formula and independent original-star comparison](remaining_nonplanar_entry10_upper_focus.py).
