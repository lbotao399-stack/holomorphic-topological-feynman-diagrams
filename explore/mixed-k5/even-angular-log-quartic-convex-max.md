# Strictly convex smooth tangent oval with isolated quartic chord maximum

This supplements the Morse–Bott result by showing that strict convexity, smoothness and strictly positive curvature do not force either its generic isolated exponent or its disk exponent. It concerns the true moved even angular log multiplier integrated over two identical Euclidean tangent sections only.

Let the centrally symmetric strictly convex oval \(K_\epsilon\) have support function
\[
 h(\theta)=1-\epsilon\sin^4\theta
\]
for fixed sufficiently small \(\epsilon>0\). The radius of curvature \(h+h''\) is uniformly positive when \(\epsilon\) is small, and the usual support parametrization is \(X(\theta)=h(\theta)e_\theta+h'(\theta)\tau_\theta\). All points have norm at most one: take the point's own direction in the support inequality. Equality can occur only at support directions where \(h=1\), i.e. at the two opposite points \(\pm e_1\). Therefore the maximum distance between \(K_\epsilon\) and itself is \(D=2\), with just two ordered maximizing pairs. Both curvature radii are one there, so the quadratic chord Hessian has rank one, despite the maximum locus being isolated.

For the pair near \((e_1,-e_1)\), write the boundary angles for the first point and the negative of the second point as \(p+q,p-q\). The boundary distance is the norm of \(X(p+q)+X(p-q)\), and is even in \(q\). At \(q=0\) its deficit is
\[
 2-2\sqrt{h(p)^2+h'(p)^2}=2\epsilon p^4+O(p^6).
\]
At \(p=0\), symmetry and \(h=1+O(q^4)\), \(h'=O(q^3)\) give deficit \(q^2+O(q^4)\). More exactly, smoothness and \(q\)-evenness imply
\[
 h_{\rm def}(p,q)=p^4(2\epsilon+O(p^2))
                  +q^2(1+O(|p|+|q|))
\]
with both factors positive near the maximizing pair. Hence a smooth local change \(P=p[2\epsilon+O(p^2)]^{1/4}\), \(Q=q[1+O(|p|+|q|)]^{1/2}\) sends the boundary deficit to \(P^4+Q^2\). Add the two inward normal variables in the same way as the prior Morse proof: their derivatives are one and absorb off-boundary changes into positive variables \(x,y\), so the exact local deficit is \(x+y+P^4+Q^2\). The boundary coordinate Jacobian before these last changes has absolute value two at the maximum (from the angles \(p\pm q\), with unit curvature radius); after the changes the measure's leading Jacobian is \(2(2\epsilon)^{-1/4}\).

It follows by Laplace scaling (or the exact sublevel density) that the distance moment over both ordered maxima is
\[
 M_n(K_\epsilon,K_\epsilon)
 \sim 2\sqrt{\pi}\,\Gamma(1/4)(2\epsilon)^{-1/4}
       D^n(D/n)^{11/4}.
\]
Indeed each inward half-line contributes \(D/n\), the Gaussian contributes
\(\sqrt\pi(D/n)^{1/2}\), and the quartic normal contributes
\(\Gamma(1/4)(D/n)^{1/4}/2\) before the displayed Jacobian; finally sum two ordered maxima. Smooth cutoffs and the positive gap away from the maximizing pairs justify the scaling.

Consequently the integrated even angular coefficients at \(n=2j\) obey
\[
 [\delta^n]{\cal L}_{K_\epsilon,K_\epsilon}
 \sim (-1)^{j+1}\,2\pi^{3/2}\Gamma(1/4)(2\epsilon)^{-1/4} D^{11/4}
          (D/\pi)^n\,n^{-23/4},
\]
with sharp radius \(\pi/D=\pi/2\). The incoming-axis singularity has exponent \(19/4\), distinct from both prior cases. To see it directly, the deficit density in the exact local coordinates has leading positive constant times \(h^{7/4}\) (scale the two half-lines, quadratic and quartic variables; differentiating sublevel volume lowers the exponent by one), with relative \(O(h^{1/4})\). The fifth derivative of the angular \(s^2\log s\) germ integrated against this density has nonzero leading \(z^{-1/4}\), since \(\int_0^\infty v^{7/4}(1+v)^{-3}dv={\rm B}(11/4,1/4)\), in \(z=1-\delta/(i\pi/D)\downarrow0\). The density error produces at worst a logarithmic derivative remainder, and integrating back five times gives a leading \(z^{19/4}\) cusp after regular terms. No full-period or curved-geometry conclusion follows.

