# Longest-chord geometry controls the integrated tangent even angular log

Canonical mixed \(K_5\), true moved **even angular logarithmic multiplier** only:
\(C_{\rm e}(d)=2Q(-\sinh^2(d/2))/\pi\). For two fixed Euclidean tangent sections \(U,V\subset\mathbb R^2\), consider
\[
 {\cal L}_{U,V}(\delta)
 =\int_{U\times V} C_{\rm e}(\delta|X-Y|)\,dX\,dY .
\]
This is not the angular finite part, not hyperbolic geometry expansion, and not the complete physical period.

## Longest-chord Hessian and hypotheses

Let \(D=\max_{X\in U,Y\in V}|X-Y|>0\) for compact smooth strictly convex sections with positive curvature in neighborhoods of the maximizing endpoints. Let \(M\subset\partial U\times\partial V\) be the maximizing locus. Assume the distance deficit restricted to the two boundaries is Morse–Bott along \(M\): \(M\) is a compact smooth submanifold of dimension \(m=0\) or \(m=1\), and the Hessian is positive definite on its normal bundle within the product boundary. In the \(m=0\) case this means finitely many isolated nondegenerate maximizers. The formulas extend by summing components with the largest dimension if both types occur, but only the pure dimensions are used below.

At a maximizing pair the outward normals are respectively \(e,-e\), where the chord is \(D e\). In common tangential directions, boundary arclength coordinates \(p,q\) give
\[
 D-|X(p)-Y(q)|=\frac12(p,q)H(p,q)^T+O((|p|+|q|)^3),
 \qquad
 H=\begin{pmatrix}
 \kappa_U-D^{-1} & D^{-1}\\ D^{-1}&\kappa_V-D^{-1}
 \end{pmatrix}.
\]
Indeed the normal Taylor terms of the endpoints are
\(-\kappa_U p^2e/2,+\kappa_V q^2e/2\), while the squared tangential chord change is \((p-q)^2\). Reversing one tangential orientation only changes the sign of the off-diagonal entries, hence not the eigenvalues. If both curvatures are positive, the isolated condition here is exactly \(D>\kappa_U^{-1}+\kappa_V^{-1}\). Let \(H_\perp\) be its normal positive form along \(M\) with the product arclength metric, and put
\[
 \beta=3-\frac m2,\qquad S=\int_M(\det H_\perp)^{-1/2}\,d{\rm vol}_M .
\]
For \(m=0\), \(S\) means the sum at all isolated maximizers.

## Universal longest-chord moment

The exact large-degree distance moment satisfies
\[
 M_n=\int_{U\times V}|X-Y|^n\,dX\,dY
 \sim D^n (D/n)^\beta(2\pi)^{(2-m)/2} S .
\]
A proof also gives the local volume density useful for the singularity below. Put inward normal coordinates \(x,y\ge0\) on the two interiors. The full deficit \(h=D-|X-Y|\) has derivatives \(1\) in both inward directions at the maximizing pair. In a uniform small neighborhood, change these variables successively to smooth positive coordinates \(\bar x,\bar y\) in which \(h=\phi(p,q)+\bar x+\bar y\): for example subtract the deficit computed with the first inward coordinate set to zero and then subtract that with both set to zero. The two Jacobian factors tend to one on \(M\). The Morse–Bott normal coordinates write \(\phi=|v|^2/2\), with area Jacobian \((\det H_\perp)^{-1/2}\) on \(M\). The resulting local smooth density yields, after scaling \(\bar x,\bar y\) by \(h\) and the \(2-m\) normal tangent variables \(v\) by \(h^{1/2}\), the pushforward density of the deficit
\[
 \frac{(2\pi)^{(2-m)/2}S}{\Gamma(\beta)}
 h^{\beta-1}\big(1+O(h^{1/2})\big).
\]
One can check the coefficient by the elementary Gaussian and two exponential integrals: the Laplace integral of the leading density is exactly \((2\pi)^{(2-m)/2}S\,u^{-\beta}\). More explicitly, the derivative in \(h\) of the local simplex/radial integral is obtained by setting \(\bar y=h-\phi-\bar x\), and the remaining scaled domain is fixed. A partition of unity near compact \(M\) reproduces its full product-arclength measure. Away from this neighborhood the deficit is bounded below, so its contribution to \(M_n\) is exponentially smaller. The leading density and the change of scale \(h\sim D/n\) prove the stated moment.

## Sharp angular radius and explicitly different cusp types

For \(n=2j\) the coefficient of the disk-independent bare angular multiplier obeys
\[
 c_n\sim(-1)^{j+1}\pi\,\pi^{-n}n^{-3},
\]
from the two closest complex angular germs \(+(\pi/4)(1-d/(\pm i\pi))^2\log(1-d/(\pm i\pi))\).
The integrated coefficient is exactly \(c_nM_n\) by uniform convergence near zero. Consequently
\[
 [\delta^n]{\cal L}_{U,V}
 \sim (-1)^{j+1}\pi(2\pi)^{(2-m)/2}D^\beta S
     (D/\pi)^n n^{-(6-m/2)},\qquad n=2j,
\]
with odd coefficients zero. In particular the radius is exactly \(\pi/D\); the asymptotic is nonzero in either Morse–Bott geometry.

The corresponding incoming-axis singularities at \(\delta=(i\pi/D)(1-z)\), \(z\downarrow0\), can be read directly. In the angular germ put \(s=1-\delta |X-Y|/(i\pi)=z+(1-z)h/D\). The fifth derivative of \(s^2\log s\) is \(4(1-h/D)^5/s^3\). Use the deficit density above; the angular log amplitude contributes \(\pi/4\). For \(m=0\) the endpoint produces a logarithm and yields, after a regular Taylor polynomial of order four, the leading term
\[
 -\frac{\pi^2 D^3 S}{120}\,z^5\log z.
\]
In detail the fifth derivative has term \(\pi^2D^3S\log(1/z)\) with a bounded residual. For \(m=1\), substitute \(h=D z v\), so its fifth derivative uses
\(\int_0^\infty v^{3/2}(1+v)^{-3}dv=3\pi/8\). The leading cusp after the regular degree-four part is
\[
 \frac{16\sqrt2\,\pi^2 D^{5/2}S}{945}\,z^{9/2}.
\]
The density error \(O(h^{1/2})\) gives respectively a bounded or at worst logarithmic fifth-derivative error; higher angular germs and the region away from largest chords are less singular. This yields the stated incoming-axis leading terms by integration. Thus the continuum of maximizing disk chords softens the shape-integrated exponent differently from an isolated smooth maximum.

For disks of radii \(a,b\), \(D=a+b\), the maximum locus has arclength \(2\pi\sqrt{a^2+b^2}\). The positive Hessian eigenvalue is its trace \((a^2+b^2)/(abD)\), giving \(S=2\pi\sqrt{abD}\), in exact agreement with the independent disk-overlap \(9/2\) cusp. In contrast, identical ellipses with unequal axes have two ordered major-axis maximizing pairs; at both, if the semiaxes are \(a_0>b_0\), \(D=2a_0\) and both curvature radii are \(b_0^2/a_0\), so the isolated Hessian is nondegenerate.

Strict convexity plus smoothness alone is insufficient to assert either exponent. For example take identical centrally symmetric ovals of smooth support function \(1-\epsilon\sin^4\theta\), with \(\epsilon>0\) small so \(h+h''>0\). Their largest width is \(2\), at isolated opposite support directions with \(h''=0\); the two curvature radii there are each one. Their isolated longest pairs therefore have \(D=\kappa_U^{-1}+\kappa_V^{-1}\) and singular \(H\), despite strict convexity and positive curvature. This example is deliberately outside the two Morse–Bott hypotheses, and no exponent for other degenerate shapes is asserted.

