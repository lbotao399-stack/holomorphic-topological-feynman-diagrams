# A real-derivative heat-mark contact on the mixed triangle

This illustrates a boundary of [decorated polygon vanishing](decorated_polygon_contacts.md).
Use the same oriented \((H,T)=(1,1)\) triangle as
[the normalized position calculation](worldline_walls.md#triangle-in-real-orientation).
Its marked edge has displacement \(x=(z_x,u_x)\), and the others
have \(y=(z_y,u_y)\) and \(x-y\); times are \((a,ba,ca)\)
with **fixed** \(b,c>0\). We differentiate **only the selected
heat kernel** with respect to \(u_x\), leaving both unmarked
propagators as they are. This is not the derivative of the total
graph amplitude and not a calculation of the sum over marked
positions, gauge weights or counterterms.

Put \(J=u_y\bar z_x-u_x\bar z_y\). In the orientation of the
preceding note the distribution being studied has scalar density
\[
 D_a=\frac{\pi^{5/2}}2\,\partial_{u_x}G_a^{(3)}(x)
                         R_{ba}(|y|)R_{ca}(|x-y|)J .
\]
In these conventions,
\[
 \boxed{\displaystyle
 D_a +\frac{4\pi^3}{3\sqrt{1+b+c}}\,a^{-1/2}\,
                   \partial_{z_y}\delta_{x=y=0}
 \ \longrightarrow\
 \frac{\pi^{5/2}}2\,\delta_{x=0}\,
                         \operatorname{fp}\frac{\bar z_y}{|y|^6}.}
 \tag{1}
\]
Here \(\partial_{z_y}\) is the usual complex derivative on
distributions, and the fixed finite-part convention is
\[
 \left\langle\operatorname{fp}\frac{\bar z}{|y|^6},f\right\rangle
 =\lim_{\epsilon\downarrow0}\left[
       \int_{|y|>\epsilon}\frac{\bar z}{|y|^6}f(y)\,d^3y
       -\frac{8\pi}{3\epsilon}\,\partial_z f(0)\right].
 \tag{2}
\]
The angular integrals of the constant, quadratic, and all other
linear terms vanish. In particular the unsubtracted distribution
diverges even on a compact test with first jet \(z_y\).
The limit (1) requires both the total-diagonal subtraction and a
nonzero finite contact on the marked-pair diagonal.

## Normalization and exact divergent coefficient

Use the Gaussian test \(z_y e^{-|x|^2-|y|^2}\).
For a centered Gaussian pairing with the same \(2\times2\) covariance
\(C\) on each real coordinate plane \((x_l,y_l)\),
\[
 \mathbb E[u_x J z_y]=-2\det C,\qquad
 \mathbb E[u_x J z_x]=0,\qquad
 \mathbb E[|J|^2]=4\det C .
\]
The mark derivative contributes \(-u_x/(2a)\).
Using the independent Schwinger representation
\[
 R_t(r)=\frac2{\sqrt\pi}\int_0^{1/(4t)}
                  \sqrt w\,e^{-w r^2}\,dw ,
\]
the tested derivative amplitude is \(1/(4a)\) times the
positive \(|J|^2e^{-|x|^2-|y|^2}\) Gaussian pairing with the
undifferentiated marked-triangle scalar density after removing
its numerator \(J\). In explicit form it is
\(\pi^3 a^{-1/2}J_{b,c}(4a)\), with
\[
 J_{b,c}(A)=\int_0^{1/b}\!\!\int_0^{1/c}
 \frac{\sqrt{UV}\,dV\,dU}
 {[(1+A)(A+U+V)+V(A+U)]^{5/2}} .
 \tag{3}
\]
For clarity the Gaussian determinant calculation is as follows.
At original Schwinger parameters \(u,v\), the per-coordinate
precision matrix is
\[
 M=\begin{pmatrix}1+(4a)^{-1}+v&-v\\-v&1+u+v\end{pmatrix},
 \qquad C=M^{-1}/2 .
\]
The ordinary Gaussian volume is \(\pi^3/(\det M)^{3/2}\).
The factor \(-1/(2a)\) times the first Wick value above supplies
\(1/(4a\det M)\). Inserting the normalized marked Gaussian and
both Schwinger factors, then putting \(U=4au,V=4av\), gives (3).

Both sharp terms of (3) can be obtained explicitly:
\[
 J_{b,c}(0)=\frac4{3\sqrt{1+b+c}},\qquad
 \lim_{A\downarrow0}\frac{J_{b,c}(A)-J_{b,c}(0)}{\sqrt A}
       =-\frac{2\pi}{3}.
 \tag{4}
\]
For the first, at fixed \(U\) substitute \(V=v^2\) and use
\(\frac{d}{dv}[v^3/(U+(1+U)v^2)^{3/2}]
=3U v^2/(U+(1+U)v^2)^{5/2}\), then substitute \(U=u^2\)
in the remaining elementary integral.
For the second, subtract the two integrands and rescale
\(U=A u,V=A v\).
On the rescaled rectangle \(A(u+v)\) is uniformly bounded.
Writing \(s=u+v\), the absolute difference of denominators,
after taking the inverse powers, is bounded by
\(C s^{-5/2}\) for \(s\le1\) and \(C s^{-7/2}\) for \(s\ge1\).
Together with \(\sqrt{uv}\,du\,dv\) this gives integrable
radial bounds \(Cs^{-1/2}\) and \(Cs^{-3/2}\).
Dominated convergence leaves
\[
 \frac{\pi}{8}\int_0^\infty
              s^2[(1+s)^{-5/2}-s^{-5/2}]\,ds=-\frac{2\pi}{3}.
\]
Thus the tested amplitude is the first coefficient in (1) times
\(a^{-1/2}\), followed by the finite value \(-4\pi^4/3\).
The right side of (1) on the same test is exactly this value:
the angular average is \(8\pi/3\) and
\(\operatorname{fp}\int_0^\infty e^{-r^2}r^{-2}dr=-\sqrt\pi\).

## Distributional limit beyond the calibration test

Subtract the Taylor polynomial through degree two at the full
collision from a test, using the invariant Gaussian bump (with
the compensating Taylor coefficients so the remainder has order
at least three). Simultaneous complex rotation and reflection of
the real coordinates remove every monomial of degree at most two
except \(z_x,z_y\): the real-derivative density has one unit of
negative complex rotation weight and is even under real reflection.
The \(z_x\) test is identically zero by the other Wick identity.
The \(z_y\) test is exactly the calibration (3)–(4).

On a test remainder \(\varphi=O((|x|+|y|)^3)\), use a smooth
cutoff distinguishing \(|y|\lesssim|x|\) from \(|y|\gtrsim|x|\),
with the far cutoff chosen so \(|x-y|\gtrsim|y|\).
The near region of the original expression has
\(\int_{|y|\lesssim |x|}|y|^{-2}|x-y|^{-2}\,d^3y
=O(|x|^{-1})\); the test and differentiated Gaussian give
\(O(\sqrt a)\) there. In the far region integrate the real marked
derivative by parts in \(x\). When it hits \(J\) the contribution
is \(+\bar z_y\), and after \(x=\sqrt a\,X\) dominated convergence
gives the ordinary integral against the right side of (1) on
this remainder. Its small-\(y\) bound is \(C|y|^{-2}\).
When it hits the test, cutoff, or \(R_{ca}\), the cancellation
\(J=O(|x||y|)\) yields \(C|x||y|^{-3}\) near zero,
which integrates to \(O(\sqrt a(1+|\log a|))\).
All large-coordinate contributions are controlled by the compact
test or Gaussian tail. This proves (1) on every compact smooth
test. In particular replacing the Gaussian test by a compact
one with its same first jet does not change the divergence.

## Checks

Run `python subject/foundations/bv/marked/verify_real_triangle_contact.py`.
The replay checks the Wick first moments over rational covariances.
It integrates (3) after the first radial integral in closed form,
then confirms both asymptotic terms for three aspect ratios using
independent high-precision quadrature, and checks the finite-part
calibration directly. The estimates, not the quadrature, establish
the distributional limit and the signs in (1).
