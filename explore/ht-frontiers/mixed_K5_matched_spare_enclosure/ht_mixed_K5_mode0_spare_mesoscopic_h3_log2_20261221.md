# Exact negative mesoscopic h³ log² coefficient: scope and physical limitation

Canonical fixed mixed K5 2244343341, actual moving projected mode
zero, ordinary xy/xu and half yu. This identifies an exact
coefficient in an explicitly matched positive-measure family
of retained near-anchor shapes after subtracting their own
leading physical density. It does not identify the next term
of the entire spare tail. At the stage of this restricted argument the available global
remainder bound \(O(h^{8/3}(1+\log(1/h)))\) does not establish
that the omitted regions cannot add another term at this order.

Fix \(0<a<b<c<d<1\), and angular cutoffs \(Z,Z',W>0\).
At spare height r, restrict both retained sites to aim toward
anchor3, with larger and smaller heights respectively
\[
 v\in[r^b,r^a],\quad s\in[r^d,r^c],\qquad
 \theta_{\rm small}=\pi+s z,\ |z|\le Z,\quad
 \theta_{\rm large}=\pi+v z',\ |z'|\le Z',\quad
 \theta_u=\pi+rw,\ |w|\le W.
\]
Treat both ordered possibilities (small x or small y) separately.
The present statement uses fixed angular cutoffs while taking the
radial limit; unbounded angular cuts are considered only as a
separate subsequent iterated limit.

Subtract on this exact r-dependent region the leading measure
\[
 8\pi\sqrt\pi\,dr\ e^{-h_{xy}}d\nu(x)d\nu(y)\,
                 \frac{2\,dw}{\pi(1+w^2)^2},
 \qquad d\nu=(2/\pi)(P_0P_3)^{3/2}P_5dA.
\]
Here the retained measures and \(h_{xy}\) are left exact, and
the same h-dependent subset is used on both sides. This is
not subtraction of the unrestricted scalar \(8\pi\sqrt\pi B h\)
on that subset. It is its pointwise density representative in
the main spare angular chart, with its own truncated angle
probability.

## Uniform local convergence on the logarithmic rectangles

Set \(\lambda=r/s,\ \mu=s/v\), both tending uniformly to zero.
For a retained site of height b0 (s or v) and rescaled angle z0
define the exact two-site scaled denominator
\[
 A_{b_0}(\ell,z_0,w)=
 2[1-\sqrt{1-b_0^2}\sqrt{1-b_0^2\ell^2}
                  \cos(b_0 z_0-b_0\ell w)]/b_0^2 .
\]
For \(\ell=r/b_0\), the exact \(H=\cosh h_{iu}\) is
\(A_{b_0}/(2\ell)\); \(rP_3(i)=\ell/A_{b_0}(0)\). Thus the
distance ratio to its own leading term is exactly
\[
 \frac{e^{-h_{iu}}}{rP_3(i)}
 =\frac{2 A_{b_0}(0)}{A_{b_0}(\ell)+
               \sqrt{A_{b_0}(\ell)^2-4\ell^2}} .
\]
At b0=0 the analytic denominator is
\(1+z_0^2-2\ell z_0w+\ell^2(1+w^2)\); the removable
b0 expression follows by the convergent square-root and cosine
power series on fixed compact cuts. These ratios are analytic
on a common complex \(\ell\)-disk, uniformly for the fixed
angular cuts and small b0, and equal exactly 1 at \(\ell=0\).
Indeed \(A_{b_0}(0)\) stays positive bounded below and
the radicand near zero is separated from zero, uniformly by
compactness. Use the principal positive branch there.

The spare profile ratio to the leading chart is analytic in r
for fixed w, and tends exactly to one at r=0, by the explicit
even factor E and the P5 factor in the main angular proof.
Under \((\lambda,w)\mapsto(-\lambda,-w)\) both transfer ratios
and spare profile ratios are invariant; factors m and \(J_0\)
are invariant too, because \(m=e^{-2h_{yu}}\) contains r²
times analytic geometric corrections with the same symmetry.
After averaging w with -w the whole normalized ratio has no
linear error. Uniform Taylor on a smaller disk writes it as
\(1+\lambda^2 C(s,v,\mu;z,z',w)+O(\lambda^4)\).
The large site only has \(\ell=\lambda\mu\), so its own
quadratic coefficient and cross with the small site vanish
in the limit \(\mu\to0\); the spare's own ratio has
\(r=s\lambda\), so its coefficients likewise vanish.
These power-series comparisons are uniform on each fixed
angular cut, not assumed when the cuts later tend to infinity.

The small site's limiting \(\lambda^2\) coefficient,
for distance power \(p=1\) or \(1/2\), is
\[
 C_p(z,w)=
 p\left(-\frac{1+w^2}{A}+\frac1{A^2}\right)
 +\frac{2p(p+1)z^2w^2}{A^2}
 -\mathbf1_{\{p=1/2\}}\frac1{8A^2},\qquad A=1+z^2 .
\]
To check: scalar distance ratio expands as
\(1+2zw\lambda/A+
[(4z^2w^2+1)/A^2-(1+w^2)/A]\lambda^2\);
raise to p. For the y-small case \(m=\lambda^2/A^2+O(\lambda^3)\).
The exact normalized \(J_0(m)\) coefficient is \(-m/8\):
the first derivative of the square root angular integrand
gives \(-w_0^2/2\) and its beta mean of \(w_0^2\) equals 1/4.
Do not confuse this exact derivative with the cruder directed
lower \(J_0(m)/J_0(0)\ge1-m/4\). For x-small that angular
correction is \(O(\lambda^2\mu^2)\) and has zero limit.

## Limiting signed coefficient, including normalization

Near anchor3 each exact retained site profile satisfies
\(d\nu=(1/(8\pi))(1+z^2)^{-3/2}(1+o(1))\,dR\,dz\)
uniformly on fixed cuts. This follows from \(P_0\sim R/4\),
\(P_3\sim R^{-1}(1+z^2)^{-1}\), \(P_5\sim R/2\) and
\(dA=dR\,dz/R\). The exact retained damping obeys
\(e^{-h_{xy}}/(s/v)\to(1+z'^2)^{-1}\) uniformly because
\(s/v\to0\). Multiply by \(\lambda^2\); the radial measure is
\(r^2\,dr\,ds/s\,dv/v\). With \(L=\log(1/r)\), its two height
bands give exactly \((b-a)(d-c)L^2\).
The prefactor before angular integrations is
\(8\pi\sqrt\pi\,(8\pi)^{-2}(2/\pi)=\sqrt\pi/(4\pi^2)\).
Finally \(\int_0^h r^2L^2\,dr/(h^3(\log(1/h))^2)\to1/3\).
Uniform error bounds on cuts justify the ratios and the final
finite integrals, including the signed subtraction.

Thus in each order the normalized signed limit
(after division by \(h^3(\log(1/h))^2\)) is
\[
 \frac{(b-a)(d-c)\sqrt\pi}{12\pi^2}
 \int_{-Z'}^{Z'}\frac{dz'}{(1+z'^2)^{5/2}}
 \int_{-Z}^{Z}\int_{-W}^{W}
       \frac{C_p(z,w)\,dw\,dz}{(1+z^2)^{3/2}(1+w^2)^2}.
\]
It is strictly negative for every nontrivial fixed cut.
Indeed the truncated w mean \(m_W\) of \(w^2\) is≤1.
In the z integration with weight \((1+z^2)^{-7/2}\) the truncated
z² mean is≤1/4. The numerator after w averaging is
\(-p m_W+[p((2p+1)m_W-1)]z^2 -{\bf1}_{p=1/2}/8\).
If the z² coefficient is nonpositive strictness is immediate;
if positive, use mean≤1/4, giving strict negativity for both
p choices and all \(0<m_W\le1\).

Now take the separate limits \(Z,Z',W\to\infty\) of the coefficients;
absolute convergence follows from the displayed weights and
quadratic w numerator. The w mass is \(\pi/2\), mean w²=1;
the z' mass is 4/3; \((1+z^2)^{-7/2}\) has mass 16/15 and
mean z²=1/4. The z angular integral after *normalized*
w averaging is −8/15 in each order; for p=1 the numerator
is −1+2z², and for p=1/2 it is −5/8+z²/2.
Thus summing both orders gives exact **restricted** iterated
coefficient \(-8(b-a)(d-c)/(135\sqrt\pi)\).
Were one able to exhaust the full height triangle
\(0<\log(v)/\log(r)<\log(s)/\log(r)<1\), of area 1/2,
and justify that all omitted wings and comparable-height
sectors have smaller order, it would suggest
\(-4/(135\sqrt\pi)\) as the full coefficient; neither
uniform domination near those boundaries nor needed error
of the far/other-anchor sectors is claimed in this note.

The full-region claim is proved independently in the [global exhaustion and dominance note](ht_mixed_K5_mode0_spare_global_h3log2_20261221.md), which supplies the retained-height triangle and all omitted angular estimates absent here.
