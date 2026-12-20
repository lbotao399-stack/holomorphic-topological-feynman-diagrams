# Worldline collision contacts and the mixed bridge

Baseline: a2a2f09724735498075b8050a9ec0b02d33f87c7. This extends the two-vertex equal-heat calculation in [Worldline product](tqm.md). The all-graph statement below is for the real worldline, \((H,T)=(0,1)\), with one exterior derivative. The bridge statement is for \((1,1)\); the undecorated polygon theorem
applies to every \((H,1)\), \(H\ge1\). We do not classify overlapping
multiloop contacts in a mixed theory.

## Collision walls at arbitrary multiplicity

On the relative configuration space of \(v\) real positions (fix one
position at zero), let \(\ell_{ij}=x_i-x_j\) for \(i<j\), and let
\(m_{ij}\) count the edges on that unordered pair. Assign to every
edge \(e\) an independent time \(t_e>0\) and a sign \(s_e\) for its
orientation relative to \(i<j\). Use the normalized heat primitive
of [Worldline product](tqm.md),
\[
 P_t(x)=\tfrac12\operatorname{erf}\bigl(x/(2\sqrt t)\bigr),
 \qquad P_t'(x)=G_t(x)=(4\pi t)^{-1/2}e^{-x^2/(4t)}.
\]
For the uncolored graph define
\(F_{\mathbf t}(x)=\prod_e s_eP_{t_e}(\ell_{ij})\).
Let \(s_\Gamma=\prod_e s_e\). As all times tend to zero, with **no**
constraint on relative rates, the distributional differential is
\[
 \lim dF_{\mathbf t}
 =s_\Gamma
 \sum_{\substack{i<j\\m_{ij}\ {\rm odd}}}
 2^{1-m_{ij}}\,
 \delta(\ell_{ij})d\ell_{ij}
 \prod_{(k,l)\ne(i,j)}
    \left(\frac{\operatorname{sgn}\ell_{kl}}2\right)^{m_{kl}} .
 \tag{1}
\]
In each product the other factors are traces on the indicated wall
away from the intersections; they define a bounded function almost
everywhere on that wall. There is no additional distribution
supported on intersections of distinct walls. Color and Wick
multiplicities are restored afterwards as constant factors, with the
same ordering convention as the underlying graph.

Proof: \(F_{\mathbf t}\) is uniformly bounded, and converges off the
walls to its chamber-constant signed product. It therefore converges
in \(L^1_{\rm loc}\), and exterior differentiation is continuous
in distributions. Inside a chamber the limit is constant. Apply the
divergence theorem on all chambers intersected with the support of a
test form. Each facet gives the value on the positive side minus the
negative side, while intersections have zero induced facet measure.
For wall \(ij\) this jump is
\(2^{-m_{ij}}(1-(-1)^{m_{ij}})\) times the product of the other
one-sided signs, which agree generically on that wall. This proves
(1), including its sign and the absence of extra intersections.

There is also a direct heat proof. For each selected pair, integrate
the sum of its marked heat insertions in the normal coordinate.
The sum is the derivative of the product of that pair's primitives,
whose integral is its jump at infinity for **every** choice of times.
Each term has absolute normal mass at most \(2^{1-m_{ij}}\) and is
localized by its marked Gaussian; all other primitive factors are
bounded. Replacing the test form by its wall restriction costs
\(O(\sqrt{\max_e t_e})\). A different pair has a linear difference
independent of the selected normal; through that tangential variable
the primitive-to-sign replacement costs the same order on compact
sets, using
\[
 \|P_t-\operatorname{sgn}/2\|_{L^1(\mathbb R)}
     =2\sqrt{t/\pi}.
\]
The change in a tangential sign caused by a normal displacement has
support of width proportional to that displacement, so it obeys the
same bound. Thus the estimate holds for compactly supported \(C^1\)
test forms, with graph- and support-dependent constants. With fixed
positive finite upper scales, replace \(P_{t_e}\) by \(P_{t_e}-P_{L_e}\).
Formula (1) still gives the singular wall terms with the other traces
replaced by \(\operatorname{sgn}/2-P_{L_e}\) on each edge; the remaining
ordinary derivative inside each chamber is smooth. The jump of the
selected group is unchanged since \(P_{L_e}(0)=0\).

## Individual marks are not separately invariant

For a group of three parallel edges, use widths \((a,b,c)\varepsilon\)
and put the heat mark on the first edge. The normal delta mass is
\[
 M(a;b,c)=\lim_{\varepsilon\downarrow0}\int_{\mathbb R}
 G_{a\varepsilon}(x)P_{b\varepsilon}(x)P_{c\varepsilon}(x)\,dx
 =\frac{1}{2\pi}\arcsin\frac{a}{\sqrt{(a+b)(a+c)}}.
 \tag{2}
\]
The integral is in fact independent of \(\varepsilon\) under this
common rescaling. For a Gaussian \(X\) of variance \(2a\varepsilon\),
each primitive \(P_{b\varepsilon}(X)\) is half the conditional mean
of \(\operatorname{sgn}(X-Y)\), with \(Y\) an independent centered
Gaussian of variance \(2b\varepsilon\). Use a second independent
Gaussian \(Z\) for the third primitive. The correlation of \(X-Y\)
and \(X-Z\) is \(a/\sqrt{(a+b)(a+c)}\). In an isotropic Gaussian plane,
the two signs differ on two sectors of total angle \(2\arccos\rho\);
the mean of their product is \(2\arcsin\rho/\pi\), giving (2).
The three marked masses sum exactly to \(1/4\) by the derivative of
the product. This is \(1/12\) per mark for equal times, but
\(M(3;1,1)=\arcsin(3/4)/(2\pi)\).

The latter number is transcendental. If
\(\alpha=\arcsin(3/4)/\pi\) were algebraic irrational, the
Gelfond–Schneider theorem
would make the value \(\exp(i\pi\alpha)\) of \((-1)^\alpha\)
transcendental; it is \((\sqrt7+3i)/4\). If \(\alpha\) were rational,
\(\exp(i\pi\alpha)\) would be a root of unity and
\(2\sin(\pi\alpha)=3/2\) a rational algebraic integer, which is
impossible. This is a coefficient assigned to an individual regulated
mark, not a scheme-invariant observable. It cancels out of the summed
rational coefficient. In fact, allowing all positive real ratios
makes the individual coefficient a nonconstant continuous function.
This excludes any fixed countable ring for individual marks with
unrestricted profiles; it does not exclude a period theory with
rational profiles or one for the summed contacts.

## A mixed contact that factors exactly

For \((H,T)=(1,1)\) use the normalized edge two-form
\(\mathcal E=dz\wedge P/(-2i\pi^{3/2})\), with \(P\) the
[non-Laman position propagator](../../nonlaman/NONLAMAN.md#0-conventions).
Its coefficients are locally integrable (bounded by a constant
times \(R^{-2}\) in the three real directions); \(d\mathcal E=0\)
off the origin by \(zP=-(\sqrt\pi/2)d'(u/R)\) and extension from
\(z\ne0\). The outward flux is exactly one in this normalization.
Applying Stokes outside a radius-\(r\) ball to a test function gives
\[
 d\mathcal E=\delta_0\,d\Re z\wedge d\Im z\wedge du.
 \tag{3}
\]
Indeed the error from replacing the test's sphere values by its
center value is \(O(r)\), as the absolute integral of the pulled-back
angular form is uniformly bounded.

If the marked edge is a bridge, root its two components at its
endpoints. Relative vertex coordinates then split into the two
internal sets and the bridge separation by an invertible linear
change of coordinates with unit Jacobian. For graph-ordered
coordinates the distribution is the external tensor product of the
two component distributions with \(\mathcal E\); reorder
differential forms by the Koszul sign if using another edge order.
This needs only that the component distributions have been defined
separately in their own relative coordinates. Smooth external-source
factors can multiply this tensor product. Marking the bridge replaces
\(\mathcal E\) by (3), contracting that bridge with coefficient one
in these conventions. The other components and their own loop
renormalizations are not changed. Thus mixed bridge contacts cannot
introduce new period constants beyond those in the two components.
This does not pass to a nonbridge edge, where the remaining
propagators share the same singular normal coordinate.

## Mixed nonbridge polygons: no hidden single-mark contact

For every \(H\ge1\), the one-loop admissible polygon on
\(\mathbb C^H\times\mathbb R\) has \(H+2\) edges. In its
undecorated position amplitude, **each single lower heat mark
separately** tends to zero as a distribution, with all other
lower cutoffs arbitrary. In particular the statement includes the
square for \((H,T)=(2,1)\), the geometry used in five-dimensional
Chern–Simons theory. This is a stronger check than the vanishing
of the integrated local kernel with holomorphic current probes, as
we do not restrict the test functions in this assertion.

Use real dimension \(d=2H+1\), and consider the \(D=H+1\) dimensional
space of \(d'\)-differentials \(d\bar z_1,\ldots,d\bar z_H,du\) with
volume form \(\omega\). The unmarked edge form has scalar radial
factor
\[
 R_t(r)=\frac{\gamma(d/2,r^2/(4t))}{\Gamma(d/2) r^d}
\]
multiplying \(\iota_{v(p)}\omega\), where \(p=(z,u)\),
\(r=|p|\), and \(v(p)=(\bar z_1,\ldots,\bar z_H,u/2)\).
The overall scalar is independent of the positions and the cutoffs.
These factors follow by integrating the \(dt\) coefficient of the
[Schwinger edge form](../../nonlaman/NONLAMAN.md#0-conventions)
from \(t\) to infinity, with heat time rescaled so the exponential
is \(e^{-r^2/(4t)}\). For fixed upper cutoff replace \(R_t\) by
\(R_t-R_L\). In both cases the absolute radial coefficient is
at most \(r^{-d}\). The \(d'\)-derivative of the lower primitive
is a multiple of the normalized real \(d\)-dimensional Gaussian
\(G_t^{(d)}\) times \(\omega\). In fact, with \(q=r^2\),
\(\iota_v d'q=q\) and \(\operatorname{div}_{d'}v=d/2\), so the
derivative coefficient before the overall scalar is
\[
 q\,\frac{d}{dq}R_t(\sqrt q)+\frac d2 R_t(\sqrt q)
     =\frac{e^{-q/(4t)}}{\Gamma(d/2)(4t)^{d/2}}.
\]

Fix one endpoint of the marked edge at zero and use its displacement
\(x\) as the normal coordinate. The remaining path has \(D\) edge
differences \(p_1,\ldots,p_D\) with \(\sum_i p_i=x\), choosing their
orientations along the path (other orientations only affect a fixed
sign). Choose any \(D-1\) of these as independent relative
coordinates. The heat mark fills the \(D\) \(d'\)-slots on \(x\).
The remaining path wedge has coefficient, up to a fixed sign,
\[
 \det(v(p_1),\ldots,v(p_D))\prod_i R_{t_i}(|p_i|).
 \tag{4}
\]
One way to verify the exterior identity is to work in the full
space of the \(D\) independent path vectors, wedge the contracted
volume forms with the pullback of \(\omega\) under addition, and
evaluate on products of coordinate bases. This applies the sum
volume to the \(D\) row vectors. On the fixed-sum face it then
gives the determinant with a fixed orientation sign. The holomorphic
top form on the relative positions supplies the remaining \(dz\)'s.

To test the distribution, remove the Taylor polynomial through order
\(H\) at the full collision, multiplied by a compact bump equal to one
near zero and invariant under simultaneous complex rotations and
reflection of all \(u\)'s. The determinant has total antiholomorphic
weight \(H\) and is odd under simultaneous real reflection. The only
Taylor monomials of degree at most \(H\) surviving the rotation
selection rule would have exactly \(H\) holomorphic variables and no
real ones, so those also integrate to zero by reflection. The
contribution of the removed polynomial is therefore exactly zero at
positive lower cutoffs. This leaves a compact test remainder bounded
by \(C(|x|+\max_i |p_i|)^{H+1}\).

Put \(R=\max_i|p_i|\). Since \(v\) is linear, replacing any one row
of the determinant by \(v(x)=\sum_i v(p_i)\) leaves it unchanged.
Omit a row of maximal length to get the pointwise bound
\[
 |\det(v(p_i))|\le C_H\min(1,|x|/R)\prod_i|p_i|.
\]
In a shell \(R\) comparable to \(\rho\), eliminate one maximal
edge via the sum constraint. The other \(H\) variables are independent;
each has a locally integrable majorant \(|p|^{1-d}\) with integral
\(O(\rho)\) in a ball of radius \(O(\rho)\), and the maximal edge
contributes \(O(\rho^{1-d})\). Hence the path coefficient in
absolute integral is bounded by
\(C_H\rho^{-H}\min(1,|x|/\rho)\).
Near the collision, \(|x|/D\le R\lesssim|x|\) restricts the shells
to a bounded number; multiplying by the test remainder gives
\(O(|x|)\). Each far shell also gives \(O(|x|)\); on the compact
support there are \(O(1+|\log |x||)\) far shells. The \(x\)-integration
with the marked Gaussian therefore bounds the whole distribution
on this test by \(O(\sqrt t(1+|\log t|))\). This proves the zero
limit uniformly in the other lower cutoffs. An upper heat term at
fixed positive time is not a new contact; it has a smooth Gaussian
mark and is locally integrable by the same bound. Extra derivative
insertions can increase scaling degree and are not covered.

### Triangle in real orientation

For \(H=1\) the position-normalized choice is
\(P_t=(\sqrt\pi/4)R_t(r)(u\,d\bar z-2\bar z\,du)\).
One obtains \(d'P_t=-(4t)^{-3/2}e^{-r^2/(4t)}d\bar z\wedge du\).
Orient the marked edge on \(x\), then the other edges on \(y\)
and \(x-y\). In the real orientation
\((\Re z_x,\Im z_x,u_x,\Re z_y,\Im z_y,u_y)\),
\(dz_x\wedge dz_y\wedge d'P_a(x)\wedge P_b(y)\wedge P_c(x-y)\)
has coefficient
\[
 \frac{\pi^{5/2}}2\,G_a^{(3)}(x)R_b(|y|)R_c(|x-y|)
      (u_y\bar z_x-u_x\bar z_y).
 \tag{5}
\]
This provides an independent normalization/sign check on (4);
switching the mark corresponds to relabeling vertices.

For a direct check of the normalization in (3), in real coordinates
\((x_1,x_2,u)\), the normalized two-form is contraction of
\(dx_1\wedge dx_2\wedge du\) with
\((x_1-i x_2,x_2+i x_1,u)/(4\pi r^3)\). Its dot product with the
radial coordinate vector is \(1/(4\pi r)\); the imaginary
tangential part makes exactly zero contribution to the flux.

## Reproduction and open scope

Run `python subject/foundations/bv/marked/verify_worldline_walls.py`.
The exact chamber tests include a reversed edge and repeated edges.
The exact mixed controls also verify the bridge flux, triangle
exterior signs, and polygon determinant through \(H=5\). An independent
Gaussian moment calculation gives a positive finite-cutoff triangle
pairing that decays to zero in the tested range.
The numerical checks integrate the Gaussian directly, without the
orthant formula, at several distinct profile ratios. Equation (1)
is a distributional theorem; the checks are not its proof. The
remaining A7 problem is the contact analysis of decorated and higher-loop mixed
nonbridge graphs, even at \((1,1)\). None of these calculations address
\(\zeta(5)\) or the higher odd zeta values.
