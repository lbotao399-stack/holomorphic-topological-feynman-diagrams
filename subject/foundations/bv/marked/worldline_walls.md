# Worldline collision contacts and the mixed bridge

Baseline: a2a2f09724735498075b8050a9ec0b02d33f87c7. This extends the two-vertex equal-heat calculation in [Worldline product](tqm.md). The all-graph statement below is for the real worldline, \((H,T)=(0,1)\), with one exterior derivative. The final bridge statement is for \((1,1)\). Neither statement classifies overlapping loop contacts in a mixed theory.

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

## Reproduction and open scope

Run `python subject/foundations/bv/marked/verify_worldline_walls.py`.
The exact chamber tests include a reversed edge and repeated edges.
The numerical checks integrate the Gaussian directly, without the
orthant formula, at several distinct profile ratios. Equation (1)
is a distributional theorem; the checks are not its proof. The
remaining A7 problem is the contact analysis in genuinely mixed
nonbridge graphs, starting with intertwined collisions in a
positive-loop \((H,1)\) graph. None of these calculations address
\(\zeta(5)\) or the higher odd zeta values.
