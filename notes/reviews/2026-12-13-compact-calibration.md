# Compact curvature calibration, independent check

I checked the [compact comparison](../../explore/sugra-11d-qme/curvature-coupling/walker/compact.md) with its stated hypotheses. The coefficient after removing the common physical action factor is $a\beta/24$. The proof needs a compatible global first variation tested locally on arbitrary variations. It does not need a global choice of the local total-derivative primitives. The [component version](../../explore/sugra-11d-qme/curvature-coupling/walker/boundaries.md) gives sufficient conditions using several product metrics if the comparison initially retains arbitrary component boundaries.

## Geometry and normalization

Let $w$ be holomorphic coordinates, $y=\bar w$, and let $\phi$ be the Kähler potential in holomorphic volume coordinates. Write $G_{ij}=\partial_{y_i}\partial_{w^j}\phi$ and choose the normalization $\det G=1$. With $z=\partial_y\phi$ one has
$$
 dz=G\,dw+X\,dy,\qquad X=\partial_y^2\phi .
$$
The volume is unchanged. The dual derivative in $y$ at fixed $w$ becomes $\partial_y|_z+X\partial_z$, so the horizontal derivatives commute. Divergence of the $j$th column of $X$ is $\operatorname{tr}(G^{-1}\partial_{y_j}G)=0$. On an overlap $y'=Y(y)$, the new $z$ equals $(DY)^{-{\mathsf T}}$ applied to $z$ plus a function of $y$ from the Kähler gauge. The linear part has determinant one. All of this is in the complexified frame on the original real manifold. The commuting derivatives and the volume formula justify integration by parts there.

For a direct curvature calculation use the original holomorphic frame on one surface. Its Levi-Civita connection has holomorphic matrices $G^{-1}\partial_{w^i} G$ and zero antiholomorphic part. Its mixed curvature coefficients in $dw^i\wedge dy_j$ are
$$
 W_{ij}
 =G^{-1}\partial_{y_j}G\,G^{-1}\partial_{w^i}G
   -G^{-1}\partial_{y_j}\partial_{w^i}G.
$$
Changing the vector frame from $\partial_w$ to $\partial_z$ gives $G(G^{-1}\partial G)G^{-1}-dG\,G^{-1}=-(\bar\partial G)G^{-1}$, exactly $-\partial_z X$ against $dy$. Thus the characteristic polynomials computed in the two frames agree.

Use the local surface parameter $a_{\rm loc}>0$, separate from the physical three-form conversion. With $s=w\cdot y$, $u=\sqrt{1+a_{\rm loc}/s^2}$ and $\phi'=u$, the matrix is $G=uI+u'w y^{\mathsf T}$. Its determinant is $u(u+su')=1$. Differentiate first, then take $w=(1,0)$ and $y=(s,0)$. Every nonzero pairing $s$ is related to this one by a constant change of basis and its dual, with unit combined volume. Writing
$$
 t=\frac{2a_{\rm loc}s}{(s^2+a_{\rm loc})^2},\qquad
 b=\frac{2a_{\rm loc}}{s(s^2+a_{\rm loc})},
 \qquad D=\operatorname{diag}(1,-1)
$$
and using elementary matrices $E_{ij}$ gives
$$
 W_{11}=tD,\qquad W_{22}=-bD,\qquad
 W_{12}=-bE_{12},\qquad W_{21}=-tE_{21}.
$$
Consequently the second elementary symmetric form in order $dw^1\,dy_1\,dw^2\,dy_2$ has coefficient
$$
 \operatorname{tr}(W_{12}W_{21}-W_{11}W_{22})
 =3tb=\frac{12a_{\rm loc}^2}{(s^2+a_{\rm loc})^3}.
$$
Here $(z\cdot y)^2=(su)^2=s^2+a_{\rm loc}$. The two-block coefficient is positive $144$ times the scalar factors. The [independent replay](2026-12-13-compact-calibration.py) differentiates the two-by-two metric in the original variables and checks both Kähler curvature symmetries, traces and both coefficients.

In the compact product the extra elliptic and real directions are flat. The characteristic form is $c_4=(\mathrm i/2\pi)^4 e_4(W)$. The fourth coefficient is the product of the two surface second coefficients. Pairing with $dz^5\wedge dy_5\wedge dt$ gives the common integral $24^2(2\pi)^4$ times the elliptic-circle period, because the full fourth Chern form has integral $24^2$ on the surface product. The [two tangent traces](2026-12-13-walker.md#arbitrary-walker-coefficient) give $-(2\pi)^4 X_8=e_4(W)/24$ on this pairing. All three signs, from the physical action, $X_8$ and the fourth Chern normalization, therefore give the positive coefficient stated above.

## An alternative exclusion of antifields

For the minimally coupled fields in the comparison, antifield mass is $3/2$ minus partner mass. Covariant expressions in the parallel data have positive masses only from curvature and derivatives thereof. The metric and three-form antifields, the gravitino and its antifield, the supersymmetry ghost antifield and the one-form reducibility antifield are all excluded by this test. The only possible positive masses left are two and three. Under the prescribed charge grading the mass-two antifields have charges at most $-8,-6$, whereas the curvature has charge zero. The mass-three antifield has charge $-20$, whereas the nonzero first derivatives of curvature have charges $2,-2$.

There is also a holonomy proof of these exclusions on this product. On either K3 surface use its parallel alternating form to identify the defining $SU(2)$ doublet and its dual. The Ricci-flat Kähler curvature belongs to the fourth symmetric power. In fact Kähler symmetry makes the two holomorphic indices symmetric and the two antiholomorphic indices symmetric. Ricci flatness sets every alternating contraction between the groups to zero after the identifications. The tensor is therefore totally symmetric. The complexified spacetime tangent has two copies of this doublet and seven trivial directions for that surface group. Neither a vector nor an alternating two-form has a fourth-symmetric-power summand. Thus a single curvature cannot give either mass-two antifield. A derivative of that curvature must be taken in the same surface, by the product metric. It is odd under the doublet center and cannot give a scalar. This excludes the mass-three antifield. Parallel tensor multipliers are fixed by holonomy and preserve this argument. The replay checks all three multiplicities by weight-zero minus weight-two counts.

The undeformed background with zero antifields is on shell. The metric is Ricci flat, the potential is parallel, the pure spinor is parallel and the gravitino vanishes. A product of at most two Clifford generators on the exterior vacuum cannot pair with that vacuum, since the pairing needs total degree five. This removes both the translation and two-form gauge directions. The higher reducibility terms that could survive would need a scalar in the fourth power of the same pure spinor. The scalar spin rotation excludes it. No additional ghost backgrounds are used.

## Variation and descent

Write the identification as its undeformed value plus an order-$\beta$ correction. Along the whole parallel potential line the first variation of the undeformed physical action is zero, including the antifield directions. Its pairing with the correction to the identification is identically zero on the line and so has derivative zero there. This requires the identification to be defined differentiably on the tested family. The covariant flux terms vanish along the whole line, the metric is fixed, and only the explicit three-form response remains.

For a variation supported in one chart, a local total derivative has zero Euler derivative. Given a partition of unity, multiply the elliptic variation by the individual partition functions **before** using these identities. The resulting local variations need not be closed. Their sum is the global variation. Linearity also gives the equality after differentiating these variations, since the sum of the derivatives of the partition functions is zero. The hypotheses that the first variation exists globally and that the local identities cover these arbitrary test functions are essential. A chart identity tested only on parallel or closed variations would miss local transgressions.

For the strict full-wedge representative a one-potential boundary at this degree would have three vector inputs. Conservation leaves three independent momenta, with one additional lower polarization, short of the five independent covectors needed by the determinant. The scalar diagonal cannot supply the missing term. The global pairing therefore tests the specified coefficient. For the general component case, the separate surface-family argument controls the Euler currents of the extra boundaries. Neither argument establishes the existence of an identification with these properties or fixes the independent cubic normalization.

## Replay

From the repository root with SymPy installed,

~~~sh
python -B notes/reviews/2026-12-13-compact-calibration.py | cmp - notes/reviews/2026-12-13-compact-calibration.json
~~~

[Receipt](2026-12-13-compact-calibration.json)
