# Wrapped M5 bubbles on the magnetic product

Take the [equal-radius magnetic solution](ads.md) with curvature radius $L$ and no worldvolume sources. At two derivatives a smooth compact stationary Euclidean probe without boundary has **constant projection to hyperbolic three-space** for either of the following probes.

* An M2-brane.
* An M5-brane with zero gauge-invariant three-form on its worldvolume.

In particular this sector admits no compact brane nucleation bubble, without any assumed symmetry or product form of its embedding. Internal instantons, five-branes carrying three-form flux, singular junctions and backreacted decays are outside the test.

## The allowed electric force

Use the membrane action and five-brane equations of [Sezgin and Sundell, (2), (25)–(27)](https://arxiv.org/abs/hep-th/9902171). With the worldvolume three-form set to zero its Bianchi identity requires the pullback of $F=G_4$ to vanish. The embedding equation becomes the trace of the second fundamental form equal, up to orientation, to the contraction of the dual seven-form with the oriented tangent volume. The $1/6!$ exactly cancels the ordered permutations. For an external variation the real Euclidean electric force per unit tension therefore uses
$$
 \mathrm{vol}_{\mathbb H^3}\wedge *_8 F .
$$
Either sign is allowed below. The membrane force uses $F$ itself and has no external component. External changes of the embedding preserve the zero-pullback condition.

Put $r=\max(|m|,|n|)/p$ and $b=\min(|m|,|n|)/p$ for the integer periods in [the magnetic family](ads.md#magnetic-family-and-quantization). By sphere permutations and orientation choices take the six components in pair order $12,13,14,23,24,34$ to be $\sqrt3(r,b,1,-1,b,r)/L$. The Hodge star interchanges complementary pairs. Since $F$ pulls back to zero one may use
$$
 *_8 F-\frac{r-1}{r+1}F
 =\frac{2\sqrt3}{L(1+r)}
 (r,b,-r,r,b,r)
$$
in the same ordered area-form basis.

For any linear combination of the six area products its maximum absolute value on oriented unit four-planes is the largest absolute coefficient. To see this, split off the first two-dimensional tangent space. The form becomes $\sigma_1\wedge\alpha+\beta$ on the sum of dimensions two and six. On the six-dimensional complement $\alpha$ and the six-dimensional dual of $\beta$ are block diagonal two-forms. Their maxima are bounded by the largest coefficient. Choose an orthonormal basis of the test plane diagonalizing its projection onto the first factor. The first two projection lengths are $\cos\theta_1,\cos\theta_2$ and the remaining two are zero. The two contributions are bounded by the largest coefficient times
$$
 \cos\theta_1\cos\theta_2+\sin\theta_1\sin\theta_2\le1 .
$$
A coordinate pair attains the unrestricted bound.

With the pullback constraint, take the entire first sphere tangent space and the graph of an orientation-reversing isometry scaled by $\sqrt r$ from the second tangent space to the fourth. The two nonzero oriented minors on sphere pairs are $1/(1+r)$ and $-r/(1+r)$. This kills $F$ and attains the shifted bound. Thus for an oriented unit internal four-plane $\Pi$,
$$
 \frac L2\max_{F|_\Pi=0}|(*_8 F)(\Pi)|
   =\frac{\sqrt3\,r}{1+r}\le\frac{\sqrt3}{2}<1 .
$$
This equality concerns tangent planes. It does not assume a global cycle with that tangent plane field. In the [classically stable range](mixed.md) one also has $r^2\le11/12$.

## Excluding nonspherical bubbles

Use horospherical coordinates on Euclidean $\mathrm{AdS}_3$,
$$
 ds^2=dt^2+e^{2t/L}(dx^2+dy^2),\qquad
 \nabla^2 t=\frac{g_{\mathbb H^3}-dt\otimes dt}{L},
$$
where $\nabla^2 t$ denotes the Hessian, extended by zero on internal directions. At a point of the probe let $s_1,s_2$ be the two singular values of the tangent projection onto the horosphere directions, including zeros. The trace of the Hessian over the worldvolume is $(s_1^2+s_2^2)/L$.

Contract the seven-form above by the unit vector $\partial_t$. In an orthonormal basis adapted to this projection the horizontal area gives $s_1s_2$. The remaining four vectors contribute only their internal projections, of four-volume at most one. They obey the four-form constraint because $F$ is internal. Hence the external component of the trace of the second fundamental form is bounded in absolute value by $2\sqrt3\,r s_1s_2/(L(1+r))$. For the membrane the component vanishes. With the Laplacian given by divergence of gradient, either probe obeys
$$
 \Delta_{\rm wv}t\ \ge\
 \frac1L\left(1-\frac{\sqrt3\,r}{1+r}\right)(s_1^2+s_2^2).
$$
Compactness and the absence of boundary give $s_1=s_2=0$, then $\Delta_{\rm wv}t=0$ and $t$ constant on each connected component. Thus $x,y,t$ are all constant.

As a separate check, let a round wall at geodesic radius $L\rho$ wrap a fixed internal cycle, and let $E$ be its outward electric force divided by its tension. Dividing the Euclidean action by $4\pi L^2$ times that tension gives
$$
 \sinh^2\rho-LE\left(\frac{\sinh 2\rho}{4}-\frac{\rho}{2}\right).
$$
Stationarity at $\rho>0$ needs $LE/2=\coth\rho>1$, forbidden by the bound.

[Exact tangent-plane, Hodge sign, radial and period checks](probe.py) · [output](probe.log)

~~~sh
python3 -IB probe.py | cmp - probe.log
~~~
