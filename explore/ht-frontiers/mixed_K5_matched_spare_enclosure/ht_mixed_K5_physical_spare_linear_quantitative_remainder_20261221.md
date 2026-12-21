# Quantitative remainder on the actual canonical fixed K5 spare rim

Canonical fixed real mixed K5 at 2244343341. Same genuine positive
moving integral, Busemann transfer and site measures as in
[the canonical rim and leading coefficient proof](../mixed_K5_height_tails/canonical_retained_rim_exact_asymptotic.md).
For complete J and also pure mode0 J0, if I_u(eps) is the actual
spare-height tail (no restriction on the retained sites), then
\[
 I_u(\epsilon)=8\pi\sqrt\pi B\,\epsilon
    +O(\epsilon^{19/13}\log(1/\epsilon)).
\]
The constants implicit below are finite geometric constants in
this fixed model. They are not numerically optimized or packaged
as outward finite-epsilon error envelopes. Hence this statement
does not replace the existing finite-cutoff bound.

## Constructive quantitative decomposition

Put eta=eps^(3/13), Z=eps^(-4/13); small eps ensures eps Z/eta
is small. In all estimates do not change the physical angular kernel.
The exact balanced representation has positive three measures with
site powers (9/8,9/8,1),(9/8,9/8,1),(5/4,5/4,1), each of height
marginal exponent beta=1. It has residual e^-hxy and exact
F_x,F_y<=1. Thus removing either retained height below eta
costs (O(\epsilon\eta²[1+\log(1/\eta)])) by the ordered two-site
height integral and independent spare marginal. The same omitted
part of the leading two-site B, multiplied by eps, obeys that bound:
its two site powers are (3/2,3/2,1), also beta=1, and it has the
same remaining e^-hxy factor.

Now Rx,Ry>=eta and Ru=r<eps. In fixed disjoint small arcs
around spare ideal anchors 0,3 rescale z=(theta-alpha)/r.
The balanced spare measure per dr dz is bounded by a constant
times (1+z²)^(-5/4), uniformly in r. The subregions |z|>Z in
both arcs therefore charge (O(\epsilon Z^{-3/2})), with all
other factors bounded by the already balanced positive envelopes.
In the limiting coefficient itself the terminal angular profile
at anchor3 is (1+z²)^(-2); excluding |z|>Z there is
(O(\epsilon Z^{-3})), better.

Away from those two arcs, P0(u),P3(u) are each comparable to r,
the balanced angularly averaged spare density is (O(r^{1/2})dr)
(largest possible remaining ideal power is 1), and the original-to-
balanced u weight ratio stays bounded. At the two retained sites
their old-to-balanced ratios are respectively (O(\eta^{-1})) and
(O(\eta^{-1/2})), from every Poisson factor between R/4 and 1/R.
The outside dampings to u are bounded by ((r/\eta)^{3/2}),
even without angular restriction, by the height inequality.
Consequently the actual contribution away from both arcs is
(O(\epsilon^3\eta^{-3})).

In the inner spare arc at anchor0, |z|<=Z, P0(u) is uniformly
comparable to (1/[r(1+z²)]), and P3(u) is comparable to r.
Hence the original-to-balanced u ratio
([P_3(u)/P_0(u)]^{3/4}) is
(O(r^{3/2}(1+z²)^{3/4})). Combine with the same retained ratio
and outside damping bound to get
(O(\epsilon^4\eta^{-3}(1+Z)^{3/2})) in this secondary arc,
using the finite total balanced spare density per dr.
No singular direction is dropped without a positive bound.

## Uniform inner anchor3 comparison

In the final arc at anchor3, |z|<=Z, the exact spare profile in
original powers per dr dz is
[
 \frac{r^{-3/2}}{2\pi}(1+z^2)^{-2}[1+O(r(1+Z))].
]
This comes by expanding (1-\sqrt{1-r²}\cos(rz)) relative to
(r²(1+z²)/2), with relative error (O(r²(1+z²)));
the other two Poisson denominators are smooth and bounded away
from zero there. All estimates are uniform on the chosen arc
because eps Z tends to zero.

For a retained site x, set (D_\theta(x)=\cosh\rho_x-
\sinh\rho_x\cos(\theta-\theta_x)). In the exact distance
formula from spare height r and azimuth theta,
(r\cosh h_{xu}=D_\theta(x)+O(r²/R_x)).
Since (D_\theta(x)\ge R_x/2), this is relative
(O((r/\eta)^2)). Also (e^{-h}= (2\cosh h)^{-1}
[1+O((\cosh h)^{-2})]) uniformly for cosh h large, giving
[
 e^{-h_{xu}}=r P_\theta(x)[1+O((r/\eta)^2)].
]
The exact derivative bound
(|\partial_\theta \log P_\theta(x)|\le\sinh\rho_x\le1/R_x)
follows by maximizing the sine-to-affine-cosine quotient.
Thus replacing theta=pi+rz by pi in the last expression makes
only relative (O(rZ/\eta)) error. The same holds for the
other retained site and its half power. Moreover
(m,n=O((r/\eta)^2)) here, so real J and J0 both equal pi/4
up to relative (O((r/\eta)^2)) by their bounded smooth
integrands near (0,0).

The exact canceling (r^{3/2}) makes the whole main integrand
per dr equal the limiting spare profile ((1+z²)^{-2})
times the retained two-site positive measure defining B,
with relative error (O(\epsilon(1+Z)/\eta)).
The truncated limiting measure is uniformly bounded by its
finite full mass. Integrating r and adding all omitted regions
therefore proves an error controlled by a constant times
\[
 \epsilon\eta²(1+\log(1/\eta))+\epsilon Z^{-3/2}
 +\epsilon^3\eta^{-3}
 +\epsilon^4\eta^{-3}(1+Z)^{3/2}
 +\epsilon²(1+Z)/\eta.
\]
The choice stated above gives (O(\epsilon^{19/13}(1+\log(1/\epsilon)))).
The coefficient is the already proved exact (8\pi\sqrt\pi B).
