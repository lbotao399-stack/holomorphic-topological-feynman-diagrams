# Transition between the two ordinary-wall fiber projections

Use an ordinary single-star wall chart on the lifted cover at fixed open-edge z0. In transverse complex coordinates x,y the normalized polynomial has the exact form
```
D=x+beta y+cxy,    beta=b/a != 0,    c=b/z0.
```
On a small bidisk both D_x=1+cy and D_y=beta+cx are nonzero, so (D,y) and (D,x) are two valid normal coordinates with different tangential projections. Other ordinary walls are obtained by relabeling the two inward transverse coordinates and multiplying D by a nonvanishing factor. This discussion does not cover the simultaneous wall corners or a doubled-star zero.

Write u²=D, with the transported sheet, and let the actual holomorphic fiber factor be G(x,y), including the nonvanishing star and common normal scale. The signed two-form is Omega=G(x,y)D^(-11/2) dx wedge dy. In the two charts it has odd Laurent primitives Theta_y=P_y(u,y)dy and Theta_x=P_x(u,x)dx given by
```
partial_u P_y= 2u^-10 G/(1+cy),
partial_u P_x=-2u^-10 G/(beta+cx).
```
The minus sign is the reversal of the real ordered transverse volume when using dD wedge dx. On either fiber the right side is even in u and meromorphic, so has no u^-1 coefficient, and termwise integration gives the unique odd primitive. These are not independently cap-normalized primitives.

There is an exact scalar transition, not an arbitrary fiber constant. In (u,y) coordinates,
```
x=(u²-beta y)/(1+cy),
dx=[2u/(1+cy)] du-[(beta+c u²)/(1+cy)^2]dy.
```
The closed form Delta=Theta_x-Theta_y is deck-odd. Its du coefficient is even in u, since P_x is odd and the first factor of dx is odd. It has no u^-1 term. Let H(u,y) be its odd Laurent primitive in u, with y held fixed. Then Delta-dH is a closed dy term independent of u. On the connected punctured lifted fiber it is both constant in u and odd under u->-u, hence zero. Thus
```
Theta_x-Theta_y=dH
```
on a sufficiently small overlap compatible with both coordinate charts. This proof also gives a direct coefficient recipe for H from the actual signed G. No logarithm is needed at this projection change.

There are consequently two kinds of local transition data in this compatible model. Between short and large charts with the *same* tangential projection and connected lifted fiber, the odd primitives glue with zero difference; an independently normalized outgoing cap on a split overlap instead subtracts its fixed transported endpoint primitive. Between the two *different* projections above, the correction on a boundary path is H(final lift)-H(initial lift), not a fiberwise constant guessed from the endpoint side. A closed lifted path confined to this changing-projection overlap sees no period of Delta.

To compute holonomy for an atlas path beyond this small overlap one must specify the ordered chart transitions, evaluate the scalar H on the actual lifted switch points, retain any independently imposed cap constants on split overlaps, and include the branch changes and any boundary pieces outside these charts. If all transition scalars are compared on a connected deck-invariant triple overlap, their sum is closed as a scalar and odd, hence zero there; split overlaps or changed domains do not inherit that assertion automatically. The calculation supplies one compatible local atlas model for the ordinary wall, not global contour gluing, a doubled-star primitive, or a comparison with the physical Gaussian regulator.
