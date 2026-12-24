# Local fixed-sheet glue and the primitive obstruction

Work in the single-star wall model at a fixed open-edge coordinate z0, with the same holomorphic signed fiber density and the same normal disk as the shortcut proof. Write r=y and
```
D=(1+c r)(xi-xi_*(r)).
```
Use the double cover z²=D, deleting z=0, and allow r to vary over a compact interval of positive real values. Fix incoming and outgoing cap curves xi=xi_in(r), xi_out(r) on which D is nonzero. The short or scaled outgoing cap can be chosen so that its double cover is trivial over the r interval. The two possible lifts are then two distinct continuous cap curves, not one curve with negligible difference.

## Topological obstruction for a fiberwise switch

For each fixed r, homotopy classes of two geometric paths with the same base-plane endpoints differ by integer winding about the moving puncture. Their lifts starting on the same incoming sheet end on the same outgoing sheet exactly when the winding difference is even. A switch from the upper to lower single bypass changes that integer by one. Thus a family that changes to the other single bypass on a subinterval of crossed fibers, while keeping the incoming lift unchanged, cannot keep the same prescribed outgoing lift there. In particular it cannot be glued as a continuous fibered family with both cap sheets fixed just by declaring the neighboring uncrossed fibers unchanged. A second meridian would restore the outgoing sheet, but then it is not the proposed single-bypass switch.

In chain language, on the crossed subinterval the difference of the outgoing boundaries is the two oppositely signed cap lifts. At its endpoint r=r_* this has different lifted endpoints. It cannot be canceled by a same-sheet constancy assertion on the neighboring subinterval. A completion must provide compensating lifted boundary pieces or change one of the boundary constraints. This argument does not exclude a non-fibered relative completion with stated additional data.

## Stronger local integral identity on the lifted chart

Let P(r,z) denote the odd normal Laurent primitive of the signed holomorphic fiber density, fixed by the no-residue construction. Its coefficients are smooth in r on the positive compact interval. In the lifted chart the two-form for oriented fiber integration is exactly
```
Omega = G_r(xi) D^(-11/2) dxi wedge dr = d[P(r,z) dr].
```
Indeed differentiating in r at fixed z contributes a multiple of dr wedge dr and vanishes; the fiber derivative is exactly the previous primitive. No holomorphic dependence of the real integration coordinate r beyond that smooth family is needed for this exterior derivative identity. The form and primitive are both odd under the deck involution, so the identity also describes the corresponding sign-line pairing.

Consequently any two compact two-chains lying in this primitive chart with *the same full lifted boundary* have equal integrals by Stokes, even if one uses non-fibered compensating pieces or differs by a closed chain. In particular a repair which restores both cap curves and all remaining lifted boundaries cannot yield a nonzero jump from this local single-star patch alone. For a fiberwise comparison with opposite outgoing lifts the only cap contribution is exactly the previously computed integral of -2P_out dr; other boundary curves, if introduced to complete the transport, must also be counted with their orientations. A piece on a constant-r fiber itself has zero pullback of P dr, but this does not make a varying-r attachment or a different outgoing lift disappear.

These statements are initially for r bounded away from zero and chains avoiding the puncture. The prior r^1/2 short-end bound and the integrable open-edge scale estimate permit taking the specific truncated short-detour limits described there; they do not authorize arbitrary new boundary pieces approaching the corner. The primitive argument does not include a nonholomorphic regulator, an additional star zero, or a chain leaving its holomorphic normal disk. In particular a finite global contact or a physical Gaussian contour could depend on attachment and regulator data outside the chart. The local obstruction is exact only for the stated fixed lifted boundary problem.
