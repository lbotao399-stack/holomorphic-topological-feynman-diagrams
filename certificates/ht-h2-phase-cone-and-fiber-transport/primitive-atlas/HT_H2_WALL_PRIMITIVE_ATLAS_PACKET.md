# Local signed primitive atlas and the doubled-star qualification

This packet summarizes the matched single-star analytic model at an ordinary phase wall. The relative supporting notes are:

- [Phase-cone and open-edge model](HT_H2_PHASE_CONE_SAFE_PATH_PACKAGE.md), SHA-256 `60676c92da5dd68f3b02806baedb8f7594c2b800e2a7290fa12a5d2cd5c496fa`.
- [Fixed-sheet Stokes comparison](HT_H2_WALL_FIXED_SHEET_GLUE_OBSTRUCTION.md), SHA-256 `fe68d0549fcf554868d4be7688f738d1aff048257687036db81c94845b8063b2`.
- [Connected-versus-split primitive overlap](HT_H2_WALL_EXPLICIT_OVERLAP.md), SHA-256 `58f7b55fe05234f4891dcaeec84b17a02e8af166b48e254cafb815163543f08a`.
- [Changed-projection transition](HT_H2_WALL_CHANGING_PROJECTION_TRANSITION.md), SHA-256 `d99dfc6e8652df812224e414dd861efd95ee652e813fdde9e53f3c95dd01830f`.
- [Doubled-star exact-normal and angular chart proof](ht-h2-weighted-angular-extension.md), SHA-256 `8a4b830c34467ff9bb82fe4eb6a96a1768bea1345c2c8415e069d044eddddac3`.
- [Doubled-star blow-up distribution](HT_H2_BLOWUP_DISTRIBUTION.md), SHA-256 `d6dde1a8ba56623d0975c1d52ab2fc8c74844f13df09268c390e16aa4ffffbb4`.

## Local atlas

On the fixed open-edge slice, let D=x+beta y+cxy and u²=D, with nonzero beta. The signed two-form is Omega=G(x,y)D^(-11/2) dx wedge dy with G holomorphic on the single-star chart. On smaller disks 1+cy and beta+cx are nonzero, so use projections (D,y) and (D,x). In the first projection, the short-fiber and larger-disk odd primitives agree on their connected lifted punctured overlap. The cap face x=X lies in a split lift of a slit-free normal disk; it inherits the primitive by continuation, or if independently normalized it must retain the explicit endpoint constant. These choices keep the same incoming and outgoing geometric faces and their specified lifts.

For the changed projection, Theta_y=P_y dy and Theta_x=P_x dx satisfy
```
partial_u P_y= 2u^-10 G/(1+cy),
partial_u P_x=-2u^-10 G/(beta+cx).
```
Both right sides are even Laurent series in u, because all coordinate dependence at fixed tangential variable is through u², and termwise integration gives the unique odd primitives. In the y chart
```
x=(u²-beta y)/(1+cy),     partial_u x=2u/(1+cy).
```
The du coefficient of Theta_x-Theta_y is
```
P_x(u,x(u²,y)) * 2u/(1+cy).
```
Here the substituted P_x is odd because x(u²,y) is even, and the second factor is odd, so the coefficient is even *exactly*, not only to leading order. It therefore has no u^-1 term, and integrating its Laurent series gives an odd scalar H. The remaining component of Theta_x-Theta_y-dH is closed and independent of u; deck oddness and connectedness of the lifted punctured overlap force it to vanish. The transition is dH, so a boundary switch contributes H evaluated at the actual lifted endpoints. This model has no local transition period on a closed path in the shared overlap. A full atlas holonomy still needs ordered lifted transition points, cap normalizations and outgoing boundary data outside these charts.

## What changes at the doubled-star edge

At the imaginary-ray joint point x=z=0,y=t, the complexified linear differentials of U and V are independent: dU=t b(a dx+dz) and the dy coefficient of dV is a-T!=0. Thus one may use U,V and one holomorphic spectator coordinate locally before imposing inward real faces. On the biquadratic cover U=p²,V=q², a signed *holomorphic* three-form with smooth holomorphic prefactor becomes, up to its fixed orientation,
```
4 G_tilde(p²,q²,w) p^-10 q^-10 dp wedge dq wedge dw.
```
There is no intrinsic simple-pole residue in p or q, nor a p^-1 q^-1 logarithmic term in this holomorphic chart, by even Laurent powers. This formal normal-coordinate fact does not control the compatible real chain: it uses two independent complex roots, whereas the actual inward real cube and moving angular slit have nontrivial boundaries in these coordinates.

In the actual real blow-up a radial exceptional face remains. Its simultaneous symmetric regulator has radial power r^(2 lambda-3) and the quadratic radial coefficient gives the possible simple residue at lambda=0. That residue is a continued angular pairing and is not the holomorphic p or q residue just ruled out. It can depend on the branch/slit: the stipulated matched vertical constant-test residue vanishes, while the horizontal anchor residue is nonzero. Scheme corrections and finite supported jets can also survive at the real boundary. Consequently joining the local holomorphic primitives across this region needs the transported branch line, real angular cuts, specific relative faces and the same radial regulator/cap conversion. Neither odd single-star gluing nor absence of intrinsic holomorphic residues supplies those data. No computation, physical Gaussian identification, or publication is involved.
