# Certified full-sphere macroscopic block of the regular middle

For the normalized entry-10 affine coefficient, let \(D_u\) have \(2\le |u|\le3,\ 1/2\le |v|\le3/4\), and let \(D_v\) exchange the radii. Both spheres are complete, with no polar or azimuth trimming. The two domains are disjoint, wholly in the regular middle, and do not overlap earlier exterior, annular, strip, joint-focal, or compact-box certificates. In particular the smaller radius is at least 1/2 and every distance to \(p\) at least 1/4. The result is:

| Domain | outward prefix | radial-angular multipole error | complete interval |
| --- | ---: | ---: | ---: |
| \(D_u\) | \([3.7642439484,3.8242213607]\,10^{-5}\) | \(<9.456033\,10^{-7}\) | \([3.6696836,3.9187817]\,10^{-5}\) |
| \(D_v\) | \([1.2816915526,1.2997716203]\,10^{-5}\) | \(<4.184801\,10^{-7}\) | \([1.2398435,1.3416197]\,10^{-5}\) |
| Union | | | \([4.9095271,5.2604014]\,10^{-5}\) |

This substantially exceeds the earlier individual positive patch in integral size. It is not the entire regular compact remainder and does not certify its sign. The covered aggregate including this block and all previously disjoint certificates (using the restricted separated box, omitting the optional tiny negative diagnostic) is conservatively \([-2.1311053,38.3830027]\,10^{-5}\). Neither this partial union nor any exploratory estimate encloses the full graph.

## Whole band shape parametrization and angular mode projection

For a vertex radius \(a\), other focal distance \(b\), height \(s_0=(a^2+1-b^2)/2\) and \(\rho^2=a^2-s_0^2\), use the rectangular parameter \(y\in[0,1]\):
\[
 b=\begin{cases}a-1+2y,&a\ge2,\\1-a+2ay,&a\le3/4.\end{cases}
\]
This is the complete polar interval for each radius. The cylindrical measure is \(ab\,da\,db\); the two one-variable Jacobians \(db/dy\) are \(2,2a\), respectively. Azimuth normalization and these measures leave a factor \(1/128\) times the base denominator \(a^4b^4P^5c^5d^2Q^3\) in the rational shape density before the Green kernel. This is **not** the \(1/512\) prefactor in prolate \(\xi,\eta\) coordinates; the change of ordinary shape coordinates supplies the factor four.

At fixed \(u,v\) radii let \(r_*\) be the larger, \(\lambda\le3/8\) their ratio, \(q=u\cdot v\). Expand \(1/|u-v|=r_*^{-1}\sum_{\ell\ge0}\lambda^\ell P_\ell(q/(|u||v|))\). The exact orientation projector is degree five in \(q\); combine each multipole with its explicit finite \(q^j\) azimuth moments. Thus every retained degree is a sum of products of **two-variable** single-vertex rational moments, no K/E evaluations. Opposite radial order simply moves the powers \(r_*^{-\ell-j-1}\) to the second side; the exterior star normalization remains unchanged. The degree-18 projection has 294073 couplings for \(D_u\), 302571 for \(D_v\).

Bound the omitted Coulomb tail by \(\lambda^{19}/(r_*(1-\lambda))\) using \(|P_\ell|\le1\) on the physical sphere. To produce the two tail numbers in the table, bound each projected polynomial term in absolute value using \(|q|\le |u||v|\), \(|s_0|\le a\), \(\rho^2\le a^2\), and exact rational maxima of the other distance, perimeter and Jacobian factors on the rectangle. Positive and negative exponents are bounded at different endpoints. This requires no sign premise and is independent of the exploratory point quadrature.

## Moment enclosure and replay

Each rational moment is evaluated on a radial/y subatlas (higher radius 2 radial by 4 y subdivisions, lower radius 4 by 8). On every subbox use a \(24\times24\) Gauss rule with rationally bracketed Legendre roots and interval weights as in the earlier small separated prolate sector. For analytic error, continue one local variable at a time in the disk of twice the real halfwidth, the other real. If \(x,y\) are the subbox centers and \(\epsilon_x,\epsilon_y\) the corresponding disk/interval radii, the \(b\)-perturbation is bounded by \(\epsilon_x+2\epsilon_y\) for the higher radial side or \(|2y-1|\epsilon_x+2x\epsilon_y+2\epsilon_x\epsilon_y\) for the lower. This gives positive checked lower moduli for \(a,b,P\) and upper moduli for \(s_0,\rho^2\) and the Jacobian by rational expansions. Cauchy's series after the degree-47 quadrature exactness gives a directional error with factor \(2M_i(1/2)^{48}/(1-1/2)\); use tensor telescoping. Propagate outward moment intervals through the exact rational signed couplings.

The exact replay takes `18 24 u` or `18 24 v`. Cold times with parallel work were about 235 and 334 seconds. Separate tensor shape/azimuth point quadrature (no rigorous error used) gave \(3.79423265\cdot10^{-5}\) and \(1.29073159\cdot10^{-5}\), consistent with the certified intervals. The current higher-dimensional limitation is still the unintegrated clipped and comparable-radius atlas, not K/E per-point evaluation: the present full-angle block exploits strong radial separation, and its test does not certify the rest.


[Exact rational replay](remaining_nonplanar_entry10_regular_full_sphere_first_band.py). The two orders were independently cold replayed. [Current disjoint coverage table](remaining_nonplanar_entry10_regular_disjoint_coverage.py) sums only accounted domains, not the unintegrated regular remainder.
