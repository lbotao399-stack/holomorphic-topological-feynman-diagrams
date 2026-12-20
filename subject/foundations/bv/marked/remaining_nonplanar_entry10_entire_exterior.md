# Certified complete exterior of entry 10 (max radius at least 64)

The full projected exterior contribution has the rigorous enclosure
\[
 [2.7871989,\;3.8736080]\,10^{-5}.
\]
This includes every retained shape in both strict eight-to-one hierarchies and the previously certified comparable-radius sector. It replaces the earlier partial-band union; those bands and smaller slices are **not** added again. The exact middle region \(\max(|u|,|v|)<64\) remains outside this result, so no conclusion about the full entry-10 sign follows.

## Disjoint domains and quantitative results

| Domain | Degree | Normalized affine coefficient enclosure |
| --- | ---: | ---: |
| Active \(v\), \(|v|\ge64,\ |v|\ge8|u|\), all retained \(u\) | 11 | \([2.5731697,3.0829256]\,10^{-5}\) |
| Active \(u\), \(|u|\ge64,\ |u|\ge8|v|\), all retained \(v\) | 12 | \([2.3977971,32.2189522]\,10^{-7}\) |
| Comparable, max \(\ge64\), min/max \(\ge1/8\) | 10 | \([1.9005129,4.6849287]\,10^{-6}\) |

Boundaries of coincidence have measure zero. The first two prefix intervals before adding their respective Taylor errors are approximately \([2.6298501878,3.0262451267]10^{-5}\) and \([1.1105651225,2.3511098052]10^{-6}\). The active-u *entire* hierarchy is positive within this enclosure even though its previously certified polar subband is negative. Neither inference determines the sign of pointwise angular coefficients throughout that hierarchy.

## Exact rational hierarchy atlas

Use the exact sparse sphere-contracted coefficient generators from the two individual hierarchy notes. Let \(a=(\xi+\eta)/2\) be the radius of the retained vertex; the upper inverse active radius is
\[
T(a)=\min(1/64,1/(8a)),
\]
so split at \(a=8\). The active v series integrates degree \(k\) with weight \(T^{k+1}/(k+1)\); active u has the exact full moving-sphere degree-zero cancellation and integrates degree \(k\ge1\) with weight \(T^k/k\). The projected densities before applying these weights are rational functions of \(\xi,\eta\). In both orientations retain the full polynomials here; an even \(\eta\) projection is not permissible across a split at \(\xi+\eta=16\). Factored denominators are
\[
(\xi+\eta)^4(\xi-\eta)^4(1+\xi)^5 \text{ for active v},\qquad
(\xi+\eta)^5(\xi-\eta)^2(1+\xi)^3 \text{ for active u}.
\]
The corresponding numerators have factors 2 and 1 from the prolate Jacobian and \(1/64\) normalization, as in the earlier proof with asymmetric focal powers retained.

Here are the ten nonoverlapping charts per orientation, each mapped from the unit square \((x,y)\).
* In \(\xi\in[1,2]\), split at \(\eta=0\). For each focus sign \(h=\pm1\), cover \((\xi-1,1-h\eta)\in[0,1]^2\) by the two triangles \((x,xy)\), \((xy,x)\), both with Jacobian \(x\). Exact polynomial cancellation removes the full monomial focal denominator on each triangle, with no cutoff or discarded contact term.
* Four regular rectangles with \(\xi\) in \([2,3],[3,5],[5,9],[9,15]\), \(\eta\in[-1,1]\).
* A closing triangle \(\xi=15+(1-\eta)x,\ \eta=2y-1\), Jacobian \(2(1-\eta)\). Its upper \(\xi=16-\eta\) reaches exactly \(a=8\).
* For \(a\ge8\), set \(x=8/a,\ \eta=2y-1,\ \xi=16/x-\eta\), so \(T=x/64\). The absolute Jacobian is \(32/x^2\). Cancel common reciprocal powers explicitly: a monomial \(\xi^i\eta^j\) weighted by \(T^d\) yields a nonnegative prefactor exponent \(x^{|\mathbf p|-2+d-i}\), where \(\mathbf p\) is the three denominator powers. The residual denominator bases are \(16,16-2x\eta,16+(1-\eta)x\).

The scripts assert all required exponents, and replay a separate exact rational substituted-value check for each chart, including the reciprocal Jacobian. The residual denominator factors are positive and multilinear on each chart, so their box extrema are at corners. For every chart, transform the exact polynomial numerator to a tensor Bernstein basis on the unit square and split into nonnegative positive and negative coefficient parts. The primitive of each polynomial is evaluated on a dyadic \(64^2\) mesh using only integer Horner evaluation and a common rational denominator; this is the separable precomputation. If box masses are \(m_+,m_-\) and the positive denominator lies in \([d_0,d_1]\), use \([m_+/d_1-m_-/d_0,m_+/d_0-m_-/d_1]\). Convert the rational box interval to binary64 with outward rounding and accumulate outward. Both full hierarchy cold replays took roughly 20 seconds each on the current computer.

## Integrated Taylor remainder over all retained radii

On \(|t|\le \sigma(a)=1/(2\max(1,a))\), the sharp scaled-star estimates in [the comparable exterior proof](remaining_nonplanar_entry10_comparable_exterior.md) give analytic radial bounds \(11925|V|\) for active \(u\) (\(2650\cdot (3/2)\cdot3\)), \(643.5\,a|U|\) for active \(v\) (\(143\cdot (3/2)\cdot3\)). The normalized radial remainder prefactor after the moving sphere area is \(1/(128\pi)\). Put \(k=N+1\). For \(a\le2\) use \(T\le1/64,\ T/\sigma\le1/16\), plus the earlier uniform global norm bounds \(2.1\cdot10^8\) for \(\int|V|\) and \(2.5\cdot10^{10}\) for \(\int a|U|\); replace \(\pi\) conservatively by 3. For \(a\ge2\) use the real outer estimates \(|V|\le143/a^5,\ |U|\le2650/a^5\). Integration of the exact available ratio \(T/\sigma=\min(a/32,1/4)\) gives
\[
 J_u=4^{-k}\left(\frac{1-4^{-(k-2)}}{64(k-2)}+\frac1{128}\right),\qquad
 J_v=4^{-k}\left(\frac{1-4^{-(k-1)}}{512(k-1)}+\frac1{1024}\right).
\]
These respectively represent \(\int_2^\infty a^{-3}(T/\sigma)^k\,da\) and \(\int_2^\infty a^{-2}T(T/\sigma)^k\,da\). Multiply by \(11925(143)/(32\,k(3/4))\) for active u and \(643.5(2650)/(32\,(k+1)(3/4))\) for active v. Add the two small-radius errors described above, which use denominators \(k(15/16)\) and \((k+1)(15/16)\), respectively. Full radial errors are below \(8.707855\cdot10^{-7}\) (active u) and \(5.668047\cdot10^{-7}\) (active v). They are applied to the entire hierarchy prefixes and not to a complementary estimate derived by subtracting an overlapping band.

Run the two stdlib+SymPy replays with arguments `12 u 64` and `11 v 64`. The comparable part is independently covered in the earlier exact angular certificate; no angular or radial interval is reused for an overlapping domain.

## Remaining geometry for a global sign check

Only \(\max(|u|,|v|)<64\) remains. The four joint focal balls of radius \(1/4096\) can already be discarded at a total absolute cost below \(1.03\cdot10^{-5}\); this is a middle-region bound and has not been added to the exterior. The separated focal strips admit the exact Cauchy-Taylor treatment developed earlier. Away from foci the compact projected density admits the integrated \(O(N^{-3})\) Fourier tail including the mixed diagonal; the outstanding task is efficient rigorous evaluation of its signed four-variable prefix on a nonoverlapping atlas. Unlike the exterior, the central region is not of uniformly small inverse radius and has to be retained explicitly. 

[Exact active-u atlas replay](remaining_nonplanar_entry10_full_outer_u.py), arguments `12 u 64`, and [exact active-v atlas replay](remaining_nonplanar_entry10_full_outer_v.py), arguments `11 v 64`. Separate cold full runs reproduced both directed intervals; the previously published comparable interval is disjoint and added exactly once.
