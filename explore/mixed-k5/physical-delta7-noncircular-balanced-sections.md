# Universal noncircular balanced collision sections for the physical δ⁷ logarithm

Canonical mixed \(K_5\), actual hyperbolic weights, moving factors and angular deficit \(1-J\). This is a local tube statement with the full center integrated; it does not change the overall period enclosure.

Let \(S_y,S_u\) be two bounded positive-area tangent sections assigned to the two labeled sites, scaled into a common small normal chart by \(\delta\). They may already include different fixed radial scale factors. Assume that each is invariant under rotation by a quarter turn about the center. No circular boundary or radial symmetry is required; squares, quartic superellipses, annuli and finite unions of suitable fourfold domains qualify. The same conclusion holds for centrally symmetric sections after averaging their common orientation over all rotations. Write \(m_{k,j}=|S_j|^{-1}\int_{S_j}|A|^k dA\), site \(j=y,u\).

Then the physical \(\delta^7\log(1/\delta)\) coefficient, after removing
\(128\sqrt\pi I_0 |S_y||S_u|\), is exactly
\[
 {\cal K}_{\rm sec}=
 \frac{-295m_{3,y}-197m_{2,y}m_{1,u}
              +235m_{1,y}m_{2,u}+137m_{3,u}}{2352}.
\]
The same exact \(\delta^5,\delta^6\) angular expansions apply integrated over these sections, with the appropriate tangent-domain coefficients. The \(\delta^7\) remainder after the log is \(O(\delta^7)\) for any fixed bounded sections; for homothetic sections the bounds retain the smaller section's area factor uniformly as its aspect tends to zero, as in the disk proof.

### Why these shape hypotheses suffice

Put \(r=|A|,\ s=|B|,\ T=r+s,\ d=|A-B|\). The cubic moving-plus-angular coefficient is universally \(T(3d^2+2T^2)/96\). Quarter-turn averaging at fixed radius sends each vector to zero, and hence the \(A\cdot B\) term in \(d^2\) contributes zero with the separable radial weights in \(Td^2\). Thus its normalized moments are
\[
 \mathbb E[Td^2]=m_{3,y}+m_{3,u}+m_{2,y}m_{1,u}+m_{1,y}m_{2,u},
 \qquad
 \mathbb E[T^3]=m_{3,y}+m_{3,u}+3m_{2,y}m_{1,u}+3m_{1,y}m_{2,u}.
\]
The hyperbolic area correction contributes \(\mathbb E[T(r^2+s^2)]/12\), in the same normalization. No cross-distance curvature logarithm arises by the exact fixed-\(T\) derivative control.

The center-site second-order contribution contains the two separate Hessian contractions and the product of site gradients. The gradient product integrates to zero against the leading radial sum \(T\) by independent vector cancellations. A symmetric rank-two tensor invariant under a quarter-turn is scalar, so both weighted second moments of each section (ordinary and weighted by radius) project the remaining Hessians onto their trace. The site terms are precisely
\[
 \frac{S_y^{\rm cen}}8(m_{3,y}+m_{2,y}m_{1,u})
   +\frac{S_u^{\rm cen}}8(m_{3,u}+m_{1,y}m_{2,u}),\qquad
 S_y^{\rm cen}=-409/196,\ S_u^{\rm cen}=-121/196 .
\]
These are the exact Busemann diagonal averages already audited, so no new center integrals are introduced. Central symmetry alone still kills the vector moments; if the sections lack scalar second moments, averaging their common orientation projects each Hessian contraction to its trace while preserving \(T,d\). The same formula therefore applies to that orientation average. Without either second-moment condition or rotation averaging, traceless Hessian terms can remain and are not covered. Combining the three contributions gives the asserted four rational constants.

### Balance and shape dependence for scaled copies

For the same underlying section \(S\) scaled by \(a,b\) at labeled sites, write its unscaled radial moments \(m_k\) and \(\eta=m_1m_2/m_3\). Then \(0<\eta\le1\): use nonnegative covariance of radius and radius squared to obtain \(m_3\ge m_1m_2\). The normalized coefficient is \(m_3/2352\) times
\[
 -295a^3-197\eta a^2b+235\eta ab^2+137b^3 .
\]
If \(y\) has the larger scale \(a=1,b=\rho\le1\), this is bounded above before scaling by
\(-295+38\eta\rho+137\rho^3\le-120\).
If \(u\) is larger, put \(a=\rho,b=1\). The zero solves
\[
 137+235\eta\rho-197\eta\rho^2-295\rho^3=0 .
\]
The left side divided by \(\rho\) is strictly decreasing from \(+\infty\) on \(\rho>0\), and the numerator is negative at one; hence there is exactly one balance ratio in \((0,1)\). It is strictly increasing with \(\eta\), because the derivative of the numerator with respect to \(\eta\) at fixed \(\rho\in(0,1)\) is the strictly positive \(\rho(235-197\rho)\). It lies above \((137/295)^{1/3}\) and at most at the unique root with \(\eta=1\). At the balance the entire \(\delta^7\log(1/\delta)\) contribution disappears, but, after the known lower terms are removed, only an \(O(\delta^7)\) bound remains here; the finite \(\delta^7\) coefficient need not vanish.

For the unit disk, \(m_k=2/(k+2)\) and \(\eta=5/6\), reproducing the previous exact disk polynomial. For the square \([-1,1]^2\) (a common rescaling to fit a unit chart leaves \(\eta\) invariant),
\[
 \eta_{\rm square}
 =\frac{40(\sqrt2+\log(1+\sqrt2))}
        {9(7\sqrt2+3\log(1+\sqrt2))}.
\]
Indeed an angular octant gives \(m_k=2\int_0^{\pi/4}\sec^{k+2}\theta\,d\theta/(k+2)\), so the quoted value is elementary. As a consequence the balanced aspect genuinely changes with cross-section shape; it is not an angular kernel singularity or a universal disk number.

