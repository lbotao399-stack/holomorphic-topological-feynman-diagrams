# Certified cancellation in a dominant high-low regular chart

Take both radial orders with active radius \(8\le R_{\max}<64\), retained radius \(1/8\le a\le1\), and retained distance to marker \(b\ge1/8\). The full moving sphere and full allowed retained orientation are used. These regions lie in the prior regular compact complement: the active radius is too large for any focal strip, and both retained focal distances are at least \(1/8\). They are disjoint from the entire exterior, the both-radii-at-least-8 annulus, all focal certificates, and all previously covered full-sphere bands (largest radius at most 8, up to a null boundary).

The certified net contribution, using separate exact \(u,v\) prefixes, is
\[
 [2.3809968,6.4315236]\,10^{-5}.
\]
A common-denominator conditional sign decomposition also bounds the **absolute negative mass**, after integrating both radial orders, the active angle and inverse radial variable and the orientation, by \(1.851773\cdot10^{-5}\) on this chart. This is a bound on the negative part of that *conditioned two-variable density*, not the absolute value of its preprojected negative occupation. It is enough to account for this chart in a full signed partition. It is **not** a bound on the negative part of the whole unintegrated middle complement.

## Exact net and sign decomposition

Use the existing exact far-hierarchy polynomial engine with active inverse radius \(t\) and \(\widehat U,\widehat V\), except integrate \(1/64<t\le1/8\). Since retained \(a\le1\), both satisfy the eight-to-one hierarchy throughout; no angular mask on the active sphere appears. Degree-zero active-u cancels as previously (full-sphere cancellation before \(dt/t\)). Integrate active-u coefficient \(k\ge1\) with \((8^{-k}-64^{-k})/k\), and active-v degree \(k\ge0\) with \((8^{-(k+1)}-64^{-(k+1)})/(k+1)\). Use degrees 11 and 9 respectively.

In ordinary retained \((a,b)\) coordinates their conditional prefix densities are \(P_u/(64 a^5b^2P^3)\), \(P_v/(64 a^4b^4P^5)\), \(P=1+a+b\), with \(P_u,P_v\) the exact radially integrated numerator polynomials from the original hierarchy recurrence. The common prefix is therefore
\[
 \frac{P_u b^2 P^2+aP_v}{64a^5b^4P^5}.
\]
Use four retained \(a\)-bands \([1/8,1/4],[1/4,1/2],[1/2,7/8],[7/8,1]\); \(b\) below is \(\max(1/8,1-a)\), and above \(1+a\). The rectangle-to-trapezoid maps are simultaneously affine/bilinear and their Jacobians are kept in the exact numerator. Exact tensor Bernstein coefficient splitting yields positive and negative polynomial parts. On each \(64^2\) dyadic subgrid, integrate those parts exactly and bound their inverse positive denominators by box corners. The aggregate prefix interval is \([3.8492133646,5.0146749641]10^{-5}\), and the integrated negative prefix part is bounded by \(3.066364\cdot10^{-6}\). In the two large retained bands \(a\ge1/2\), the zero-free prefix positivity is certified directly by strictly positive Bernstein coefficients on the full atlas cell. Separate net enclosures without cancellation recoupling are slightly sharper: u-active \([1.4284442,34.5428158]10^{-6}\), v-active \([22.3815239,29.7724194]10^{-6}\), summed above.

For the radial omission use Cauchy disk \(|t|\le1/2\) and the exact analytic star bounds \(|\widehat U|\le1792,|\widehat V|\le112\). At retained \(a\le1\) the normal modulus on the disk is at most 3. The active-u source factor is bounded by \(3/2\); active-v by \(3a/2\). The respective analytic majorants are thus \(8064|V|\), \(504a|U|\). Integrate them over the four retained trapezoid charts with exact rational box upper bounds (32 subdivisions per axis), applying the sharper retained determinant estimates from the focal-strip note. For active u integrate the Cauchy remainder against \(dt/t\) only after its exact angle cancellation, and for v against \(dt\). Bound by extending the lower radial endpoint to zero in the **absolute remainder only**. The separate tails are below \(1.439683\cdot10^{-5}\) and \(1.054538\cdot10^{-6}\), combined below \(1.545137\cdot10^{-5}\). The true conditional negative part is bounded by the prefix negative majorant plus this integrated absolute error. No pointwise sign in the original higher-dimensional integrand is asserted.

## Why this chart first, and what remains

A coarse projected Sobol/azimuth scan was used **only to choose a deterministic ordering** of disjoint radial tiles: on the previously unintegrated symmetric compact remainder, max-radius 8–64 and min-radius below 1 repeatedly held roughly half the exploratory negative mass although its net was small. The present exact rational certificate demonstrates its net instead of using that exploratory information as a bound; the two kinds of negative mass must not be confused. The same exploratory scan suggests the largest remaining positive net is around the whole intervals \(1.5\le\min(r,s)\le2,\ 2\le\max(r,s)\le3\), while higher radial charts with min radius above 1 still contain negative occupation. Neither claim gives a certified bound or error on those charts. They are the next deterministic targets.

The combined replay takes argument `64` and executes in roughly 53 seconds cold. The two separate replays take `11 u 64` and `9 v 64`. All generated projected numerator coefficients use exact rational arithmetic; these are restricted regular middle domains and do not replace the exterior. No full sign conclusion.


Exact replay source: [`remaining_nonplanar_entry10_high_low_combined.py`](remaining_nonplanar_entry10_high_low_combined.py), [`remaining_nonplanar_entry10_high_low_u.py`](remaining_nonplanar_entry10_high_low_u.py), [`remaining_nonplanar_entry10_high_low_v.py`](remaining_nonplanar_entry10_high_low_v.py).
