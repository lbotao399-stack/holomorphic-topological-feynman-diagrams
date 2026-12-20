# Completed strict high-radius hierarchy within the regular middle

Consider the regular middle band \(1\le a=\min(|u|,|v|)\le8,\ 8a\le R_{\max}<64\), with retained focal distance \(b=|\mathrm{retained}-p|\ge1/8\), both radial orders and all directions. The regular condition excludes all fixed/adaptive focal boxes, and it is disjoint from the preceding high-low middle block with \(a\in[1/8,1]\), apart from a null boundary. It also shares only null-radius boundaries with the earlier ordinary full-sphere boxes whose max radius is at most 8.

This entire chart has certified net \([6.4557137,10.6763620]\,10^{-5}\). Its **conditional negative mass after radial/angular projection** is bounded by \(8.776323\cdot10^{-6}\). With the previously certified low-retained-radius block, this completes the whole regular middle strict hierarchy \(8\le R_{\max}<64,\ R_{\max}\ge 8a\); all other such high-max points where the retained focal distance is below \(1/8\) had already been assigned to completed adaptive focal strips. Combined net on this completed chart is \([8.8367105,17.1078856]\,10^{-5}\), and combined absolute conditional negative mass is below \(2.729405\cdot10^{-5}\).

## Variable radial upper endpoint and positive prefix

Use the exact same angular coefficient table as the prior high-low block, with active inverse radius \(1/64<t\le1/(8a)\) now. Active-u coefficients after the exact degree-zero sphere cancellation use \(dt/t\) and radial factor \(((8a)^{-k}-64^{-k})/k\); active-v coefficients use \(dt\) and \(((8a)^{-(k+1)}-64^{-(k+1)})/(k+1)\). Retain degrees 11 and 9 respectively. Clear common powers of \(a\) and combine signed numerators using the common base denominator \(a^5b^4(1+a+b)^5\) from the previous proof, multiplying by the extra \(a^{11}\) from the variable endpoint. The affine weight per retained \(da\,db\) is included as \(1/64\).

The seven retained charts are a-bands \([1,9/8],[9/8,3/2],[3/2,2],[2,3],[3,4],[4,6],[6,8]\). In each, \(b\) ranges between \(\max(1/8,a-1)\) and \(a+1\), so map to the unit square by a linear a-coordinate and b interpolation between those graph endpoints. The common combined numerator is **Bernstein nonnegative on all seven full charts**; the minimum is exactly zero where the active radial interval closes at \(a=8\), and every other full-band coefficient check has strictly positive minimum. The normalized prefix interval with \(64^2\) retained dyadic boxes per chart is \([7.3333459364,9.7987296952]\,10^{-5}\). Its negative mass is exactly zero before the radial omission, not merely a sampling estimate.

## Remainder and scope

At fixed retained \(a\ge1\), complex radius \(\sigma=1/(2a)\) keeps both rescaled active stars in radius \(1/2\), and \(T/\sigma=1/4\) with \(T=1/(8a)\). The mixed normal modulus is at most 3; the same source-star analytic factors \(8064|V|\) for active u and \(504a|U|\) for active v apply. Use \(T\) explicitly in the latter's \(dt\) remainder. Retained determinant majorants are integrated over the exact rational charts with \(32^2\) interval box upper bounds. Both lane tails sum to \(8.776322088\cdot10^{-6}\); the proof bounds the L1 remainder, hence a possible true negative conditional mass is no larger. The short endpoint-zero at \(a=8\) needs no angular correction; the absolute tail proof can extend the radial lower limit to zero as a conservative bound.

The replay takes argument `64` and took about 40 seconds cold. It regenerates the same exact rational angular coefficients and checks numerator-sign bounds and outward cubature directly. This chart plus the lower-a chart account for a large share of the formerly suspected negative high-radius region after conditioning, not all partly separated or comparable compact radii. The full graph's sign remains open.


Exact replay source: [`remaining_nonplanar_entry10_strict_hierarchy.py`](remaining_nonplanar_entry10_strict_hierarchy.py).
