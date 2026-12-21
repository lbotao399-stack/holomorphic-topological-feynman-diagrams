# The complete product-one split fibre is strictly negative at every rate

For the phase-stripped physical H2 wheel,
\[
 F(t,1/t)<0\qquad\text{for every }t>0 .
\]
This covers the entire ordinary three-dimensional split cube on a second, non-diagonal cross-section of outer shapes. It is distinct from the sign of the complete unsigned-period two-dimensional outer integral and does not assert a sign for arbitrary \((a,b)\).

## Exact coverage and standalone cold replays

1. \(0<t\le1/100\) is covered by the existing all-survivor strong-halfplane \(b\ge100\). The independent finite nested two-coefficient endpoint guard `ht-contact-H2-wheel-complete-product-one-small-endpoint-guard-1over100-2026-12-21-replay.py` also rebuilt the source and exited 0.
2. The complete lower bridge \([1/100,3/29]\) is covered by `ht-contact-H2-wheel-complete-product-one-lower-anisotropic-bridge-1over100-to-3over29-2026-12-21-replay.py`: 26 contiguous certified outer bands, 2129 full split refinements, source-cold EXIT0. The compact-coordinate lower endpoint \(5/512\) is strictly below \(1/101\), so there is an overlap with the small guard rather than a gap.
3. The connected interior \([3/29,1]\) is covered by `ht-contact-H2-wheel-complete-product-one-interior-bridge-3over29-2026-12-21-replay.py`: 15 contiguous certified outer bands, 471 refinements, source-cold EXIT0.
4. The exact \(a,b\) exchange invariance of the whole split fibre reflects the entire result to \(t\ge1\).

The compact coordinate is \(r=t/(1+t)\). Upon clearing positive scalings, the star coefficients at \(xy,xz,yz\) are respectively \(r(1-r),r^2,(1-r)^2\), while the angular series parameter is \(q=r(1-r)\). Its uniform series tail is bounded by \(q^{N+1}\) after summing the positive elementary series. Shape-numerator polynomials are cleared as Laurent powers of t before their exact Bernstein conversion. Both star divisions are explicit checked polynomial identities on the physical signed source. Complement averaging is used because it preserves the full split cube and the common denominator for each outer shape. There is no unsupported exchange of split axes at unequal rates.

On nonsingular cells, inverse denominator convex secants and signed beta/Jensen bounds retain all physical rows. On singular cells with side lengths \(d_x,d_y,d_z\), a corner uses the lower weighted star \(\min(c_{ij}d_i d_j)\sum_{i<j}s_is_j\) in unit box coordinates, and a true edge uses the corresponding two coefficients times its nonzero companion coordinate. Thus the beta bounds permit independent y and z refinement scales of order \(r^2\) and \(r\); a cube-only singular subdivision is unnecessary. All outer-shape denominator extrema are directed Bernstein bounds on the exact quartic (product of the two normalized quadratic shape weights), not sampled at a midpoint. The replay verifies exact split area and strict negativity before accepting every outer band.

The full-support pointwise reweighting obstruction proved elsewhere is compatible with this result: negative integrated F on the entire noncompact curve \(ab=1\) does not imply pointwise negativity on that curve or a sign outside it.

All three complete signed-source intervals were independently cold replayed successfully, including the lower anisotropic bridge and every true split cell in its 26-band cover. This is independent of the [strict full diagonal](ht-contact-H2-wheel-complete-diagonal-all-positive-rates-negative-2026-12-21.md). Neither pair of curves determines the full two-dimensional sign or the whole graph integral.
