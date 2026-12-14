# Independent local and real tests for constant mixtures

For [144, 95 and 76](../../explore/circuit-general/bulk3-angular/four_readings.md)
I used the reverse basis of the [single-coefficient
check](2026-12-13-z5-extra.md). Each published quartic is in the
five-dimensional span of the maximal minors. A nonzero rational
combination of those minors is realizable up to scale by choosing
four rows perpendicular to the corresponding signed kernel vector.

I enumerated all projective classes directly over the prime-square
rings. With $p$ the prime the canonical representatives are
$(1,a,b),(pa,1,b),(pa,pb,1)$, ranging each free coordinate over all
residues and each multiple of $p$ over the $p$ distinct multiples.
There are no quartic zeros among 30,927 classes modulo 169, 16,093
modulo 121, or 88,723 modulo 289. This excludes primitive integer
zeros.

A real determinant preserving rank would have to vanish only at
finitely many points, so it would have zero gradient at each of
those points. In the chart $a=1$ I inverted the supplied root brackets
and verified a sign change of the independently computed eliminant
inside each disjoint interval. Append the quartic evaluations at each
of the two stated test directions to the four derivative rows at the
two bracketed roots. For each resulting square matrix the Taylor
expansion at the two midpoints bounds every entry of the error by a
nonnegative matrix $E$. If the midpoint matrix is $M$, the maximum
row sum of $E|M^{-1}|$ is strictly below one, with absolute values
taken entry by entry. Thus the straight segment from $M$ to the
true matrix is nonsingular throughout, and the determinant has the
midpoint sign. The signs in this basis are negative then positive
for each graph. In particular the derivative constraints have rank
four, and the resulting unique possible quartic up to scale changes
sign. A real projective plane punctured at finitely many points is
connected, ruling out such a quartic. Over an algebraically closed
field the restriction to a projective line avoiding the ten points
already rules out four mixtures.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-four-readings.py | cmp - 2026-12-13-four-readings.json
~~~
