# Complete phase-origin pin census on every physical fixed-q line

For the corrected regularly normalized physical four-terminal source on 0<q<1 and max(0,2q−1)<z<1, classify the **pin zeros of the phase-origin value F_s(0)**. Let q_O∈(.907502803,.907502804) be the published collision-origin threshold `(8q−1)m(q)=4`, with the tilt mean m(q). Then:

- For 0<q<q_O there are exactly two simple zeros in z, o_-(q)<o_+(q), with physical origin-value sign order −,+,−.
- For q_O≤q<1 there is exactly one simple zero in z, o_+(q), with sign order +,−.
- The phase-origin zero at q=q_O and z=2q_O−1 is on the *excluded* physical collision endpoint; no extra physical pin root is counted there.

Both unique branches are analytic on their respective q intervals. Simplicity here is in the **pin variable z**, and does not assert that F_ξ(0) never vanishes on those global branches. Nothing about all bounded phase zeros or complex roots follows just from this origin-value census.

## Exact source reduction and Bernstein shape

Reduce the finite corrected angular numerator at ξ=0 into the complete arcsine tilted K and E basis and substitute E/K=1−q m(q). The replay reconstructs the source and obtains
`(1+z)^5 F_s(0)/K(q) = (1+z)^2(1+z−q)^2 P_O(q,z,m(q))/(3q)`,
where P_O is a quartic in z linear in m. All multipliers are positive in the physical domain. The replay constructs this expression directly from source coefficients; no sample at q=162/215 is extrapolated.

For q≤1/2 use degree-four Bernstein on z∈[0,1]. Its first coefficient is strictly negative, third and fourth positive, fifth negative; the second is arbitrary. The first and third sign estimates are exact rational q charts after writing m=1/2+q U. The function U is increasing: in its positive-series ratio each coefficient divided by the corresponding denominator coefficient is `(2j+1)^2/[8(j+1)(j+2)]`, strictly increasing in j, so its derivative is a positive covariance. This permits endpoint rational intervals and resolves the q→0 cancellation without sign assumptions near zero. The fourth coefficient is `2q(1−q)[11+(11−10q)m]`, positive, and the fifth is `48(1−q)^2[1−2(q+1)m]`, negative.

For q>1/2 map the full physical z interval to y∈[0,1] by z=2q−1+2(1−q)y. The first coefficient has the sign of (8q−1)m−4. The last is strictly negative. Coefficients three and four have signs of `A_2−B_2 m` and `A_3−B_3 m`, with
`A_2=76q−43, B_2=152q²−93q−8, A_3=35q−12, B_3=58q²+13q−24`.
If B_2≤0 then A_2−B_2 m>0 by the exact bound with m≥1/2. If B_2>0 then q>2/3 and B_3>0, and the positively certified determinant `A_2B_3−B_2A_3>0` gives A_2/B_2>A_3/B_3. Thus coefficient three being nonpositive forces coefficient four strictly negative. Whenever the first coefficient is nonnegative, q≥q_O>9/10, and the second is strictly positive: its reduced row is `A_1−B_1m`, B_1>0 and `A_1−B_1=4(1−q)(4q−1)(7q−3)>0`. These signs give at most two roots when the first coefficient is negative, and at most one when the first is nonnegative, counted with multiplicity by the Bernstein/Descartes variation rule.

Existence of two in the first regime uses a strict interior positive origin witness. The exact replay gives it at z=7/10 for every 0<q≤7/10, and at z=q for 7/10≤q≤.908 (covering q_O). These are genuinely physical points. The sign boxes use positive elliptic series bounds at rational q endpoints and joint exact polynomial Bernstein coefficients, not phase sampling. In the second regime strict initial positivity follows from the first coefficient or positive second coefficient at equality, and the right coefficient is negative. Saturation of the variation bounds proves all stated pin roots simple.

## Endpoint geometry and separation from C near q=1

At q=0 the analytic reduced quartic P_O/q has limit `−3(z+1)(225z³−93z²−61z+1)/8`. The two positive simple roots have exact rational isolation in the replay, approximately .01601745 and .76163225, and are the limiting origins at the excluded t=0 boundary. The early branch exits into the collision endpoint as q↑q_O: the first Bernstein coefficient increases transversely there, and the second gives the nonzero inward y derivative, so the distance to the excluded boundary vanishes linearly.

For q↑1 let δ=1−q and r=1−m(q). With z=2q−1+2δ y, the normalized limit P_O/[4δ²] at q=1 is `4[18m y²−37m y+7m−18y²+25y−4]`. The late origin thus shares the leading 1/4 y-limit and first 3r/32 correction with the lower C event. The next difference is nonzero. Compare the previous finite-part normalized polynomial P_C/[4δ²]: at q=1 the difference `(P_O−3P_C)/(16δ²)` is exactly r(4y−1). At the lower C branch y_C=1/4+3r/32+O(r²+δ), this equals (3/8)r²+O(r³+δ), while the origin y slope of P_O/[16δ²] is −12+O(r+δ). Thus
`o_+(q)−d(q)=δ r²/16+O(δ r³+δ²)`.
It is strictly positive for q sufficiently close to 1: the tilted mean gap r has at least logarithmic size, because its positive numerator is bounded below and its normalizing elliptic mass grows at most logarithmically. In particular δ=o(r²). This asymptotic separates the late origin and escape surfaces despite their matching lower-order terms; it does not assert that they never cross at intermediate q.

Author exact symbolic/rational replay EXIT0. The only imported endpoint theorem is the published normalized collision-origin threshold.
