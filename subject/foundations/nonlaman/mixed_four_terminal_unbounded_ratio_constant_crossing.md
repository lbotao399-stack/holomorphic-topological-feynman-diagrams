# Global finite-pin constant-channel classification on the unbounded strip b/a≥3/2

Write b=b_original/a≥3/2 and t=b_original/c_original∈(0,1) for the named separated middle matched source. Let b_C be the already certified collision-onset ratio ≈1.53320257820844. Then throughout this **unbounded** ratio strip:

- For 3/2≤b≤b_C, the stripped finite-part constant C is strictly positive at every finite t.
- For b>b_C there is exactly one simple finite-pin zero t_*(b), always in (4/5,1); C is positive below and negative above. The curve t_*(b) is analytic and strictly decreasing on this whole ray, extending to t_*(b_C)=1 in the collision limit.
- The large-ratio limit is t_∞∈(3480218811/4294967296,139208752441/171798691840), approximately (0.8103015858214349,0.8103015858272556), and is uniquely determined by m(t/(1+t))=(t²+10t−7)/(1+t)².

For b>b_C, b is above the previously proved sharp decreasing-density threshold, so in this range the reweighted source G has one simple real inflection exactly when t<t_*(b) and none at or above t_*(b). No claim about all H zeros or the full h-monodromy is intended. For 3/2≤b below the sharp density threshold, C>0 is a separate statement and does not prove general density monotonicity.

## Unbounded coefficient certificate

Use the exact finite-part row from the previous band proof: sign C is opposite that of A+B m, with
A=b(b−1)(bt²+10bt−7b+5t²−2t−7),
B=−b³t²−2b³t−b³−12b²t²+10b²t+6b²+15bt²−18bt+7b+10t²−14t,
m=m(q), q=(b+1)t/[b(1+t)], under the tilted arcsine measure. The bound 1/2≤m<61/100 holds throughout the strip because q≤5/6 (certified ratio at 5/6); on t≥7/10 the lower bound improves to 53/100 since q≥7/17 and the certified ratio at 7/17 exceeds that value.

Each following polynomial check substitutes b=3/2+h and certifies all coefficients of powers of h in the t-Bernstein basis, so it is valid for every h≥0, not only bounded b boxes. On the consecutive early intervals [0,1/2], [1/2,7/10], [7/10,4/5], check −A−m_min B and −A−(61/100)B positive with m_min=1/2,1/2,53/100 respectively. The minimum pairs of coefficients are (177/64,87/160), (191/200,12729/10000), (193/2500,841/2500). Interpolating the bounds on m proves C>0 for t≤4/5.

On t∈[4/5,1] define D_t=−A_tB+AB_t and D_b=−A_bB+AB_b. The exact lower coefficient bounds are
−B_t≥18/5,    D_t−B²/2≥113/8,    D_b≥1.
The same covariance argument gives 0<m_t≤q_t/[8(1−q)]≤125/324<1/2. Thus r=−A/B has r_t>m_t and r_b>0 wherever B≠0, while m_b<0. The check on B_t makes B strictly decreasing; at t=1 it is negative, as follows directly from the collision row (B(b,1)=−4(b+1)(b−1)²).

## The possible rational pole is not a physical crossing

If B>0 at t=4/5, early C>0 means r>m there. The difference r−m strictly increases until B first vanishes, so there is no C zero on that positive-B segment. At B=0, D_t=A B_t>0 while B_t<0, hence A<0: C is strictly positive there, not indeterminate. It remains positive just on the negative-B side. If B≤0 already at t=4/5 use either this argument at equality or start directly with the early positive value. On the segment with B<0 the sign of C is the sign of m−r, and this difference strictly decreases. It has precisely one simple zero exactly when its value at t=1 is negative, and no interior zero if the value at t=1 is zero or positive.

The collision sign is that of m((b+1)/(2b))−b/(b+1), strictly decreasing in b and zero only at b_C by the previous exact ratio checks. This proves the global classification. At an actual crossing B<0 and both ∂t(r−m),∂b(r−m) are positive, so the implicit-function theorem gives the analytic decreasing curve globally (no poles on the crossing curve itself).

As b→∞ the curve is monotone and bounded in [4/5,1]. On this compact t interval the leading terms after division by b³ give r→(t²+10t−7)/(t+1)² uniformly and q→t/(1+t). Passing to the limit in the crossing equation yields the stated condition; it has a unique solution because r_∞'=(24−8t)/(1+t)³≥2 while the same covariance bound gives a much smaller derivative of the mean. Opposite signs at the endpoints and the rational bracket were checked by positive series enclosures and 35 exact bisection steps. No numerical fitting is used.
