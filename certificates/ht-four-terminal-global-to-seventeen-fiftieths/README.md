# Four-terminal full-ratio proof through width t=17/50

The exact dependency joins and cold replays certify exactly two simple positive real phase
roots and no other real roots for the corrected physical source on
1<b<=6/5 and 0<t<=17/50. It is not a statement about complex phases,
the location of the earliest event, or its multiplicity at attainment.

## Same-box exact covers

Join the prior full-ratio theorem through 1001/3000, pinned at
3d0dd1c13028683d959951916399e0d070652d7a, on its upper
closed time seam. The new common t interval is [1001/3000,17/50].

- Finite chart: b in [26/25,6/5], twelve closed ordered b cells from
  the finite .34 proof ledger pinned at
  3d2d44f851d35a3cbb67b793a0686721d0a1d79e. The source witness is actual phase 18
  on the first ten leaves, through b=23/20, and phase 12 on the final
  two; both sides cover the crossover seam. Exact density on these
  same twelve leaves passes two-turn pins, both slope and height
  fences, opposite mass comparisons, and regularized right primitive.
  The finite chart retains c<=1 and xL<=1.
- Scaled chart: set delta=1-1/b. The previously verified near-one
  portion 0<delta<=7/400 already reaches t=3/8, hence covers the new
  .34 interval. Its first near-one cell 0<delta<=1/200 is pinned at
  2075294839792485fe5f370dca5af6f19e484313. The two adjacent cells
  [1/200,1/100] and [1/100,7/400] have exact density and source receipts
  in prior_scaled_adjacent.log, plus the archived coverage checker.
  These earlier cells are also referenced in the scaled-strip assembly
  be92d7467c2a0c64d9332bfce20e014829942700. The fresh exact scaled density receipt certifies the
  remaining two closed cells [7/400,1/40] and [1/40,1/26], both on the
  entire new t box. It checks both pins, signed slopes, negative
  heights, and strict LM>P and RM>P. The corrected denominator bound
  is 1-delta*lambda <= Q_density <= 1+delta*lambda/33, since c<=34/33.
- Scaled actual positive source: xi=7/(4 delta). For delta>=7/400
  in the new time band, if Q_source<=1/2, the last old exact panel
  of e326245e52f32d3572334ba478e526bc3104806e applies on the entire box:
  z>=25/26, Q_source>=51/104>49/100 and xi>=91/2. If Q_source>1/2,
  t<=17/50 forces z>33/34; delta>=7/400 gives z<=393/400, and
  Q_source<=(1+393/400)*(17/67)=13481/26800. The fresh exact missing
  panel covers this box, including Q=1/2. Its reciprocal-phase cap
  1/xi<=2/119 and strict rational source margin >7 were checked.
  These two branches cover all Q_source values without a gap.

Thus b=26/25 (delta=1/26) is the same closed physical seam in both
charts, t=1001/3000 is closed in both the prior and new results,
and b=1 remains physically excluded. The density/laplace charts
cover the same parameters as the source witnesses.

## Final phase and strict-time implication

The pinned original sign-variation and Laplace argument from
e326245e52f32d3572334ba478e526bc3104806e and its three-eighths scaled
precedent 2075294839792485fe5f370dca5af6f19e484313 gives strict global
concavity in phase of G=e^(-xi)F from the two opposite-side mass
comparisons and the unchanged two-turn hypotheses. Negative F(0)
on this time range is independently pinned at
1dccdb035e4f880cab302945e2853e5a2245a747; the eventually negative
separated right tail follows from d6904950635a75ce40f195b038f2db35d93fe335.
Together with a finite positive witness they imply two positive simple
crossings and exclude every other real root. No direct origin
derivative sign replay is required.

The compact attained earliest finite-event result at
d6904950635a75ce40f195b038f2db35d93fe335 then yields the strict
bound T_*>17/50, not merely a weak lower bound, since the closed
time t=17/50 is included in the exclusion and T_* is attained.
The independent actual upper fold witness preserves T_*<.8153
at 2b123aae3b8222da25f0b8df1320835f7e4f2446. Both new scaled density leaves, the three-stage exact scaled source certificate and the archived adjacent coverage were independently replayed. The finite branch has its own complete twelve-cell replay.

Run `python audit_scaled.py` and `python prior_scaled_adjacent_coverage.py prior_scaled_adjacent.log` from this directory. `density.py` is the exact new scaled density check. `source/compile_u.py`, `source/compile_raw.py`, and `source/check.py` regenerate and check the frozen source polynomials in that order with fresh temporary output paths; compare to the supplied exact JSON baselines.
