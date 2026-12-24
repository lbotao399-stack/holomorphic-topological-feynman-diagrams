# Full scaled-ratio merge to 1/3+1/3000

Let h=1/3+1/3000. The physical scaled strip 0<delta<=1/26
corresponds to 1<b<=26/25. For the thin time extension join
0<delta<=1/200 (pinned exact 2075294839792485fe5f370dca5af6f19e484313),
1/200<=delta<=7/400 (two adjacent exact three-eighths cells),
7/400<=delta<=1/40 (already audited/published thin cell),
and the new outer 1/40<=delta<=1/26. All seams are closed on both sides;
the coincident physical face delta=0 stays excluded. The full ratio
theorem through one third is e326245e52f32d3572334ba478e526bc3104806e.
This assembly alone does NOT cover 26/25<b<=6/5 at t>1/3. A full
physical-ratio lower bound needs a separate finite-ratio directed cover
on that remaining slab; do not infer it from the scaled union.

## New outer cell: exact density receipt

The frozen run checks both height upper bounds, positive pressure and
both opposite negative-mass comparisons on the same closed box
delta in [1/40,1/26], t in [1/3,h]. Run audit.py on frozen.log to
check the rational output (no physics replay needed for receipt audit).
The left height is < -135871/10^6 and right height < -11392/10^6.
The left and right margins exceed 189941/10^6 and 33795/10^6.
The compact left subband [17/10,21/10] is fully left of the central
positive-pressure band [2/5,11/10]; the right uses the regularized
true endpoint interval [0,2/5].

Four inherited proof pins and scopes:
1. Negative F(0) throughout the whole physical ratio strip for earlier
   times than the first phase-origin bracket (.61838494,.61838496):
   1dccdb035e4f880cab302945e2853e5a2245a747.
2. Far-right negativity for the separated corrected physical graph:
   d6904950635a75ce40f195b038f2db35d93fe335. Its highest endpoint
   coefficient 8(z-1)^3(1-Q)^2(1+z-2Q) is negative on our compact
   outer box. This supplies eventual negativity, not a new cutoff.
3. Positive source at xi=7/(4 delta) via the final exact Bernstein
   panel of e326245e52f32d3572334ba478e526bc3104806e. Here z=1-delta
   lies in [25/26,39/40], and Q=(1+z)t/(1+t) lies in
   [51/104,79079/160040] subset [49/100,1/2]. The old panel allows
   z in [25/26,1]. Its angular moment omitted-tail proof applies for
   t<=3/8 and xi>=45. Here xi>=91/2; the old reciprocal phase loss
   multiplier 2/91 is met exactly at delta=1/26 and not exceeded.
   The original inequality is strict, so this closed endpoint is valid.
4. Two-turn density and signed Laplace proof above one third:
   2075294839792485fe5f370dca5af6f19e484313. Same scaled density
   chart and structural sign guards. Independent scoped pin/slope
   certificates in ht_scaled_guard_extension give BC>0 and
   AC+BC/2>0 and slopes of the required signs at 2/5 and 11/10
   on the present box. Both exact heights and both mass dominance
   predicates are reconstructed here. The denominator rule changes
   from Q<=1 to 1-delta*lambda<=Q<=1+(3/1999)delta*lambda, since
   c<=(2h)/(1-h) and 2h/(1-h)-1=3/1999. Positive signed
   numerators use lower sqrt(Q), negative ones upper sqrt(Q),
   and the regularized endpoint bracket uses the same outward rule.

The pin/slope/height localization ensures only the central band can
have positive weight. The two distinct negative-side mass dominations
give strict G''<0 for G=exp(-xi)F on both half-rays by monotone tilt.
With negative origin, a positive finite witness, and a negative right
tail, strict concavity gives exactly two real zeros, both positive
and simple. No new origin derivative replay is necessary: the right
secant itself forces G'(0)>0. No claim for nonreal roots.

Independent cold replay passed both fences, both mass comparisons, and source containment. Run `python proof.py`; then append the runner status line `EXIT 0 TEE 0` only after a successful run, and use `python audit.py` on that complete receipt. The project-wide earliest finite discriminant is not moved by this scaled-strip continuation.
