# Thin scaled four-terminal cell: two-root proof assembly

Physical cell: delta in [7/400,1/40], t in [1/3,1/3+1/3000],
so b in [400/393,40/39]. This is a cell assembly, not a statement
about the whole ratio strip beyond one third.

## Structural inheritance

Use the same scaled signed angular pushforward and exact Laplace
argument as the independently cold three-eighths cell documented at
Git commit 2075294839792485fe5f370dca5af6f19e484313. The two-turn
hypotheses in its density script are the strict BC and AC+BC/2 pin guards,
slope upper <0 at angular lambda=2/5, slope lower >0 at lambda=11/10,
and height upper <0 at both fences. The signed two-turn lemma then
confines the possibly positive weighted density to the central band
[2/5,11/10]. Our six fence comparisons reconstruct these predicates
on a single common closed box. The changed Q bound is
1-delta*lambda <= Q <= 1+(3/1999)*delta*lambda, with outward
sign-dependent reciprocal-square-root bounds. The physical chart has
nonzero delta throughout.

- Pins and slopes: the scripts in `guards/` certifies both
  pins through t=1/2 and both slopes through t=3/8 on delta in [0,1/26].
- Left height at lambda=2/5: exact upper < -132061/1000000.
- Right height at lambda=11/10: exact transported upper < -20818/1000000.
- Possible positive central mass P has upper < 10261/1000000.
- The left negative mass over the compact subband [17/10,21/10]
  alone exceeds that P cap by > 217304/1000000.
- The right negative mass, including the true endpoint lambda=0
  with the regularized bracket, exceeds P by > 35456/1000000.

## Source and tails

Use the original source F and G(xi)=exp(-xi)F(xi). Its sign and real-root
multiplicities are unchanged by this positive factor. Git commit
1dccdb035e4f880cab302945e2853e5a2245a747 certifies F(0)<0 on the whole
ratio strip before t=.61838494, covering the present cell. The moving
positive witness xi=7/(4 delta) transfers from the last independently
cold source panel of commit e326245e52f32d3572334ba478e526bc3104806e:
see the separate exact overlap certificate. Git commit
d6904950635a75ce40f195b038f2db35d93fe335 proves the separated negative
right tail via the strict highest endpoint coefficient P3(1).
All parameters in this cell lie in the separated compact rectangle
of that tail theorem. At this cell, the factor 1+z-2Q in P3(1)
is strictly positive since Q=(1+z)t/(1+t) and t<1.

Both negative-mass controls imply G''<0 by the independently
verified signed monotone Laplace argument: for xi>=0 the favorable
negative side is the right endpoint in x, and for xi<=0 it is
the left. The normalization e^(-xi) is common to both. Therefore
G is strictly concave globally; the negative origin, positive
finite witness, and eventual negative right tail yield two
positive crossings. Strict concavity excludes a third real root
and ensures that the first slope is strictly positive and the
second strictly negative (compare each to the positive interior
witness using secant slope inequalities). A separate origin
derivative proof is redundant: at xi=0, right concavity and the
positive witness give G'(0)>0. The attempted direct derivative
replay timed out and supplies no evidence to this assembly.

The two-turn structural hypotheses were checked against the pinned source/density implementation. All the scoped fence and mass calculations, and the exact source containment, were independently replayed.
Do not extrapolate to other ratios, complex phase, or a global
first-finite-discriminant lower bound.

## Replay

From this directory run `python guards/pins.py`, `python guards/slopes.py`, `python right-height/numerator_drift.py`, and `python overlap.py`. For each `right-height`, `left-height`, `left-mass`, and `right-mass` run its `proof.py`. The original bounded runner appends `EXIT 0 TEE 0` after a successful process; the optional `audit.py` reads that complete receipt and checks exact rational inequalities. `source-parent/` contains the pinned earlier cold witness panel used by `overlap.py`; no fresh moving-source compilation is needed. Combine the narrow extension with the previous adjacent certificates below δ=7/400. It does not change the global earliest discriminant bracket.
