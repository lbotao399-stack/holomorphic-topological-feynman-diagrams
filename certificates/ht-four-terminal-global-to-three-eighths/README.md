# Full four-terminal ratio strip through t=3/8

Frozen exact proof assembly for independent replay and review.
The new common closed time band is [9/25,3/8], joining the prior
published full-ratio theorem through 9/25 at
e49be8d5b9e876a50a76378d9b135788d9b81a19. The physical ratio is
1<b<=6/5; the coincident face b=1 is excluded.

## Closed finite and scaled covers

- For finite b in [26/25,6/5], the twelve closed adjacent ratio
  leaves in density_cover.py and source_cover.py agree exactly.
  Every density leaf checks both two-turn pins, the signed slopes
  and heights, right primitive, and two opposing exact mass
  comparisons. No Q_density<=1 shortcut is used below b=6/5 at
  the new top time. True directed finite xL bounds apply with
  cmax=153/133. Low/middle angular chart [4/5,1] and high chart
  [3/5,1] are distinct and each contains its full integration use.
- Finite actual source phase18 is positive on the first ten
  leaves through b=23/20; actual phase12 on the final two, with
  the crossover closed on both. The previously SHA-pinned
  integer phase polynomials are unchanged; the exact error check
  for both phases was recomputed with beta=27/50 and finite source
  Q<=153/286. Strict net sign, including the enlarged fourth-order
  remainder, is checked separately from the verified error budget.
- Scaled delta=1-1/b: the old initial exact cell
  2075294839792485fe5f370dca5af6f19e484313 and old archived adjacent
  cells cover 0<delta<=7/400 through *exactly* 3/8, sufficient at
  the closed upper endpoint without extrapolation. New two density
  leaves [7/400,1/40],[1/40,1/26] cover the rest of the common
  time box with strict shape and two mass comparisons; their exact
  denominator square-completion controls use cmax=2379/2021 and
  237/203. The new scaled source panel covers z=[25/26,393/400],
  Q_source=[27/52,2379/4400] with the strict exact rational
  corner-minus-loss >7/2. The actual phase is xi=7/(4delta),
  so 1/xi<=2/91 and the original moment estimate holds up to
  t=3/8 inclusive. It uses no finite beta approximation.

All lower/upper time faces and ratio faces are closed where physical:
delta=7/400,1/40,1/26; b=26/25 joins finite and scaled; and t=9/25
joins the older global result. No use of the unphysical delta=0
face is needed. Density and witness intervals are exact common covers.

## Root count and strict event bound

The exact two-turn signed Laplace argument pinned by
e326245e52f32d3572334ba478e526bc3104806e yields globally strict
concavity of G=e^(-xi)F in real phase from both opposing mass
comparisons. Negative F(0) follows from
1dccdb035e4f880cab302945e2853e5a2245a747 and the eventually negative
separated right tail from d6904950635a75ce40f195b038f2db35d93fe335.
Together with the new strictly positive witness on every pin,
there are two positive crossings, both simple, and no other real
roots. This concerns the same corrected physical source, not a
transported sign or an amplitude at a different phase normalization.

The compact first finite-event theorem at
d6904950635a75ce40f195b038f2db35d93fe335 proves attainment over
a domain with time cap 41/50. Since the verified closed new
cap 3/8 is excluded, attainment yields strict T_*>3/8. The
actual independent upper fold T_*<.8153 at
2b123aae3b8222da25f0b8df1320835f7e4f2446 is unchanged.
No first-location, multiplicity, ordinariness or nonreal claim.

Receipt-only audits: python density_cover.py; python source_cover.py;
python audit_scaled.py; python prior_scaled_adjacent_coverage.py
prior_scaled_adjacent.log. No GitHub action.

All eight independent cold sign stages exited zero and matched the exact archived numerical receipts (excluding wrapper EXIT lines); all four exact coverage reviewers passed. The source checkers use the immutable previous phase12, phase18, scaled raw, and omitted-bound U artifacts with internally verified SHA-256 checks. No signs are borrowed past their proved closed region.
