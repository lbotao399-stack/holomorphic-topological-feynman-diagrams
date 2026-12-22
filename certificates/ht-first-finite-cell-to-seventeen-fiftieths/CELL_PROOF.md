# Complete first finite cell through t=17/50

On 26/25 <= b <= 209/200 and 1001/3000 <= t <= 17/50,
the corrected four-terminal source has precisely two simple positive
real roots and no other real root. This is one cell, not a
further global first-finite-discriminant bound.

Density replay recomputes positive two-turn pins, both signed slopes
and two negative heights, regularized right primitive sign, and
left/right negative mass dominance over the same central positive
pressure. The smaller exact mass margin is greater than 77306/10^10.
Since t<=17/50<13/38<=b/(b+2), the finite denominator xL<=1
and the same directed signs/rounding remain valid.

The true source at phase 18 is positive. The exact first finite-cell
moment builder and coefficient artifact from published pin
033d6d635ee26c9cf9b3c8bc59b176a567a35f66 are reused unchanged.
The precise coefficient archive is internally SHA-pinned by source.py.
The larger phase chart ends at k=17/67, where Q=(1+z)k<=867/1742<1/2
throughout the cell. This preserves the earlier angular omission and
coefficient-floor error guard. The directed cubic Taylor/one-axis
Bernstein check includes a fourth-order remainder below 31 and still
gives normalized source lower >1397928, far above the inherited
1e-6 acceptance threshold. Positive angular normalization and the
physical source phase are unchanged.

Use the inherited two-turn shape and two-sided signed Laplace lemma
as in e326245e52f32d3572334ba478e526bc3104806e. The two negative
mass dominations imply strict global concavity of G=e^(-xi)F.
The negative origin is inherited from
1dccdb035e4f880cab302945e2853e5a2245a747, which excludes an origin
event before .61838494. The eventual separated negative right tail
follows from d6904950635a75ce40f195b038f2db35d93fe335.
Together with F(18)>0, these certify two positive crossings with
strict nonzero slopes and no other real crossing. No separate
origin derivative sign computation is needed.

The lower time edge is closed and joins the previous global
thin-ratio result. No other ratio above 1001/3000 is asserted here.
Receipt checks: audit_density.py density_frozen.log and
audit_source.py source_frozen.log.
