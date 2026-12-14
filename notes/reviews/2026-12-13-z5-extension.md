# Two more initial dipoles and the weighted rank bound

[Independent replay](2026-12-13-z5-extension.py) and
[output](2026-12-13-z5-extension.json) for the
[compressed forest calculation](../../explore/circuit-general/bulk3-angular/unit_151.md)
and [polynomial weight theorem](../../explore/circuit-general/bulk3-angular/direct_means.md).

## The two charts

The earlier [initial dipole checks](2026-12-13-z5-end.md) apply
with the same orientation $8\to9$. I checked all fourteen first
integrations and the single square at coordinate 11 on each graph,
using 10,400 and 31,850 grounded solves respectively. Grouping
omitted edges by their counts on the nonsingleton chains preserves
the transfer exactly, since adding their multiplicities and
decreasing the marked power by one gives the same Dirichlet
exponents on each chain. For the sign the insertion contributes
$(8h-4)/9$ with $h$ the omission indicator of edge 15. Both
inverse charts, all proper cuts, both angular tests and all real
Euler coefficients pass. The counts include the square.

| Graph | Trees | Positive first | Negative first | Plane rows | Euler coefficients |
|---|---:|---:|---:|---:|---:|
| 151 | 1,251 | 30 | 18 | 179,260 | 2,640 |
| 146 | 1,299 | 31 | 17 | 195,399 | 3,660 |

The reverse-order independent rows have labels $15,14,13,10,7$
in both cases. The 3 by 3 minors modulo the bare line span all ten
cubics. At the ten reduced first-rank defects the checks of the
same [polynomial criterion](2026-12-13-z5-extra.md#a-general-polynomial-criterion)
give the following numbers. The prime column certifies
irreducibility of the degree-ten polynomial by reduction. The
last two entries are nonzero residues modulo 1009.

| Graph | Prime | Real defects | Order three | Order eleven |
|---|---:|---:|---:|---:|
| 151 | 113 | 4 | 788 | 402 |
| 146 | 19 | 4 | 242 | 198 |

This establishes the full coefficient span using only the
computed square for proportional charges. Distinct charges
up to scale have distinct first-rank defects if both fail, and
the deficient row spaces cannot coincide since their joining
line would consist of defects. Further ordered slots are inserted
by conservation. No assertion about independence of the period
values themselves is required.

## Arbitrary mean

I also checked the ten cases listed in the weighted theorem.
Eliminate the bare line by cross multiplication against its
rational component. On each listed set of five edges evaluate
the fifteen quintics obtained by multiplying the five maximal
minors by each variable. Extend by the ten first-three-column
minors of order three times the square of the second variable.
The samples are $(1,t,s)$ with $t,s$ nonnegative integers and
$t+s\le5$, evaluated modulo 65537. They determine the quintics
by the triangular falling factorial basis. The ranks are
**11 and 21** on each graph. The four cofactor relations bound
the first rank from above since the five-row matrix itself has
full generic column rank. Evaluation at the ten reduced defects
gives the stated test for replacing the last column by the true
square. Each value is rescaled by a nonzero factor since the
first-row span has codimension one there.

For completeness the polynomial degree count survives all
singular specializations of the cofactor relations. If every
four-minor of the relation matrix has order at least $r$ at
an irreducible factor, each coefficient of a first-row maximal
minor has order at least $r$ by multilinearity. Every complementary
determinant contains eleven of their coordinate multiples, so
dividing by a minor attaining $r$ leaves order at least $10r$.
Thus the complementary determinant ratio is a polynomial,
including after homogenizing the four varying responses.
Each such response occurs fourteen times after cancellation
of the relation minor, giving degree at most 56. Scaling the
dipole coordinate by $1-m$ contributes $35$ powers through
the quintic columns. Exactly five are spent by the dipole
multipliers or the complementary relation positions together.
The remaining factor $(1-m)^{30}$ lowers the bound to 26.
This count requires the nonzero normalization moments and the
exclusions at zero and one in the weighted theorem.

Use the common parent of the first and square folders. Scalar and
plane inputs may be uncompressed or gzip packed. The second command
rechecks the raw scalar and plane hashes, tensor and algebra against
the completed independent chart and Euler checkpoints. It reuses
the saved integrations. The first recomputes them.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-z5-extension.py "$archive" | cmp - 2026-12-13-z5-extension.json
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-z5-extension.py "$archive" --reuse | cmp - 2026-12-13-z5-extension.json
~~~
