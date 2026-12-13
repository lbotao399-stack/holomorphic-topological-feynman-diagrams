# Two-star checks on the original V8_2 placements

The [signed replay](2026-12-13-double-star.py) and
[receipt](2026-12-13-double-star.json) compare the
[four-anchor calculation](../../explore/circuit-general/bulk3-angular/wagner/README.md)
to the [independent method](2026-12-13-wagner-bare.md).
The rows refer to original indices in the
[five-loop list](../../explore/circuit-general/fiveloop/enum_d3.json).
Sources are the three ordered unit vectors at vertices 8, 9 and 10,
and their negative sum at 11. For arbitrary balanced sources
multiply every bare value by the fifth power of the determinant
of the first three sources.

## Signed value at 253

$$
 -\frac{350862936678547}{2607301509120000}
 +\frac{31721702887811}{27159390720000}\zeta(3)
 +\frac{39487130237}{37721376000}\zeta(5)
 +\frac{271}{1212750}\zeta(3)^2
 -\frac{4933}{2112}\zeta(7).
$$

This is negative. The floor of $2^{180}$ times the absolute value is
$11090161898353137541098948300175897728029306$. The absolute values
at 253 and 261 differ by strictly more than
$9236850071189207961280469848782998955062419/2^{180}$.

The chains now run through $0,8,3$ and $1,9,2$ and $3,10,11,7$.
The same two centers again produce two copies of the pair $6,7$.
The signed density tests and 1,000 inverse-chart determinants
agree with the 11,332 scalar terms of denominator 43,200. Use
placement one, with anchors $1,2,3$, spectator 0 and pair $6,7$.

Of the 775,882 checked terminal terms, 432,840 have zero bridge,
6,864 have common vacancies and 336,178 are the other endpoint
graphs. The minimum scalar and triple margins are both one.
The independent expansion recovers 333,252 nonzero endpoint
inputs. Direct one-triangle integrations handle 185 representatives
of the 395 distinct two-point inputs. The product and endpoint planes
have 4,359 and 21,429 rows, with 323 contacts in the latter.
The Laurent orders are $-3$ through zero and $-5$ through zero.
The respective 144 and 340 nonzero weights recover all calibration
rows exactly and give the displayed coefficients with the
two-point sector added.

## Signed value at 261

$$
 -\frac{8261257078657}{39504568320000}
 +\frac{913114093337}{502951680000}\zeta(3)
 +\frac{201822767}{124185600}\zeta(5)
 +\frac{313}{2425500}\zeta(3)^2
 -\frac{102173}{28160}\zeta(7).
$$

Its sign is negative. The floor of its magnitude multiplied by
$2^{180}$ is $1853311827163929579818478451392898772966886$.
The interval uses exact rational bounds on the three zeta values
and the square of the first.

The series chains run through $0,8,9,3$ and $1,10,2$ and
$3,11,7$. The private triangles from centers 4 and 5 both use
the pair $6,7$. Its parallel share, one triangle of resistance
fractions and two intervals require $2\cdot10\cdot5^2=500$
signed original determinants per inverse chart. Both charts agree
with the 3,446-term scalar of denominator 14,400. This is in
addition to both direct density checks. The finite anchors are
$0,6,7$, the paired points are $1,2$ and the spectator is 3.

All 57,794 signed terminal rows satisfy the seven balance constraints,
21 pair bounds and 35 triple bounds. The least triple margin is one.
There are 39,607 zero-bridge terms, 398 common vacancies and 17,789
remaining pairs. The Gaussian contractions reproduce all 17,180
nonzero inputs to the endpoint identities. The common vacancies
involve 148 different two-point inputs and 76 representatives
after permuting anchors and exchanging the integrated points.
Each representative separately passes a one-triangle Euler integral.
The products of pairs agree exactly with the separate two-point
sector in the production calculation.

The product plane has 15,629 rows and the endpoint plane has 21,646
rows. The endpoint construction records three contact terms.
The two planes are integrated separately by the real Euler method,
retaining Laurent orders $-4$ through zero and $-5$ through zero,
respectively. The replay recombines the original calibration rows
using 246 and 340 nonzero coefficients, respectively. All negative
orders cancel. The finite terms plus the common vacancies give the
displayed result. The sparse reduction and differential construction
of the endpoint plane are shared with the producer. The two original
resistance comparisons and two product-plane assignments test exact
values at specified points.

## A source-preserving reflection

On both graphs 253 and 261 the vertex permutation $(1\,2)(4\,5)$
fixes the four sources and preserves all edge orientations. It induces
the following involution of zero-based edge slots.

$$
 (0\,1)(3\,5)(4\,6)(10\,12)(11\,13).
$$

The edge permutation has determinant $-1$ and the reduced vertex
permutation has determinant $+1$. By the exact sequence of cycle,
edge and reduced vertex spaces the determinant on cycles is $-1$.
For three directions the determinant on chord coordinates is
$(-1)^3$. Slot 15 stays fixed, so the sign in the fifteen resistance
coordinates is $-1$ as well. Thus the signed Jacobian agrees at
reflected arguments. The replay checks both densities and all 48
current coordinates at two non-symmetric resistance lists.

Write $I_4,I_6$ for the two incoming currents to the marked vertex
$v$, which is 9 at 253 and 10 at 261. With the outgoing-minus-incoming
source convention $I_4+I_6=-p_v$. Under the reflection
$I_4+p_v/2$ changes sign. Consequently, against the original signed
measure times **any reflection-invariant product** of currents, the
integral of any odd number of factors $I_4+p_v/2$ is zero. Directions
may be chosen separately. In particular with one insertion at either
slot the result is $-p_v/2$ times the integral of the invariant
product. All words on the fixed slots $2,7,8,9,14,15$ are invariant.
Convergence follows from bounded currents and absolute convergence
of the bare measure. The receipt includes the first moments at slots
4 and 6 in the original unit frame.

## Replay

From the repository root, first create the indicated production
checkpoints or use their completed directory.

~~~sh
(cd explore/circuit-general/bulk3-angular/wagner && python -B scalar.py /tmp/two-star 253 261 && python -B calculate.py /tmp/two-star/253.scalar.json --placement 1 && python -B calculate.py /tmp/two-star/261.scalar.json)
SV_WMAX=9 python -B notes/reviews/2026-12-13-double-star.py /tmp/two-star 253 261 | cmp - notes/reviews/2026-12-13-double-star.json
~~~

The script accepts a list of indices from the eight two-star
V8_2 candidates. Each requested index must have its own completed
checkpoint. It reports only the indices actually checked.
