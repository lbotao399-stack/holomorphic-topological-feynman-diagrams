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

## Signed value at 266

$$
 \frac{75000618294726053}{469314271641600000}
 -\frac{1131730642467209}{814781721600000}\zeta(3)
 -\frac{642800271137}{517321728000}\zeta(5)
 -\frac{1383727}{12573792000}\zeta(3)^2
 +\frac{253211447}{91238400}\zeta(7).
$$

This value is positive. Its magnitude times $2^{180}$ has floor
$12193279978559822608413319889677467507205882$.
Centers 3 and 5 and anchors $1,6,7$ give a scalar with 52,564
terms, tested on two direct densities and 1,000 determinants
in the inverse charts.

A fresh reduction reproduced the entire signed terminal stream
byte for byte. The numbers of residual terms in the four passes
are 48, 14, 4 and 0. The inverse pass searches for
[spectator identities](2026-12-13-wagner-cascade.md) containing
a specified term anywhere in the identity. For the four inputs
with spectator powers $7,7,1,1$ the review independently enumerates
all starts whose six direct powers either coincide or differ by
one transfer in any ordered pair of slots. These exhaust the
possibilities since each summand transfers at most one unit.
For each orientation of the fixed and infinite anchors, reconstruct
all shifted terms from the spectator derivative, retaining strict
starts and shifts only. All 16 resulting rows agree with the
inverse search and give the direct divergence at two test points.

All 1,857,127 terminal terms satisfy the completed cut tests.
Of these 1,323,644 have zero bridge and 533,483 have positive
bridge. The Gaussian expansion gives the same 401,505 collected
inputs. There are 20 contacts and no common vacancies. The
product and endpoint planes use 16,743 and 21,428 rows respectively.
The real Euler replay checks them separately with 248 and 340
nonzero weights, including all pole coefficients.

## Signed value at 273

$$
 -\frac{144242889016385417}{2815885629849600000}
 +\frac{45598867207567}{101847715200000}\zeta(3)
 +\frac{8656346216579}{21727512576000}\zeta(5)
 -\frac{15716089}{301771008000}\zeta(3)^2
 -\frac{30537901}{34214400}\zeta(7).
$$

This value is negative. The floor of its magnitude times $2^{180}$
is $18585425501713333506759941090585012595233483$.
With centers 3 and 5 and anchors $1,6,7$ the two direct density
points and 2,500 determinants over two inverse charts agree with
the 191,809 scalar terms.

The 5,295,031 terminal terms have least triple margin one. They
contain 3,814,757 zero-bridge terms and 2,395 common vacancies.
The latter require 230 distinct two-point inputs represented by
111 one-triangle Euler integrals. The other 1,477,879 terms yield
1,118,965 collected inputs to the endpoint reduction with 210
contacts. The product and endpoint planes have 17,966 and 22,202
rows. Their independent Euler reductions use 248 and 340 nonzero
calibration weights respectively. Summing both with the common
vacancies recovers each of the displayed coefficients.

## Signed values at 275, 276 and 277

The three integrals have only the following nonzero coefficients.
Each row denotes the sum of its entries times the indicated factors.

| Index | $1$ | $\zeta(3)$ | $\zeta(5)$ | Sign |
|---|---:|---:|---:|:---:|
| 275 | $-30838782097/8691005030400000$ | $-233508157/24690355200000$ | $217057/15088550400$ | $+$ |
| 276 | $9996692303/5587074662400000$ | $212368393/45265651200000$ | $-45041/6286896000$ | $-$ |
| 277 | $-45316601731/22348298649600000$ | $-2928576803/543187814400000$ | $619051/75442752000$ | $-$ |

For each graph two direct original density evaluations and 1,000
determinant evaluations over two inverse charts agree with the
scalar expansion. The following counts use the stated anchor
ordering. The zero-bridge and positive-bridge columns count signed
terms prior to collecting endpoint inputs.

| Index | Centers | Anchors | Scalar terms | Zero bridge | Positive bridge | Collected endpoints |
|---|:---:|:---:|---:|---:|---:|---:|
| 275 | $3,4$ | $2,6,7$ | 8,575 | 1,347,657 | 516,977 | 237,571 |
| 276 | $3,5$ | $1,6,7$ | 15,594 | 1,018,798 | 334,367 | 194,751 |
| 277 | $4,5$ | $0,6,7$ | 18,175 | 291,570 | 85,694 | 58,642 |

None of the three has a common vacancy or a contact term.
All terminal rows pass the pair and triple bounds. The Gaussian
expansion reproduces each endpoint input. The [additional cubic
integral](2026-12-13-wagner-cascade.md) extends the real Euler
calibration by one equation. The following counts give the number
of plane rows and nonzero calibration weights used to reconstruct
the full Laurent equations, including the pole cancellations.

| Index | Product rows | Product weights | Endpoint rows | Endpoint weights |
|---|---:|---:|---:|---:|
| 275 | 17,926 | 248 | 20,125 | 340 |
| 276 | 17,461 | 248 | 18,818 | 340 |
| 277 | 16,665 | 248 | 15,912 | 258 |

The two planes are integrated separately. Their contributions
at $\zeta(3)^2$ cancel exactly in each total. The eight absolute
values in this review are distinct. The closest pair is 261 and
277, separated by more than
$303420325443022444459237749604070566076086/2^{180}$.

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

## Signed value and reflection at 278

$$
 -\frac{3590007997}{17599285186560000}
 -\frac{1219709507}{1955476131840000}\zeta(3)
 +\frac{1249049}{1357969536000}\zeta(5).
$$

This value is negative with floor
$48017043258216890930363819132193426036198$ for its magnitude
times $2^{180}$. The 72,068 scalar terms use centers 3 and 4
and anchors $2,6,7$. The independent tests cover two original
densities, 2,500 determinants from the two inverse charts,
1,766,461 zero-bridge and 632,024 positive-bridge terminal
terms. The latter give 337,394 endpoint inputs after collection.
There are no common vacancies or contact terms. The product plane
has 17,850 rows and the endpoint plane has 19,337 rows. The real
Euler integrals use 248 and 340 nonzero weights respectively.

The vertex map $(0\,1)(3\,4)(9\,10)$ acts on the edge slots by
$(0\,3)(1\,4)(2\,5)(7\,8)(9\,11)(10\,12)$. It preserves edge
orientations. Its edge, reduced vertex and cycle determinants
are $+1,-1,-1$. The induced source swap exchanges the second
and third unit-frame coordinates. Therefore the chord determinant
has sign $(-1)^3(-1)^5=+1$. The resistance determinant is $+1$
since slot 15 is fixed. The signed density is unchanged, as is
checked directly along with every current coordinate at two
lists of resistances. The two incoming currents at vertex 8 are
exchanged with that coordinate swap and sum to $-p_8$. Thus each
of slots 1 and 4 has first-coordinate moment equal to minus half
the displayed integral, and the sum of its second- and
third-coordinate moments is zero. This argument also applies
after multiplication by any product invariant under the combined
edge and coordinate swap.

## Replay

From the repository root, first create the indicated production
checkpoints or use their completed directory.

~~~sh
(
  cd explore/circuit-general/bulk3-angular/wagner
  export SV_WMAX=9
  python -B scalar.py /tmp/two-star 253 261 266 273 275 276 277 278
  python -B calculate.py /tmp/two-star/253.scalar.json --placement 1
  python -B calculate.py /tmp/two-star/261.scalar.json
  python -B calculate.py /tmp/two-star/266.scalar.json --placement 1 --cascade --fast
  python -B calculate.py /tmp/two-star/273.scalar.json --placement 1 --cascade --fast
  python -B calculate.py /tmp/two-star/275.scalar.json --placement 1 --cascade --fast
  python -B calculate.py /tmp/two-star/276.scalar.json --placement 1 --cascade --fast
  python -B calculate.py /tmp/two-star/277.scalar.json --cascade
  python -B calculate.py /tmp/two-star/278.scalar.json --placement 1 --cascade --fast
)
SV_WMAX=9 python -B notes/reviews/2026-12-13-double-star.py /tmp/two-star 253 261 266 273 275 276 277 278 | cmp - notes/reviews/2026-12-13-double-star.json
~~~

The script accepts a list of indices from the eight two-star
V8_2 candidates. Each requested index must have its own completed
checkpoint. It reports only the indices actually checked.
