# Generator bounds and the current actions

## First family

Use the [reflected order and seven-dimensional skew matrix](../spin-ten/first.md).
With $h$ vector slots the effective gauge degree after the spinors
is $27-h$. Write $f=m-l$ and let $s,r$ count two- and four-form
currents. In the notation of the reflected calculation, $p=0,1$
is the even lowering chain degree and $j$ the last odd cochain degree.
The available excess and omission count before subtracting the mark
costs become
$$
   e_0=10+f-h-2s-4r-j+p,\qquad
   e_0+f-j-7=3+2f-h-2s-4r-2j+p .
$$
The second bound is at most fourteen, giving $f=-1,1,3,5$,
$j\le7$, $s\le7$, $r\le3$. Each mark has positive cost, the
excess of a mark is at most twice its cost, and the last column
weight is $5-f-p-M+i_1$ for $M$ marks containing $i_1$ first
endpoints. If ten omissions remain this weight is below five.
In fact the only possible $f$ are three and five and
$i_1-M\le M\le3+2f+p-10$. Thus the first pair contributes a
selected position in the shuffle, so bounding the first length
by $12+h$ suffices. The [calculation](first.py) retains both
signs of the two-column lowering test in the corresponding chain
degrees.

On the artificial edge $m<0$ the excess plus $2s+4r$ is
$11+m-h+i$ with $i=0,1$. In chain degree one retain
$2m+1+t\le0$ as in the [earlier edge test](../spin-ten/first.md#the-end-tests).
On the odd chain edge the parameter $m'=f+i$ satisfies
$$
                  t=15-2m',\qquad 10+m'-h\ge7+t ,
$$
so $4\le m'\le7$. On the odd cochain edge
$t=17-2f+2j$ and the available excess is at most $9+f-j$.
The condition $9+f-j\ge7+t$ forces $f=5,j=h=s=r=0$,
$t=7$. Equality uses five identical-colour singletons and
seven triples. These give width at most eight before the
remaining commuting strip, insufficient for twelve.

In the free grades $m>8$, if $x,b,c$ count singleton, triple and
quintuple paths respectively, then
$$
 27-h=x+3b+5c+2s+4r,\qquad
     x\le5,\quad 3m-10+2c\le27 .
$$
This gives $9\le m\le12$ and $c\le5$.
The same open-type calculation includes the
[negative edge of the second family](second.md).
Every current of degree $p$ lies in a column of height $p$ times
a free horizontal strip, or a potential column of height $p-1$
times a nonempty strip. In the first use of the row bound each
vector contributes a four-form column and a strip at exponent
$12+h$.

## Passive vector arguments

Write $\mathfrak n$ for the strict fields of order at least two.
The strict excess is the sum of their orders minus the number of
strict arguments. For the linear algebra of traceless matrices
use invariant cochains. Its positive exterior generators relevant
through six have degrees three and five. Removing one such factor
leaves strict degree $j=h-3$ or $j=h-5$, as well as the original
case $j=h$. In the following $j$ denotes this strict degree only.

Use the [passive support](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation)
in strict degrees up to five. For a signed vector weight $\lambda$
the required total coefficient has weight
$(12-\lambda_5,\ldots,12-\lambda_1)$. Remove the current potential
columns and momentum strips to get the possible open coefficients.
For a two-form strip of length $m$ before the potential box, remove
one box and then the horizontal strip, subtracting the single strip
of length $m+1$. This is the exact hook multiplicity by Pieri.
The subtraction is done before discarding multiplicities.

At $j=0$ and $s>0$ first keep the four-form jets passive by
filtration in their derivative degree. Volume-preserving
straightening at rank four reduces an invariant to the constant
two-form. Polynomiality then gives the test on every jet.
Its $s$th symmetric power has the paired partitions
$(s-i,s-i,i,i,0)$ for $0\le2i\le s$. Removing the four-form
factors from the complementary types has empty intersection with
the candidate list. For four-form jets alone use straightening
of the corresponding nonzero divergence-free vector. Its
constant power gives $(r,r,r,r,0)$. At $j=1,2$ with two-form
currents alone, an open coefficient of width below twelve is
excluded by the [point contraction](../marked-scaling.md#point-assertion).
The base weight is at least $120-10\cdot11>0$ since an exterior
column has at most one vertical index. All these tests are applied
to the actual open cohomology at fixed cycle count.

No term with a positive linear exterior generator remains.
At the two cases needing an active test with such a generator,
$(h,j)=(3,0),(5,2)$, the tests just given apply. For strict
degrees one through four the remaining terms are on the
quadratic row, including after the transport test on a two-form
current with one four-form factor held passive. At five the only
additional strict excesses are six and eight.

## Current action on the quadratic row

On the actual gauge cohomology at fixed generator weight and cycle
count, filter by the derivative degree of the open coefficient.
The currents still have their Lie derivatives. First polarize
the two-form factors. At each step keep the action on one
label by filtering the other momentum degrees. The
[successive labelled calculation](../../../odd/sextic/transport.py)
uses the products on the quadratic row. The signed target after
all $s$ labels is the complementary type of the open coefficient,
or of that coefficient with a passive four-form attached.
With $b$ labels remaining an intermediate weight must fit after
$b$ horizontal strips and $b$ extra boxes. The same bound applies
to both adjacent differentials. We merge intermediate weights
before testing ranks.

For the first step the [reconstruction](../twelve/build.py) checks
the quadratic products over the rationals and their reduction
modulo $1009$. Subsequent actions use the same Pieri bases and
the [checked hook computation](../four-spin/labelled/).
At the last vector degree use the span of the product columns
modulo incoming boundaries. The steps are computations over the
prime field on a filtered complex, so exhausting the middle
dimension there suffices for the original characteristic-zero
complex. Averaging restores the unlabelled current symmetry.

At five apply the [six-vector projection](README.md#the-sixth-equation).
For one through three two-form factors all middle ranks are exhausted
at the first label. With four factors the possible open weights are
$$
                   (3,3,3,3,2),\quad(3,3,3,3,3),\quad(4,4,2,2,2).
$$
Every contributing label has momentum strip length at least two on
the middle terms, by the hook test on that label. In the special
outgoing quotient at excess six, suppress an action from strip
length two to length one, which would give a constant two-form.
At lengths $2,3,4$ the residual multiplicities are respectively
$7,5,2$. At all larger lengths they vanish. The second label
kills the three residual spaces. In particular the test does not
require an outgoing constant factor.

## The higher rows at five

Use the [marked product calculation](../spin-ten/upper/#six-vectors)
with a source of width four included. At excess $e=6,8$ only four
two-form currents occur. At fixed degree of the other three,
the Lie action on the distinguished label pairs with multiplication
of the degree-five class by a quadratic. Mark a field of order
$e-3$ in the degree-five source, with four quadratics on the
remaining slots. The marked insertion detects the source since
the preceding degree has only the quadratic row. At excess six
lift the actual one-cubic cycles, checking the full exterior
power in degree six. At excess eight keep the marked upper
bound. In both cases reduce the product on the five unmarked
quadratics modulo the incoming marked image. Omit a test if its
incoming rank is uncertified, as in the cited calculation.
The single such omission is $(9,1,-1,-1,-1)$ at excess six.
The remaining first-label tests are

| Source excess | Source weights | Retained output weights | Intermediate weights | Middle | Outgoing |
|---:|---:|---:|---:|---:|---:|
| 6 | 12 | 85 | 533 | 2053 | 2053 |
| 8 | 1 | 7 | 30 | 30 | 30 |

The action is thus injective on the necessary spaces. Only the
first outgoing step in strict excess is used. The marked
rank certifications and the saturated incoming quotient used
for the modular lift are those of the
[earlier upper calculation](../spin-ten/upper/#six-vectors).
