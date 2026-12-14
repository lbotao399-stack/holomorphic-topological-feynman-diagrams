# All 196 nonzero first-level historical tensors

The [tetrahedra](first.json), the [earlier controls](wheels.json)
and [69 new integrations](wheel_r14.json) contain all 196 nonzero
class R1 graphs in the [historical list](../kernels.json). There
are 121 tetrahedra, 72 four-spoke wheels and three five-spoke wheels.
The 69 new graphs contribute 3,312 original first-current entries.
The [independent dual calculation](../../../../notes/reviews/2026-12-13-twistor-r14.md)
checks all 1,346,553 nonzero prefix terms, with 153,507,042
term and cotree pairs. The resulting [arithmetic classification](level_one.json)
concerns the full class R1, including all previously checked cases.

## A simultaneous choice at every insertion order

Use the original zero-based edge numbers. All directions in the
three source coordinates are nonzero. When the direction varies
from slot to slot, keep it fixed across edge choices in each slot.

| Requirement on every one of the 196 graphs | Least number of labels | Number of minimal sets | Example |
|---|---:|---:|---|
| First order, rational directions | 3 | 18 | $0,3,6$ |
| First order over the algebraic closure | 4 | 451 | $0,1,3,6$ |
| Arbitrary positive length with pointwise constant padding | 9 | 271 | $0,1,3,4,6,12,13,14,15$ |

There are 1,663 nested choices as in the last column.
The table uses the two coefficients at $1,\zeta(3)$ separately.
Each set in the last row gives the full rational period span
$\mathbb Q+\mathbb Q\zeta(3)$ at every positive length on every
listed graph, allowing repetitions. This uses the
[transfer bound](../transfer.md) for the upper inclusion.
Minimality there concerns the indicated method of padding.

For each graph let $A,B$ be its two $16$ by $3$ first-current
matrices, so the row on edge $i$ in direction $w$ gives
$((Aw)_i,(Bw)_i)$. On each of the $196\binom{16}{3}=109760$
triples take the determinant of the three rows of $sA+tB$,
with the same denominator cleared on every row. The determinant
is nonzero for every rational $[s:t]$ precisely when the primitive
binary cubic is irreducible. Indeed a rational kernel direction
exists at any rational rank drop, and a missing channel functional
in a rational direction can also be taken rational. Fewer than
three rows cannot suffice, by taking a rational kernel for $A$.
Over the algebraic closure every cubic has a projective zero.
For four rows test the greatest common divisor of their cubic
minors, checking infinity separately. This gives exactly the
first two rows of the table.

For the last row use the [constant-combination criterion](uniform.md#proof-and-enumeration).
For bare coefficients $(a,b)$, vanishing against the bare channel
leaves the matrix $bA-aB$. It must have rank three on the selected
edges. For all other channel functionals the three independent
pointwise constant combinations suffice. Check these conditions
together on all eight- and nine-subsets. No eight-subset survives
through graph 319. A smaller successful set would extend to eight.
The [replay](level_one.py) gives the entire list of survivors
and successive elimination counts. At each higher slot a nonzero
direction pairs nontrivially with some available constant vector.
Using this combination inside the integral reduces the problem
to the first slot.

## All the exceptional fields simultaneously

The exact count of graph and triple pairs with irreducible
determinant is **86,654**. Normalize the coefficients by removing
content and making the constant term positive. There are **64,995**
distinct resulting cubics. Their joint splitting field has group
$$
                         S_3^{64995}.
$$
In particular the exceptional directions are **194,985 distinct
projective points**, of which **137,743** are real. This follows
from 36,374 positive discriminants and 28,621 negative ones.
No independence assumption about periods enters this statement.

Here is the arithmetic certificate. Each accepted cubic is
irreducible modulo some prime below 300 with leading term retained.
When that test fails use exact factorization. No irreducible
case here requires that fallback. All discriminants of the
distinct primitive cubics are nonzero and distinct. To check
independence of their square classes, form a binary product tree
of the absolute discriminants. Descend with the total product
reduced modulo the **square** of each node product. At a leaf
of value $d$ the residue divided by $d$ gives the product of the
other leaves modulo $d$. Remove its common prime factors from
$d$ by repeated greatest common divisors, including every power
of each shared prime. What remains is a nonsquare at **every**
leaf. Each discriminant thus has a prime of odd valuation absent
from every other one. The [product criterion](../../../../notes/reviews/2026-12-13-cubic-fields.md#a-product-criterion)
proves the group assertion without factoring the discriminants.

At a root the matrix has rank exactly two by simplicity. Its
kernel line is defined over the cubic root field. Conversely the
direction recovers the root by the proportionality of the two
nonzero channel vectors, since the two endpoint matrices are
invertible. Distinct cubics cannot share an exceptional direction
since their splitting fields intersect only in the rationals.
For equal primitive cubics the replay checks equality of the
three-row spaces by their normalized exterior cubes in dimension
six. Hence all three exceptional directions coincide. The
[independent calculation](../../../../notes/reviews/2026-12-13-level-one.md)
lifts these coincidences to integral identities of the original
currents, before any integration.

| Occurrences of a single primitive cubic | Number of classes |
|---:|---:|
| 1 | 55,770 |
| 3 | 8,572 |
| 4 | 14 |
| 8 | 639 |

Consequently **one direction can spoil at most eight of the
86,654 triples**, all on the same graph. This is attained, even
over the reals. A number field containing bad directions for $s$
distinct classes has degree divisible by $3^s$, by the product
of the stabilizer indices. Intersections and multiplicities here
refer only to triples which work over the rationals.

## Reading the first currents with the bare period supplied

With the bare period also known the [cycle test](cycle_ranks.py)
classifies all edge subsets over any characteristic-zero field.
Among [8,643 rank-three subspaces](cycle_ranks_1.json) just
sixteen fail, all at graphs 62, 74 and 145. The
[independent computation](../../../../notes/reviews/2026-12-13-cycle-r1.md)
gives a deletion criterion for the whole exceptional set.

~~~sh
python3 -B cycle_ranks.py 1 | cmp - cycle_ranks_1.json
~~~

## Replay

Use the [wheel dependencies](wheels.md#replay). The integration
command below includes only the 69 new graphs. For the full
classification the script reads the other 127 from existing data.
The last two commands check the integrals in the dual routing and
the cubic classification by four independent determinant evaluations.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1
archive=$(mktemp -d)
indices=$(python3 -c 'import json
print(*(r["index"] for r in json.load(open("wheel_r14.json"))))')
python3 -B wheel_run.py "$archive" $indices | cmp - wheel_r14.json
python3 -B level_one.py | cmp - level_one.json
cd ../../../../notes/reviews
python3 -B 2026-12-13-twistor-wheels.py "$archive" $indices | cmp - 2026-12-13-twistor-r14.jsonl
python3 -B 2026-12-13-level-one.py | cmp - 2026-12-13-level-one.json
~~~
