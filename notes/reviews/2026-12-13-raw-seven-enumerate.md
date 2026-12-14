# Seven original labels, supplied bare values and simultaneous failure fields

This is an independent classification for the 533 nonzero
[twistor first tensors](../../explore/circuit-general/twistor-completion/first/raw_seven.md).
Each selection uses the **same** original edge indices on every
graph. A selection succeeds over a field if it recovers all formal
channels at every nonzero charge over that field. Supplying the bare
value means appending the graph's bare channel row. No independence
of numerical periods is assumed.

| Bare value | Labels | All real directions | All complex directions |
|---|---:|---:|---:|
| Supplied | 5 | 0 | 0 |
| Supplied | 6 | 3 | 3 |
| Supplied | 7 | 277 | 271 |
| Omitted | 6 | 0 | 0 |
| Omitted | 7 | 237 | 228 |

The [receipt](2026-12-13-raw-seven-enumerate.json) lists the sets.
The zero with six unaided labels is the
[earlier lower bound](2026-12-13-raw-seven.md). With a bare value,
the three six-sets are
$$
 \{2,3,6,7,9,10\},\quad \{2,6,7,8,9,10\},\quad \{3,4,6,7,9,10\}.
$$
At five labels with bare value, exactly **62** selections avoid
all failures through field degree five. On each of them every
exceptional direction generates a field of degree six and there
is a real exceptional direction. The largest achievable first
failure degree is therefore six. This gives the uniform
five-label result over number fields of any given degree not
divisible by six. For multiples of six each of the 62 selections
fails on some field, by extending a ratio field with an Eisenstein
equation. Every other five-set fails over a field of degree
one, two or three and hence also on a field of any such multiple.

## Enumeration by complementary components

Use $d=0,1,2,3$ for the four levels with $d+1$ formal columns.
Write $F$ for a graph's full matrix of ternary linear forms and
$J$ for the $d$ columns modulo the bare row $K$. The verifier
checks conservation in all three charge coordinates on the original
rational entries, then works up to independent nonzero row scalings.
The quotient entries are $K_d F_i-K_i F_d$ for column $i<d$,
using $K_d\ne0$. Full rank of $J$ is necessary for full rank
of $F$ and is sufficient when the bare row is supplied.

For a selection $S$, count $c$ components after deleting its
edges, and let $b$ be the rank of the $c$ sums of the source
triples on these components. The dimensions bounding the
respective row ranks of $J,F$ as linear forms are
$$
              r=|S|+1-c,\qquad h=r+b .
$$
Indeed an assignment on $S$ extends to a divergence-free flow
exactly when each complementary component has zero net flux.
The component incidence on $S$ is connected and has rank $c-1$.
Allowing the prescribed charges adds the $b$ dimensions of their
possible net fluxes. A nonzero component flux for a particular
charge gives a nonzero multiple of $K$ among combinations of the
full rows by conservation.

The real test for $J$ requires $r\ge 3,4,4$ on the three positive
levels by [the linear and odd determinant arguments](2026-12-13-raw-seven.md).
If this fails, the same arguments give a bad direction of degree
at most three. Specifically on level two take a real eigenvalue
of a rational three-by-three matrix when both column maps are
invertible. A singular map already has a rational kernel. At level
three restrict the cubic determinant to a rational line. At level
zero only the full test is needed and it requires $h\ge3$.
The full test also needs $h\ge4$ on level one. Among seven-sets
these extra restrictions give the very same list as the $r$
test alone, verified by exact comparison.

There are $0,65,1700,7169$ survivors of the quotient dimension
tests at four, five, six and seven labels respectively. Thus
every four-set has a failure in field degree at most three
even with the bare value supplied.

## Binary and finite-field tests

The [enumerator](2026-12-13-raw-seven-enumerate.py) uses an
[integer rank kernel](2026-12-13-raw-seven-enumerate.cpp).
For $m$ columns it evaluates the maximal minors on the triangular
grid $(1,a,b)$ with $a,b\ge0$ integers and $a+b\le m$ modulo
$2^{31}-1$. The grid is unisolvent by the triangular falling
factorial basis. A full span of $\binom{m+2}2$ values therefore
proves full span over the rationals and excludes every complex
exception. The recursive determinant may differ by a common sign
in each size, immaterial for the rank. All elimination products
and differences fit signed 64-bit integers since $2(2^{31}-1)^2<2^{63}$.
The component source tests use triple products with entries of
absolute value at most $12\,000$.

For $m+1$ independent rows the other test uses the
[binary minor determinant](2026-12-13-raw-seven.md#a-line-determinant).
For the arithmetic comparisons use lines with coordinates
$(x+17z,tx+31z,z)$. The earlier proof applies unchanged after the
fixed triangular substitution. Each retained polynomial is
square-free of degree $\binom{m+1}2$, so the centre and the missing
line carry no defect. At a zero there is exactly one exceptional
point. Its coordinates are defined over the root field by uniqueness,
and the line parameter is a rational function of that point.
Thus the two fields coincide. A drop by two would annihilate
all first derivatives of the minors, contradicting simplicity.

This method also gives the elementary degree bound for the bilinear
tests in the [arithmetic theorem](../../explore/circuit-general/twistor-completion/first/edge_fields.md).
Allow $m+1$ rows including dependent or zero rows. If the line
determinant vanishes identically, restrict to one rational line.
The common divisor of the minors has degree at most $m$ unless
they all vanish, in which case any rational point there works.
Otherwise take a root of degree $k$ and multiplicity $v$, using
the missing line as well by homogenization to degree
$\binom{m+1}2$. If the minors on this line have a common divisor
of degree $l$, the coefficient matrix has corank at least $l$
by divisibility. The determinant vanishes to order at least
that corank by multilinearity. Thus $l\le v$ and a bad point
has degree at most $kl\le kv\le\binom{m+1}2$. If all minors
on that line vanish use a point over the root field.

## Real and rational outcomes

* At seven labels, the level-three quotient tests with $r=4$
  eliminate 6892 selections. The 267 groups with a real witness
  consist of 92, 142 and 33 groups with two, four and six real
  zeros respectively. The grouping is verified by a single
  rational rank test on the union of all rows in a group.
  At six labels the earlier quotient tests already eliminate 1695.
* With a bare value the remaining sets of these two sizes, and
  all 65 five-sets, undergo the full quotient test. Apart from full
  modular spans the only cases are three rank-deficient linear
  maps at graph 145 on five-sets and irreducible sextics. On the
  65 five-sets the 2638 sextic tests have respectively 93, 1027,
  1092 and 426 cases with zero, two, four and six real directions.
  Exactly three of the five surviving six-sets have no exceptions.
  Of the 277 seven-sets, four give a sextic on graph 490 and two
  give a sextic on graph 520. All six sextics have zero real roots.
* Without a bare value, test all 277 surviving seven-sets on $F$,
  dropping a selection upon its first real failure. Besides full
  modular spans there are 43 full binary tests. Of these, 21, 14
  and 5 have two, four and six real roots respectively and the
  other three have none. Six more tests have $d=3,r=4,b=3$.
  The bare row is then available from the full rows for every
  nonzero charge, so each is decided by the quotient sextic.
  Consequently the nine real-only seven-sets comprise the same
  six sextic cases and three sets carrying one decic on graph 445.
  The 228 complex selections agree exactly with the independent
  topological filter $h\ge d+3$, $r\ge d+2$ on positive levels,
  $h\ge3$ on level zero.
* For the five-label choice $A=\{0,1,6,8,9\}$ without a bare value,
  the binary method finds 37 sextics, 27 quartic and sextic pairs,
  and 34 decics, with 430 real exceptions in all. For the first
  and second six-sets displayed above, denoted by $B,C$, it finds
  18 and 52 decics with 54 and 182 real exceptions respectively.
  All other cases have full modular spans. The component ranks
  verify that every five-set has $r\le4$ on some level-three graph
  and that $B,C$ alone pass the six-label bounds to avoid failures
  through degree six. This independently recovers the optimal
  failure degrees $4,10,\infty$ with five, six, seven labels.


## Simultaneous arithmetic

Keep $A,B,C$ as above. Add two collections of tests.

* $D$ comprises the irreducible quotient sextics on the 65 five-sets,
  the five six-sets remaining after the earlier eliminations and the
  277 seven-sets passing the quotient test over the reals.
* $E$ comprises the complete exceptions on the 237 real-successful
  seven-sets without a bare value.

Take each irreducible orbit only once. The
[field check](2026-12-13-raw-fields.py) gives the following exact
incidences. A row lists all collections in which an orbit occurs.

| Collections | Degree 4 | Degree 6 | Degree 10 |
|---|---:|---:|---:|
| A | 27 | 37 | 16 |
| A, B, C | 0 | 0 | 4 |
| A, C | 0 | 0 | 14 |
| A, D | 0 | 27 | 0 |
| B, C | 0 | 0 | 14 |
| C | 0 | 0 | 20 |
| D | 0 | 293 | 0 |
| D, E | 0 | 2 | 0 |
| E | 0 | 0 | 1 |
| **Distinct** | **27** | **359** | **69** |

In particular all 18 exceptional orbits for $B$ also occur for $C$,
with the same charge ratios. Thus wherever $C$ succeeds, $B$
succeeds as well. There is a number field of degree ten on which
$B$ succeeds but $C$ fails. Take a root field from the $C$-only
row and use independence below.

Here is how the comparison distinguishes identical orbits from
field coincidences. Use the common lines above and group
primitive irreducible factors with positive leading coefficient.
Each repeated factor occurs on just one graph. When the matrix
type is the same, the verifier checks by rational rank that
the union of all chosen rows has the original dimension $m+1$.
The row spaces, hence all directions represented by that factor,
are identical. For mixed types the union after passage to $J$
has rank four. A quotient defect forces a full defect with the
same charge, so uniqueness over each line parameter identifies
the two orbits there too.

The **455 splitting fields are jointly linearly disjoint**, with
symmetric group in each degree. For each degree $n$ the replay
computes the cycle lengths modulo primes, by taking degrees of
$\gcd(f,X^{p^j}-X)$ and subtracting contributions of all smaller
divisors of $j$. It rejects bad reduction and degree loss. For
each factor there is an $n$-cycle, an $(n-1)$-cycle with one
fixed point, and an element with a single two-cycle and otherwise
odd cycle lengths. By the Frobenius criterion and the
[permutation argument](../../explore/circuit-general/twistor-completion/first/edge_fields.md#independence-within-each-selection)
these suffice for the full symmetric group.

For independence there is a separate modular check. Use one
column for each discriminant and one row for each selected odd
prime avoiding all the discriminants. Record zero for a square
residue and one for a nonsquare. The indicated 455 primes give
rank 455 over the field of two elements by binary elimination.
Thus no product over a nonempty subset of discriminants is a
rational square. In adjoining one splitting field to the preceding
product, any nontrivial intersection would retain its sign
character. Indeed a proper normal subgroup of each of these
symmetric groups is contained in the alternating group, including
the four-letter case. Every quadratic character of the old product
is a product of sign characters. This would contradict the
discriminant test. Induction proves independence. In particular
distinct rows of the orbit calculation cannot hide an isomorphism
of nontrivial root fields, since their normal closures are disjoint.

More generally the common degree needed for failures in any
specified list of distinct orbits is divisible by the product of
their degrees, even allowing a different charge direction for
each orbit. Equality is attained by adjoining one root per orbit,
since the orbit of the tuple has that product size.

Run from this directory on the completed first-current files.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-raw-seven-enumerate.py | cmp - 2026-12-13-raw-seven-enumerate.json
~~~
