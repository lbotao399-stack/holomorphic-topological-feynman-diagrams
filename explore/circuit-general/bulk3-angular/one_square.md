# Certifying all exceptional directions from one rational square

For each of the original graphs below and any prescribed nonzero
balanced charges on the sources in each position, the coefficient
rows on the original edges span all five channels at every length
at least two. The channels are
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$ in this order.
We work in characteristic zero with formal coefficient rows, without
assuming independence of the real periods. The assertion includes
repeated labels and algebraic directions. Length two is sharp at any
real first-rank defect.

For each of the three graphs we evaluate just **one** new quadratic
integral. Its charge is always the rational dipole $8\to11$, even
though the missing first ranks occur at nonrational directions.
The argument works with every rational assignment of the remaining
two quadratic rows. This is a rank certificate, leaving those two
rows unevaluated.

| First tensor | Positive entries out of 48 | First scalar terms | First plane rows | Square scalar terms | Square plane rows |
|---|---:|---:|---:|---:|---:|
| [144](current_144.json) | 21 | 776653 | 133162 | 100811 | 11342 |
| [95](current_95.json) | 23 | 603333 | 141683 | 103195 | 12955 |
| [76](current_76.json) | 28 | 906759 | 157828 | 153599 | 13104 |

Use the [two-star reduction](z5_first.md) at centers $0,5$ on
144 and 76 and at $0,4$ on 95. The incidence equations have rank
33. Edge 15 supplies the direct dipole relation
$8(F_{46}-F_{47})=3K$ on 144 and 95 and $8F_{47}=3K$ on 76.
Here $K$ is the corresponding bare row, and $F_{3e+j}$ denotes the
integrated response on edge $e$ for charge $e_j$, the injection at
$8+j$ with sink 11. Labels start at zero. The fourteen listed scalar
integrals therefore suffice per graph. All other first entries are
strictly negative by the [signed bounds](direct_307.md#exact-signs).

## Detecting an entire orbit

Take direction $(a,b,c,-a-b-c)$ and let $Z$ be the response on edge 15.
In the [square decomposition](z5_quadratic.md#completing-the-direct-square)
write $u=a$ and take $v=b+c$ on 144 and 95, $v=b$ on 76.
After subtraction of terms in the first span, its integrated square is
$$
   u^2 U+2uv V+v^2 W.                                           \tag{1}
$$
Here $U$ is the integral of $Z(e_0)^2$, $W$ the integral of
$Z(e_j)^2$ and $V$ the mixed product, using $j=2$ on 144 and 95
and $j=1$ on 76. In particular the term linear in the bare direction
and the term involving the last first response are already available.
The [finite evaluation theorem](README.md) gives five rational
coefficients for each of $U,V,W$. Use these expansions with the
direct-dipole terms completed by the beta identity. The
[resistance derivative](z5_quadratic.md#resistance-derivative-at-the-original-graph)
evaluates $U$ at level nine. The minimum surplus is two on the
109, 109 and 102 bridgeless proper subsets through the marked
chain respectively. This gives the same strict termwise convergence
before taking the two stars. The [receipt](one_square.json) contains
all coefficients of $U$.

Remove the bare line by row operations. The remaining linear
pencil has five independent rows of linear forms in the charges,
with four columns. Its three-row minors span all ten ternary cubics,
so its rank never falls below three in projective space. The five
quartic minors restrict at $b=0$ to a basis of all binary quartics.
Use the [exact lexicographic calculation](../../../notes/reviews/2026-12-13-z5-general.md#individual-checks)
in the chart $(a,b,c)=(x,1,y)$. The ideal of maximal minors has
basis $y-h(x),f(x)$ with $f$ squarefree and irreducible of degree
ten. Thus the total first rank including $K$ is five except at
these ten points of rank four.

Work next over the field $\mathbb Q[x]/(f)$ with $y=h(x)$.
Use $K$ and the first rows on $0,1,3$. Their alternating four-row
minors give a nonzero vector $L$ of five entries annihilating
all first rows. In the power basis $1,x,\ldots,x^9$, form the rational
matrix whose rows are the coefficient vectors of the ten elements
$$
          2uv L_k,\ v^2 L_k,\qquad 0\le k<5.
$$
The [calculation](one_square.py) gives rank seven on each graph.
Adding one row, the vector of coefficients of $u^2 L\cdot U$,
raises that rank to eight. Therefore the last two terms of (1)
cannot cancel the first after applying $L$, for **any** rational
vectors $V,W$. The result is a nonzero field element. Every embedding
is injective, proving nonvanishing at all ten points. This argument
uses the rational coefficients before any scalar extension.

The same test on the
[four previously integrated squares](z5_quadratic.md) works with
**any one** of their three coefficients supplied. Here are the
ranks of the two unresolved contributions before and after adding
the indicated single evaluation.

| Irreducible orbit | Supply $U$ | Supply $V$ | Supply $W$ |
|---|---:|---:|---:|
| 90, 96 or 127, degree ten | 7 to 8 | 8 to 9 | 7 to 8 |
| 82, degree nine | 6 to 7 | 7 to 8 | 6 to 7 |

At 82 remove the linear factor at $(0,1,-1)$ for this test. The
[separate edge 1 square](../../../notes/reviews/2026-12-13-z5-square.md)
works at that rational point.

For distinct projective defective charges the four-dimensional
first spans are distinct. Equality would make every point on their
joining line defective, by linearity, contradicting finiteness.
Consequently either two first spans already suffice or a square at
a single repeated projective point suffices. In each unused position
a constant linear combination of the edge currents is one, by
incidence at a nonzero injection. This proves the ordered assertion
without restricting how the directions vary.

## Arithmetic checks

| Graph | Real defects | Prime for a 10-cycle | Prime for a 9-cycle | Prime yielding a transposition by an odd power |
|---|---:|---:|---:|---:|
| 144 | 4 | 13 | 107 | 17 |
| 95 | 2 | 53 | 29 | 13 |
| 76 | 6 | 31 | 19 | 29 |

The real counts use Sturm remainders. The three unramified prime
patterns prove transitivity, double transitivity, then the full
symmetric group by conjugating the transposition. Including the
earlier four graphs, the seven discriminants have independent
quadratic characters at the seven primes in the receipt. By the
[product argument](../../../notes/reviews/2026-12-13-cubic-fields.md#a-product-criterion)
the joint group of all seven orbits is $S_{10}^{6}\times S_9$.

## Exact replay

The scalar worker prepares all three inputs to (1). Only slot
00 goes through the angular integral. Use a fresh archive path.

~~~sh
for i in 144 95 76
do
    python3 -B z5_first.py "$i" --archive "$archive/$i" | cmp - "current_$i.json"
    python3 -B z5_squares.py "$i" --archive "$archive" --worker scalar
    python3 -B z5_squares.py "$i" --archive "$archive" --worker 00
done
python3 -B one_square.py "$archive" | cmp - one_square.json
~~~
