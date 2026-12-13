# Five-loop kernels on the complex plane

The [complete table](historical.csv) gives all **70** original fixed-source
bare kernels on $\mathbb C^2$. The [full records](historical.json) include
the oriented edges, seven balanced source vectors, rational coefficients,
and signed rational intervals. Read the coefficient columns in the order
$$
 1,\quad \zeta(3),\quad \zeta(5),\quad \zeta(3)^2,\quad \zeta(7).
$$
At these sources 22 values are positive and 44 are negative. The 66
nonzero absolute values are pairwise distinct. The zeros are graphs
11, 23, 29 and 50. The [density test](../fiveloop/source_rank/README.md)
shows that 29 alone among these four has nonzero density.

## Every graph through five loops

The [full classification](earlier.md) and [weight-seven proof](higher.md)
extend the upper bound to **all 88 positive-loop classes through five
loops**, at all balanced rational sources and with every finite word of
original currents. The five historical zigzag values below attain this
span jointly. The [independent enumeration and lower bounds](../../../notes/reviews/2026-12-13-five-loop-bound.md)
also show that each of V7_0, V7_2 and V7_3 separately attains the
five-generator scalar span at every integer level $q\ge3$.

On graph 29 the [first and second moments](graph29.md) detect all three
wheel channels even though the bare integral vanishes. The coefficient
rank is three for every ordered list of at least two nonzero rational
directions when the edge choices vary.

## The final eight integrations

The [zigzag records](z5.json) and the individual seven-vertex records
include the full sums before the ordinary simple poles are evaluated.
The counts are for nonzero terms after collection at each stage.

| Graph | Core | Scalar terms at level 7 | Plane terms | Simple poles | Sign |
|---:|---|---:|---:|---:|---:|
| 49 | Z5 | 175,671 | 8,756 | 93 | − |
| 51 | Z5 | 169,101 | 8,919 | 93 | − |
| 53 | Z5 | 158,235 | 8,512 | 93 | − |
| 54 | Z5 | 192,656 | 7,521 | 93 | + |
| 58 | Z5 | 152,159 | 8,794 | 93 | − |
| [66](case_66.json) | V7_0 | 921,867 | 22,514 | 218 | − |
| [67](case_67.json) | V7_3 | 1,148,861 | 18,968 | 148 | − |
| [68](case_68.json) | V7_2 | 779,612 | 14,145 | 158 | + |
| Total | | 3,698,162 | 98,129 | 989 | |

For example graph 67 has the value
$$
 -\frac{36145626661001}{3919104000}
 +\frac{3631377470821}{40824000}\zeta(3)
 +\frac{13487973991}{181440}\zeta(5)
 -\frac{532181}{126000}\zeta(3)^2
 -\frac{2495993689}{14400}\zeta(7).
$$
Its logarithmic tangential primitive contributes to the final integral.
Omitting a diagonal term before the complete residue calculation can
therefore change a physical answer.

1. Reconstruct the [five zigzag numerators](original_z5.py) by integrating
   the bivalent resistance fractions with their original injections.
   The [certificates](original_z5.json) include two exact fibre checks,
   a determinant identity on a line, modular height bounds and every
   proper cyclic cut. The [other three numerators](original_v7.md)
   have no series fractions. All eight inputs retain the full source
   dependence at the specified historical point.
2. Fix unit-separated hubs. [Integrate a path with two internal vertices](spectrum.md)
   and multiply its result by either [one or two independent triangles](multiply.py)
   or [a second such path](paired.py). Accumulate over **all** scalar
   terms before the last integration. A separate [Poisson proof](identities.md)
   checks the normalizations at every admissible path power through level seven.
3. [Reduce all poles](integration.md). The [diagonal proof](diagonal.md)
   explains why the residues vanish or have a tangential primitive.
   The [boundary calculation](boundary_words.md) keeps the finite parts
   of all three circles. None of the eight values has an unresolved residue.
4. The [zigzag review](../../../notes/reviews/2026-12-13-zigzag.md) changes
   charts by inversion and reflection, and includes graph 67 under
   inversion. The [seven-vertex review](../../../notes/reviews/2026-12-13-v7.md)
   uses reflected coordinates and separate Laurent divisions. The chart
   changes can alter the split into boundaries and ordinary terms.
5. A [second exact terminal integration](ladder_regulator.md) uses two
   Euler equations with a common regulator. All 40 coefficients agree.
   Its 1,512 calibration equations have rank 125. No historical answer
   is used to determine the moment functionals.

## Sharpness of the zigzag span

Let $U$ be the sum, over spanning trees, of the products of the
resistances outside each tree. At integer level $q$ the scalar periods
are the integrals of $\prod_e t_e^{\alpha_e-1}/U^q$ over positive
resistances, with any one resistance fixed to one. Require positive
integer powers of sum $5q$ and strict convergence on all proper faces.

**Theorem.** At each $q\ge3$ the rational span of zigzag scalar
periods equals the span of the five numbers above. At level two the
only value is $441\zeta(7)/8$. At every prescribed finite word length
and every fixed list of holomorphic indices the five historical zigzags,
with edge choices varying, also attain the full span.

**Proof.** The [spectral weight bound](spectrum.md) gives at most
four for the path and two for the triangle. The plane reduction on
these two factors requires at most one further letter. The
[endpoint check](../../../notes/reviews/2026-12-13-zigzag-v7.json)
gives exactly the stated list of possible channels through weight seven.
The first five [level-three periods](z5_controls.json) have rational
coefficient determinant $18865/128$. Multiplication by $U/U$ expresses
each level as a sum at the next. Each new integrand is positive and
bounded by the old one. This proves both inclusions. At level two all
ten powers must be one.

For currents, use the [spanning-tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals).
The full Jacobian is a sum over affinely independent tree sets.
Each finite current word adds tree factors, with strict convergence
preserved term by term. Original series fractions have positive integer
powers, so integrating them gives rational beta factors. This proves the
upper bound for all rational sources, including injections at the
subdivision. For the lower bound the five actual bare rows in increasing
graph order have determinant
$$
 \frac{13432031266996872339440721069949196539019}
      {29958097506140160000000000}.
$$
For each required index choose a vertex with nonzero source in that
coordinate. Such a vertex exists on every one of the five graphs since
the original source matrices have rank two. Sum the currents incident at
that vertex with outgoing and incoming signs. The result is its source
at **every** resistance. Multiply these equalities in the prescribed
order and divide by the nonzero product of source entries. Integrating
gives the bare value as a rational linear combination of all the
resulting words, including repeated edges. The determinant now gives
the lower inclusion at that order. This argument uses no independence
assumption on real zeta values. It makes no sharpness assertion about
a single prescribed sequence of edges. $\square$

## Coverage and exact comparisons

[historical.py](historical.py) regenerates every graph and every source
from the original census seed. The two original logs have 71 rows, of
which 68 have a value. Ten repeated indices agree, leaving 58 values.
Graph 50 has an exact null variation of the resistances.
The [three bipartite graphs](../three-stars/README.md) and the eight
above give $58+1+3+8=70$.

For an integer $s>1$ use Euler's transformation in the form
$$
 (1-2^{1-s})\zeta(s)
 =\sum_{m\ge0}2^{-m-1}\sum_{j=0}^{m}
 \frac{(-1)^j\binom mj}{(j+1)^s}.
$$
The inner sum is the integral of $(1-x)^m$ against
$(-\log x)^{s-1}dx/(s-1)!$ on the unit interval. Summing the geometric
series gives $1/(1+x)$ under this integral, and the measure has mass one.
The tail from $m=160$ is between zero and $2^{-160}$. Square the positive
interval for $\zeta(3)$ and propagate all five coefficients with their
signs. Round outwards to denominator $2^{96}$. The two integers in each
row bound the signed integral after multiplication by that denominator.
The code verifies strict separation of all nonzero magnitudes.

## Reproduction

Use Python with python-flint, NetworkX, NumPy, SymPy, mpmath and the
C++ compiler used by the [reciprocal sampler](../twistor-completion/README.md).
Run in this directory. The first two commands generate the large temporary
scalar archives. The checks of the histories and the signs only need the
committed files.

~~~sh
python -B original_z5.py --output /tmp
python -B original_v7.py --output /tmp
python -B z5.py --archives /tmp | diff - z5.json
python -B z5.py --controls | diff - z5_controls.json
for i in 66 67 68
do
  python -B v7.py "$i" --archives /tmp | diff - "case_$i.json"
  python -B v7.py "$i" --controls | diff - "control$i.json"
done
python -B identities.py
python -B check_diagonal.py | diff - diagonal.json
SV_WMAX=9 python -B check_boundary_words.py --extended | diff - boundary_words_extended.json
python -B historical.py | diff - historical.json
python -B historical.py --csv | diff - historical.csv
~~~
