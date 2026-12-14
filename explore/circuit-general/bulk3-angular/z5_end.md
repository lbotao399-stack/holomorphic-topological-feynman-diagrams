# Three direct squares at the first two source sites

[Two-star transfer](z5_end.py) · [Defect calculation](z5_end_square.py) ·
[Integrals and field certificates](z5_end_square.json) ·
[Simultaneous measurements](inert.md)

For each of the three graphs below, every ordered list of at
least two nonzero balanced charges at sites $8,9,10,11$ realizes
all five formal coefficients
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$ on the original edges.
Repetitions are allowed. A single charge gives rank five except
on one orbit of ten projective points of rank four. Work over any
characteristic-zero field. There are real exceptions on every
graph, so length two is necessary over the reals.

| Graph | Centres | Positive first entries out of 48 | Real exceptions | First scalar terms | First plane rows | Square scalar terms | Square plane rows |
|---|---|---:|---:|---:|---:|---:|---:|
| [156](current_156.json) | 0,4 | 32 | 4 | 900701 | 173332 | 147081 | 14524 |
| [157](current_157.json) | 0,5 | 32 | 4 | 1690524 | 144876 | 230405 | 12732 |
| [149](current_149.json) | 0,4 | 30 | 2 | 2138396 | 178999 | 359946 | 15042 |

The other first entries are strictly negative. Use the
[two-star reduction](z5_first.md), with the
[blocked form](z5_111.md#first-tensor) on 149.
Let $K[W]$ denote integration of the current product $W$,
$K=K[1]$, and $e_i$ the charge injecting one unit at $8+i$
with withdrawal at 11. On these graphs **the direct edge 15
runs from 8 to 9**. Denote its current by $Z$. The incidence
equations have rank 33, and the [direct dipole](chain_omissions.md)
gives $8(K[Z(e_0)]-K[Z(e_1)])=3K$.
Thus each first tensor needs just fourteen integrations,
omitting slot 45 among the free entries.

## One coefficient on the defect orbit

For $S=(a,b,c,-a-b-c)$ use
$$
    S=a(e_0-e_1)+u e_1+v e_2,\qquad u=a+b,\quad v=c .
$$
Let $U=K[Z(e_1)^2]$, $V=K[Z(e_1)Z(e_2)]$,
$W=K[Z(e_2)^2]$. The [direct square identity](z5_quadratic.md#completing-the-direct-square)
gives
$$
 K[Z(S)^2]=u^2U+2uvV+v^2W+
           \frac89aK[Z(S)]-\frac16a^2K .
$$
The [two-forest reduction](z5_quadratic.md#resistance-derivative-at-the-original-graph)
at denominator nine has minimum surplus two on 102 proper
bridgeless subsets in each graph. Its forest counts are 3405,
3518 and 3445 respectively, each collected into 87 classes.
Compute all three scalar expansions. Integrate $U$ only.
The [finite evaluation theorem](README.md) puts the remaining
two in the same five rational coefficients. Their numerical
period values are unnecessary for the following rank proof.

Use the [degree-ten test](one_square.md#detecting-an-entire-orbit)
with $b=1$. After removing the bare column the five independent
row labels are $0,1,3,7,10$ on 156 and 149 and $0,1,3,7,11$
on 157. The calculation checks the line at infinity and a
triangular basis $f(x),y-h(x)$ for the ideal of maximal minors
in the chart $(a,b,c)=(x,1,y)$. The degree-ten polynomial $f$
is irreducible. Some three-column submatrix has maximal minors
spanning all ten ternary cubics, so at each defect the rank
including $K$ is exactly four. Compute the alternating cofactors
$L$ of $K$ and the first rows on $0,1,3$ in $\mathbb Q[x]/(f)$
with $y=h(x)$. The replay checks that $L\ne0$ annihilates all
sixteen first rows. It gives the following dimensions in the
degree-ten field, always over the rationals.

| Elements | Dimension |
|---|---:|
| Five coordinates of $L$ | 4 |
| All coordinates of $2uvL,v^2L$ | 7 |
| Previous ten elements and $u^2 L\cdot U$ | 8 |
| All coordinates of $2uvL,v^2L,u^2L$ | 9 |

Thus no assignments of rational vectors $V,W$ can cancel the
$U$ term after applying $L$. Nonvanishing survives every field
embedding. Two distinct defect directions already give different
four-dimensional spaces since equality would place their whole
joining line in the finite exceptional set. A repeated projective
direction uses the square. In all other positions obtain the
constant one by summing around a source of nonzero charge and
dividing by its injection. This proves the ordered assertion.

## Joint Galois group

The [factorization test](../../../notes/reviews/2026-12-13-z5-general.md)
gives cycle types $(10)$ and $(1,9)$ and a permutation whose
odd power is a transposition on each graph. These give
transitivity, then double transitivity, then all transpositions.
The primes in the receipt also give an invertible matrix of
quadratic characters for the discriminants of these three degree-ten
polynomials and the [preceding seven](one_square.md), taking the
degree-nine factor on 82. Their joint splitting group is
$S_{10}^9\times S_9$. Indeed, on adjoining a splitting field,
a nontrivial Galois intersection would contain its sign field,
whereas every quadratic subfield of the earlier product arises
from the preceding sign characters. Independence of square
classes rules this out.

## Replay

Use a fresh archive root. The square driver appends the index to
the directory prefix htfsq.

~~~sh
for i in 156 157 149
do
    python3 -B z5_end.py "$i" --archive "$archive/htf$i" | cmp - "current_$i.json"
    python3 -B z5_end_square.py "$archive" --index "$i" --worker scalar
    python3 -B z5_end_square.py "$archive" --index "$i" --worker angular
done
python3 -B z5_end_square.py "$archive" | cmp - z5_end_square.json
~~~
