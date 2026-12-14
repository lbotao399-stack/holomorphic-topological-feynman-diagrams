# Signed checks and square first-moment minors

For the [parallel paths](../../explore/circuit-general/source-support/minimal.md)
use its path order, source and normalized reciprocal resistances.
The [independent replay](2026-12-13-minimal-words.py) constructs each
routing from paired signs and computes the divergence. It solves the
grounded Laplacian with a reverse greedy tree and normalizes cycle
orientation by the full stacked determinant. It compares the direct
current, tree polynomial and signed density at three resistance points
per row of the [receipt](2026-12-13-minimal-words.json).

## Orientation and cancellations

With direct resistance one and path totals $R_j$, differentiating
$R_j=u_0/u_j$ gives the diagonal matrix with entries $-R_j/u_j$
plus a matrix all of whose columns equal $(-1/u_j)_j$.
The determinant lemma and $u_0+\sum_j u_j=1$ give the full absolute
Jacobian $\prod_j R_j^{H+1}/u_0^{n+1}$ after including the path fractions.
For the direct edge followed by path edges, deleting the last edge
of each path from the incidence matrix gives determinant $(-1)^{n(H-1)}$.
When these deleted edges are moved to the right, the permutation adds
$\binom n2(H-1)$ transpositions. Both incidence signs disappear on taking
the $H$th power. Grouping the current determinant by paths adds the
sign $\sigma=(-1)^{\binom n2\binom H2}$. The path block has determinant
$2^{n-1}u_j X_j$, since the weighted mean replaces its final column,
and the other columns are the fixed routing differences. The full tree
polynomial is $\prod_j R_j/u_0$, giving the transformed density
$\sigma 2^{n(n-1)} u_0^{H-1}\prod_{i=1}^n X_i$.

Exchanging paired fractions for one active coordinate everywhere
preserves the group indicators. Only one odd coordinate may enter
through each insertion. At first possible length $n$ every active
coordinate is used once. Exchanging the two fractions on one path
then forces the two occurrences of this coordinate to use that same
path. For the direct-edge test, allocate the active indices successively
to paths, omitting index $j$ at path $j$. The weight of a subset of
size $s$ allocated there is $2^s/(H-1+2s)!$. This follows from the
simplex factorial rule since each pair contributes $2!-2+2!=2$.
The remaining integral of $u_0^{H+n-1}$ gives $(H+n-1)!/(H+2n-1)!$.
The subset recurrence agrees exactly with the separate enumeration
of all functions without fixed points.

The full tensor criterion follows from the common invariant sum-zero
subspace of $I-u\mathbf 1^{\mathsf T}$, on which it is the identity.
The quotient eigenvalue $u_0$ is positive. In the resulting fixed tensor
basis all integrated diagonal entries are positive. Both the diagonal
factorial weights and the matrix with ones off the diagonal and zeros
on the diagonal are invertible. Thus any nonzero permutation coefficient
is detected by some tuple of long paths. For extra slots the internal
charges span the current space by the hyperplane calculation, so
conservation inserts a nonzero constant as a sum of incident currents.

## A smaller test for twelve parameter pairs

Restrict **both** rows and columns to permutations. In the rows use
each long path exactly once, taking its first edge for definiteness.
The columns permute the active coordinates. Write $\ell_i$ for the
path in the slot assigned coordinate $i$. For a function $f$ satisfying
$f(i)\ne i$, let $m_j$ count the occurrences of $j$ in $f$, and let
$b$ count equalities $f(i)=\ell_i$. The entry is
$$
 \sigma\,2^{n^2}(H-1)!
 \sum_{f(i)\ne i\ \forall i}
 \frac{1}{\prod_j(H-1+2m_j)!}
 \sum_{a=0}^b\frac{(-1)^a\binom ba}{(H-1+2n-a)!}.
$$
Indeed each term choosing $a$ equalities from
$\prod_i(u_{\ell_i}-\delta_{\ell_i,f(i)})$ has exactly $n-a$ **distinct**
simplex factors. This gives the inner sum without integrating a matrix.

In lexicographic row and column order the exact determinants reduced
modulo $1000000007$ are as follows. All denominators are units.

| Loops $n$ | Size | $H=2n-2$ | $H=2n-1$ | $H=2n$ |
|---:|---:|---:|---:|---:|
| 2 | 2 | 716872433 | 241818846 | 643822966 |
| 3 | 6 | 322578442 | 169696762 | 415828737 |
| 4 | 24 | 396413384 | 127810324 | 420964733 |
| 5 | 120 | 69042851 | 10448294 | 832237104 |

For these twelve pairs, a complete set of tests at length $n$ uses
each long path once. The general proof allowing repeated paths applies
at all other parameters.

~~~sh
python3 -B 2026-12-13-minimal-words.py | cmp - 2026-12-13-minimal-words.json
~~~
