# One paired detector for all three remaining rank powers

The original normalized cubic at sixth order is
$$
 \frac{i_6}{(\epsilon\pi\nu)^3}
  =\left(-\frac1{720}+c_2 N^2+c_4 N^4+c_6 N^6\right)
    [p_0,p_1]^6\operatorname{tr}(X_0[X_1,X_2]).
$$
The three unknown numbers now use **9,528 evaluations on 4,015 graphs**
jointly. This includes the six mixed evaluations.
The [earlier detector](../logarithmic/README.md) has 37,126 evaluations
on 4,024 graphs. All original contributions are retained. The reduction
changes the determining input of the proven local equation and uses
the known [constant coefficient](../zero-rank/README.md).
It does not assign the three missing numbers.

[Reduced rows](short.jsonl) · [Exact finite coefficients](formula.json) · [Mixed and other checks](contacts.json) · [Density test](independence.json)

## Using the rows

The basis for each three-entry vector below is $1,\pi^2,\pi^4$.
Read the three rows of the field `short_finite` in [formula.json](formula.json)
as the finite terms for $j=2,4,6$. The [short table](short.jsonl)
has one line $[i,w,[[j,q_j],\ldots]]$ per remaining integral. Absent
weights are zero. In slot order $10,11,12,13$ assign momenta by
the indices $w$ from the list
$$
  ((1,0),(-1,0),(0,1),(0,-1)).
$$
Use the [original signed geometric kernel](../k4/original.md)
$K_i(w)$, with its real Gaussian factor $-1/2$ per pair and no color,
symmetry, heat or differential factors. The exact formula is
$$
 c_j= \text{finite term for }j+
 \frac{1}{\pi^3}\sum_{i,w} q_j(i,w)K_i(w).
$$
The four matrix units stay $E_{12},E_{23},E_{34},E_{41}$.
The signs, symmetry divisors and differential divisor two are already
included in the weights. The same [convergent lattice rule](../logarithmic/README.md)
applies with these sources. Both masses in the [absolute estimate](../logarithmic/count.md)
are one.

| Power | Before the constant identity | After the identity |
|---|---:|---:|
| $N^2$ | 9,517 | 9,295 |
| $N^4$ | 8,201 | 8,201 |
| $N^6$ | 69 | 69 |
| Union | 9,722 | 9,528 |

The six mixed terms are on graphs $59,286,383$. They can alternatively
be read as the [scalar integrals](../six-core/two.md) $I(\alpha)$.
For each base graph use the original order of edges and replace the
six terms collectively by
$$
 \frac1\pi\sum_{\alpha}
   \left(w_j(\alpha)-\mathbf1_{j=2}\frac43 w_0(\alpha)\right)
     I(\alpha).
$$
Here the rows $[2\alpha,[[j,w_j],\ldots]]$ are in the field `mixed`
of [contacts.json](contacts.json), grouped by base graph. The
[uniform rational series](../six-core/two_series.md) remains applicable.

## Full reduction before using the constant coefficient

The [paired planar calculation](../planar/README.md) identifies the
cyclic detector at these momenta. The differential equals two and
only its column survives in [the all-input basis](../tensor/README.md).
These two facts are independent of rank. The [assembly](formula.py)
sums the 24 ordered trees and inserts the all-input theta polynomials.
It computes the four rank powers by interpolation in $N^2$ at
$N=4,5,6,7$ and the two rational channels by setting the formal
$\pi^2$ to zero and one. It checks all eight entries against the
differential column and the known constant coefficient.

For the four-loop contacts the [replay](quadratic_all.py)
calls the original [quadratic evaluator](../quadratic/README.md)
with the paired momenta on all 50 graphs. The [table](quadratic_all.jsonl)
contains both kinds of insertions. For unweighted square and pair
polynomials $S(N),T(N)$ in the two channels after removing
$\pi^2$, the contribution here is
$$
 -\frac{3N^2+10}{40} S(N)-\frac{N^2}{8}T(N).
$$
The factor $1/2$ is the detector division. The replay checks the
numerator at 531 source and rank settings against the rational
calculation and integrates 2,825,717 weighted scalar orbits,
counting the orbits separately in each sector. The power six
agrees with the separate planar calculation on each graph.

For the six-loop terms the [reduction](contacts.py) starts with all
4,420 graphs in original order. A mode is specified by the slot
$i=1,2,3$ whose momentum is opposite that at slot zero.
The remaining two slots carry the other opposite pair. Changing
the signs of axes or exchanging them preserves a sixth determinant
power. For each cyclic triple $(i,j,k)$ from $(1,2,3)$ the eight
labelings thus give the same geometric integral. Their signed
color is $4(m_j-m_k)$, with $m_j$ the entire single-trace rank
polynomial having $j$ opposite zero. Every such polynomial is checked
against the sum over permutations in the original color archive.
The double traces vanish on the matrix units.

The [parallel-pair move](../bubbles/README.md) holds for arbitrary
balanced momenta. Each replacement uses the two coefficients
$-1/3,+1/3$ with the original sign on the label permutation already
in the color weight. The [signed automorphisms](../../../../notes/reviews/verify_20261213_bare_orbits.py)
then transport the three modes with their full orientation signs.
The null test here admits a short proof. On a two-edge cut separating
an opposite pair from the other pair, orient the two edges around a
crossing cycle. Conservation equates their currents in both
components. The two cycle columns are equal too. Vary one length
by one and the other by minus one, holding all other lengths fixed.
This kills the twelve holomorphic forms and every entry of the
metric differential. It is independent of the radial vector, so
the entire density vanishes. Conversely the cycle columns detect
all two-edge cuts up to sign, since a path between the endpoints
avoiding both edges would give a cycle using just one. The test
includes opposite marks on a common subdivided path.

| Step | Modes |
|---|---:|
| After summing colors over all 24 labelings | 12,577 |
| After parallel-pair exchanges | 12,167 |
| Deleted by the null and signed stabilizer tests | 1,864 |
| After grouping by signed graph symmetries | 9,964 |
| Ordinary terms still to integrate | 9,716 |
| Mixed terms | 6 |

The already calculated geometry covers 179 ordinary graphs and nine
mixed graphs before orbit grouping. These are the three ladders,
twelve tetrahedral graphs, 44 single-arm and nine two-arm contacts,
eight diamond cases and 112 simple cores with a two-edge cut.
The saved polynomial frame for each is evaluated after homogenizing
its source coordinates. In particular powers $c^a d^b$ become
$[p_0,p_1]^{6-a-b}[p_3,p_2]^a[p_0,p_2]^b$ in the recorded source order.
The replay checks the old assignment tables wherever used, all
signed automorphisms and all parallel exchanges on the new
assignments. The known geometric values are summed twice, by the
direct weights and after the reductions. Both computations agree
coefficientwise, including at every mixed scalar exponent.
The complete list at power six agrees with the [planar table](../planar/detector.json).

The [density replay](independence.py) uses the original exterior
determinants with the four new sources. At the first three positive
integer points from the existing [sampling procedure](../color-spans/verify.py)
on each graph, the matrix of retained modes has full column rank
modulo $1{,}000{,}000{,}007$. The row-dependent square root is removed.
There are 212 graphs of rank one, 1,926 of rank two and 1,886 of
rank three. The inversions are checked, hence the ranks lift to
characteristic zero. This shows that no further linear dependence
holds on the retained densities with fixed edge ordering within a
graph. It leaves open relations after integration.

## Using the exact constant term

Before this last operation use [pending.jsonl](pending.jsonl)
together with the six rows of `mixed_modes` in the contacts table.
Write $F_j$ for the four finite terms in the field `finite`
of the formula table. Then the signed sum of all pending terms in
the constant channel after dividing by $\pi^3$ is
$$
 R_0=-\frac1{720}-F_0.
$$
The exact vector is recorded in `pending_constant`.
The two alternating series for $\arctan(1/5)$ and $\arctan(1/239)$
give the rigorous enclosure
$$
 467118164862854 < 10^{18}R_0 < 467118164862855 .
$$
Subtract $4/3$ times each constant weight from the corresponding
power-two weight, and add $4R_0/3$ to $F_2$. Powers four and six
are unchanged. Drop the now unused constant channel and any all-zero row.

This is the largest joint deletion obtainable by adding constant
multiples of the one known rank equation to the three other equations
on this fixed list. Indeed a deleted nonzero row must have nonzero
constant weight, and its other three weights divided by that weight
must be exactly the chosen three multipliers. The most frequent
triple is $(4/3,0,0)$ on 194 rows, followed by another triple on 160.
This optimality makes no assumption about possible additional
relations between integrated periods.

## Reproduction

Run from this directory using the same dependencies as for the
quadratic and signed graph calculations. The fourth-loop calculation
takes longest. For a fresh evaluation omit any scratch directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B quadratic_all.py | cmp - quadratic_all.jsonl
python -B contacts.py | cmp - contacts.json
python -B formula.py | cmp - formula.json
python -B independence.py | cmp - independence.json
~~~
