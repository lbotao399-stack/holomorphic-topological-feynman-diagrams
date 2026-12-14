# An optimal simultaneous subtraction from the two trace detectors

The three coefficients of $N^2,N^4,N^6$ in the [order-six cubic](../paired/README.md)
can be evaluated jointly using **8,977 geometric integrals on 3,969 graphs**.
This includes the six mixed integrals. Compared to the common 9,722
terms before subtraction, the known constant coefficient alone eliminates
194 terms and all the available rank equations together eliminate **745**.
The latter count is sharp for the linear operations below. The values
of the three coefficients still require integration.

## Evaluation

Take the same units, momenta and original geometric kernels $K_i(w)$ as
the [paired calculation](../paired/README.md). The vectors under
`finite` in [shift.json](shift.json) are the new finite parts in the
basis $(1,\pi^2,\pi^4)$. The [smaller table](smaller.jsonl) supplies the
weights in the same format as the paired list. Its lines are
$[i,w,[[j,q_j],\ldots]]$, omitting zero weights. Evaluate
$$
 c_j=\text{finite part}_j+
     \pi^{-3}\sum_{i,w}q_j(i,w) K_i(w).
$$

| Power $j$ | Nonzero weights |
|---|---:|
| 2 | 8,931 |
| 4 | 8,201 |
| 6 | 69 |

As an alternative, for $i=59,286,383$ replace the two rows per graph
by the corresponding `mixed` list from [shift.json](shift.json).
It gives rows $[2\alpha,[[j,q_j],\ldots]]$. Their contribution is
$\pi^{-1}\sum_\alpha q_j(\alpha) I(\alpha)$ per base, with the
[original nine-edge measures](../six-core/two.md). No shift or
additional division is needed in either prescription.

## Rank equations and signs

Use the [single trace](../paired/README.md) at even powers and
[double trace](double.md) at odd powers with the common division by two.
For a graph and momentum assignment write $w_j$ for the resulting
rank-$j$ weight including the symmetry divisor. All seven weights
are reconstructed from the original [census](../census/README.md).
For each permutation the matrix-unit multiplication test demands
successor labels modulo four around each trace for the cyclic detector
and opposite labels modulo four on each two-cycle for the other detector.
Multiply by the permutation sign. The eight permutations with the same
opposite partner of slot zero have identical geometric integrals.

The [replay](shift.py) exchanges split parallel marks by the
[signed two-term rule](../bubbles/README.md). It tests cuts by
deleting each pair of edges and finding the component containing
vertex 10. If that component carries exactly two marks, the mode
pairing them vanishes by the current and cycle-column argument.
A graph automorphism acts with its vertex permutation sign times
$(-1)$ per reversal of an edge. Indeed on the chain space the
determinant is the edge permutation sign times this reversal factor.
Its quotient by the cycles has the vertex permutation determinant, by
the incidence sequence for a connected graph. Multiplying the cycle
determinant by the edge permutation sign gives the stated character.
Negative stabilizers give zero.

The old 9,722 labels suffice for both tensors. The code checks every
even entry against the paired rows, and $w_1=-w_0$ on each label
as implied by the [difference identity](../tensor/README.md).
It evaluates the 179 known source polynomials and every exponent
from the nine mixed graphs both before and after the exchanges and
symmetries. These computations agree coefficientwise. The latter
nine graphs stay in the pending list at this stage, represented by
their three bases.

Write $F_j$ for the lower terms plus the 179 known bare contributions.
Then the pending weighted sum, with the common $\pi^{-3}$, is known
at four powers. The field `known_pending` records
$$
 R_0=-1/720-F_0,\qquad R_1=-R_0,\qquad
 R_3=-F_3,\qquad R_5=-F_5.
$$
The first identity uses the [exact constant term](../zero-rank/README.md).
The last three use the vanishing of the cubic differential on the
chosen double trace. Therefore the simultaneous replacement
$$
 \begin{aligned}
 q_2&=w_2-\tfrac{13}{6}w_0-w_3-20w_5,&
 \text{finite part}_2&=F_2+\tfrac{13}{6}R_0+R_3+20R_5,\\
 q_j&=w_j, & \text{finite part}_j&=F_j\quad (j=4,6)
 \end{aligned}
$$
preserves the three answers. This is applied to the list **before**
the earlier $4/3$ subtraction.

## Sharp count on this list

Allow an arbitrary constant $3\times3$ matrix in place of the displayed
choice. A deleted row must satisfy
$$
 (w_2,w_4,w_6)^{\mathsf T}=M(w_0,w_3,w_5)^{\mathsf T}.
$$
Since $w_1=-w_0$, this includes all linear combinations of the four
known equations. The test works even over the reals. Group proportional
rows by a primitive integer vector, retaining their multiplicities.
Exactly 206 rows have all three inputs zero, hence are never deletable.

For the 1,134 rows with $w_5\ne0$, divide by this entry, and group
by $w_0/w_5$. On each of 31 slices the output vector is affine in
$w_3/w_5$. Within a slice one may keep a single point or choose two
with different arguments to determine the entire line. For each
possible first point the code counts all later points by this same
interpolant and includes the first point's multiplicity. Every fit
is tested at its earliest supporting point. The sum of the 31 separate
maxima is 198, an upper bound even when a common matrix is required.

At least 547 deletions must therefore come from the other 8,382
eligible rows to reach 745. These have $w_5=0$ and give 1,797
directions. A single direction occurs at most 216 times. With two
different directions satisfying the equation, their two input
vectors must be independent, since proportional inputs force proportional
outputs. Thus they determine the first two columns of $M$. Count
their multiplicities by the same earliest-point method. Only six
column pairs attain at least 547. For each pair, every row with
$w_5\ne0$ prescribes the last column uniquely by subtraction and
division. The most frequent completion gives the exact maximum
for that pair.

| Rows at $w_5=0$ | Additional rows | Total |
|---:|---:|---:|
| 720 | 25 | 745 |
| 681 | 41 | 722 |
| 633 | 73 | 706 |
| 615 | 44 | 659 |
| 571 | 39 | 610 |
| 556 | 49 | 605 |

The `contenders` field stores totals followed by the two counts and
the interpolants. Each interpolant gives its common denominator first,
then its numerators by row. This establishes optimality for simultaneous
constant linear subtraction on the specified list. Further identities
between integrated periods could change the list itself.

## Reproduction

After the [paired](../paired/README.md) and [double-trace](double.md)
receipts are available, run the following in this directory.

~~~sh
python -B shift.py | cmp - shift.json
~~~

This checks the smaller table byte for byte. To regenerate it include
`--write` in the Python command.
