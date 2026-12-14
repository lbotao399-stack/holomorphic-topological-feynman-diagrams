# The two additional paired equations from double traces

Keep the momenta and differential units of the [paired detector](../paired/README.md).
Use the four matrix units
$$
 (E_{12},E_{34},E_{21},E_{43}).
$$
Only $\operatorname{tr}(X_0X_2)\operatorname{tr}(X_1X_3)$ is one.
Every other trace type is zero, since the two disjoint pairs of
matrix labels cannot lie on a single cycle. In particular the
unknown cubic contributes zero via its differential. The resulting
equation is still divided by two for comparison with the cyclic
equations. The rank powers in this equation are $N,N^3,N^5$.

[Fourth-loop table](double_four.jsonl) · [Assembled lower terms](double_lower.json) · [Combined support reduction](shift.md)

## Lower orders

The only trees that can contribute have two odd vertices.
For orders $(1,5)$ the contraction on the specified paired traces
is $8/N$ before the coupling factors. There are eight ordered
assignments of the pairs $02,13$. The sign of $0213$ is minus,
and each reversal negates both the permutation sign and one
bracket. Both brackets in $0213$ are one. Each inverse scalar
contraction contributes $-1/N$. At orders $(3,3)$ the extra symmetry
divisor gives $4/N$. Thus, using $a^2/\mu=-N^2/4$ and the
[normalized couplings](../tensor/README.md), the tree term in
our common units is
$$
 -N k_5-\tfrac12N k_3^2 .
$$
The [lower assembly](double_lower.py) inserts the double trace into the
full [theta data](../degree_4.json) at determinant values
$(0,1,-1)$. The three rank coefficients of trees plus theta are
determined from $N=4,5,6$ by their proven parity and degree, with
the two rational channels computed separately. They agree with the
negative differential columns on odd rank rows of the
[all-input table](../tensor/components.json), as required since
the full double-trace equation has zero right side.

## Four-loop calculation

For each of the 2,750 placements [the evaluator](double_four.py)
reads every double-trace term and takes all signed assignments
with the specified pairing. It adds the weights for the eight
assignments of each paired momentum direction, since the determinant
of the corresponding coordinate change has sixth power one. Both
the degree-two vertex and the two degree-one vertices are included.
A negative rank exponent from an internal inverse scalar term is
retained through multiplication by the two odd couplings.
The code adds one to the rank indices temporarily to address the
even slots of the existing evaluator, then subtracts one before
saving. The output has physical rank indices. The replay makes
372 pointwise comparisons and counts 2,279,654 scalar orbits
with multiplicity across the output sectors.

As in the single trace, write $S,T$ for the integrated square and
pair tensors before coupling factors, each in channels $1,\pi^2$.
The field named combined at each graph stores
$-(3N^2+10)S/20-N^2T/4$. The final assembly divides this by two.
The power-one result is the negative of the power-zero result
of the [cyclic computation](../paired/quadratic_all.jsonl)
separately on **every graph**, as follows from the rank
difference relation. This check uses the independently calculated
scalar integrals on the two detectors.

The three entries under the lower field of
[double_lower.json](double_lower.json) are the complete lower terms
in channels $1,\pi^2,\pi^4$. For each rank the full paired sum
of bare six-loop terms equals the negative of the listed vector.
The remaining six-loop equations subtract the already evaluated
bare sectors in addition.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B double_four.py | cmp - double_four.jsonl
python -B double_lower.py | cmp - double_lower.json
~~~
