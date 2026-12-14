# Four-loop soft derivative with all vertex weights present

I checked the [soft four-loop construction](../../explore/five-d-cs-costello/order-six/cartan/four.py)
using the [Cartan convention](2026-12-13-cartan.md) for the
three-point coefficient. I obtain the same derivative and signs
for both matrix tests.

## Change of basis

Let $a,b,c$ be the three slots other than the soft one, in graph
order. Assign their incoming momenta by a permutation of
$e_1,e_2,-e_1-e_2$. The linear map from the unpermuted list to
this list has determinant equal to the sign of the permutation.
The current wedge contributes its fourth power and each vertex
area one further power. In the unpermuted coordinates the first
detector therefore varies the soft momentum by the vector at the
position of the first input. The second detector uses the negative
of the vector at the position of the second input. This proves the
two velocity rules including the additional sign at odd vertex
degree. Take the negative derivative in both cases.

On one subdivided edge the vertical columns are its cycle column
tensored with successive partial sums of its external momenta.
Taking consecutive differences has determinant one, so they may
be replaced by individual momenta. At zero soft momentum the
corresponding column is zero. Only that column can contribute to
the derivative, independently of which other momentum is varied
to maintain conservation. An area at the soft point kills the
derivative too. This justifies using its vacant vertex to supply
one or two factors equal to one in the quadratic calculation,
with the same pole $15/2$ after multiplying their numerators by
the determinant $U$ of the cycle metric for each vacant factor.

## A direct test before differentiation

The [replay](2026-12-13-cartan-four.py) sums orientation signs over
all $2^{10}$ choices of local cyclic orders. To evaluate the color,
compose the local permutations with the transpositions pairing
internal flags. Each resulting cycle contributes the trace of
its external matrix word, or $N$ if empty. For an edge joining
two symmetric tensors the trace-pairing subtraction omits its
transposition and contributes $-1/N$. Elsewhere a scalar slot is
killed by the commutator, and in these two graphs no vertex pair
has two original edges between it. Thus the uncut term and the
thirteen possible single cuts exhaust the expansion through two
insertions. The external words are evaluated by multiplying the
displayed matrices directly.

For each of 24 assignments and two detectors take balanced
momentum changes of amounts $\delta=\pm1,\pm2,\pm3$, cycling the
compensation among the three remaining slots. Use the earlier
[full density](../../explore/five-d-cs-costello/order-five/reconstruct_marked.py)
and the ten actual area polynomials at **each** changed point.
Integrate all 66 choices on the splitting simplices. If $V$ is
the resulting polynomial, its degree in $\delta$ is at most
six. The wedge is quartic in the changed coordinate and each
area is at most linear. The contribution equals
$$
 -V'(0)=\frac1{60}\sum_{j=1}^3(-45,9,-1)_j
                    \big(V(j)-V(-j)\big).
$$
All derivatives with an area on the soft vertex vanish separately.

At the nine resistance totals $(3,8,5,7,11,13,17,1,19)$ this gives
576 full momentum settings across graphs 3 and 39, or 38016
integrated marked values. After multiplying by
$4\cdot12!\,U^7/\prod_i R_{e_i}$, where the four indices refer
to the split edges with repetition, the signed sums agree exactly
with the 134 and 80 reduced requests, combined separately by test,
type and rank power. The [receipt](2026-12-13-cartan-four.json)
records the integers before automorphism division. These tests check
the differentiated integrands and reuse the prior scalar reduction.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-cartan-four.py | cmp - 2026-12-13-cartan-four.json
~~~
