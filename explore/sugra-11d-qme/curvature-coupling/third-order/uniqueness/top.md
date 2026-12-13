# Highest relative rows at principal weight fifteen

Use the [Laurent comparison](README.md#the-three-translation-rows-on-laurent-coefficients)
and its variables $s$ for translation count, $r$ for relative
degree before adding ten, $b$ for the coefficient index and
$m$ for positive jet count.

In row $s=4$ one has $r=m-7-b$ with $m\le12-b$. At $r=5$
this forces $b=0$ and twelve copies of the even first-order form
jet $F_1$. The dual coefficient is just a single upper index,
represented by the vector $z$. The [Newton and Weyl calculation](../../weight-ten/ten.py)
gives dimension 21. The part of the incoming map on the source type
$F_1^{10}X_2$ alone has rank 21. Here and below, powers describe
the number of occurrences of each jet in a polynomial.

At the same index $b=0$ the only contributing replacement from
this source to the target is
$$
 Y^i_{ab}=\partial_a\partial_b X^i(0)
 \ \longmapsto
 \bigl(*(F_a\wedge F_b)\bigr)^i,\qquad
 F_a=\partial_a F(0),
$$
up to a common row sign. This follows by differentiating the
quadratic form term in the vector equation twice. The coefficient
of $F_a\wedge F_b$ is one because the mixed derivatives cancel
the $1/2$ in the equation. No constant-form term survives on the
bottom index of the dual module. The polarization is evaluated
by repeating the same even field, so no factorials occur.

For each trial polynomial take the $Y$ slot first, then the
$F_a$ slots. Contract the indices against one another and against
volume tensors in the specified order. At $s=4$ there are six
volume tensors. The indices to contract consist of the upper index
of $Y$, the two derivative indices of $Y$, then the ordered triples
of a derivative index and two form indices for each remaining slot.
The one free lower mark is evaluated on $z=e_1$.

In row $s=5$ one has $r=m-5-b$ with $m\le15-b$. At $r=10$
we must have $b=0$, $m=15$ and only $F_1$ slots. Here the same
test uses the source type $F_1^{13}X_2$. There are eight volume
tensors and no mark, and the coefficient is the trivial
representation. The rank is the full 20.

## Certificates

| $s$ | $r$ | Source type dimension | Target dimension | Minor modulo 104729 |
|---:|---:|---:|---:|---:|
| 4 | 5 | 219 | 21 | 33359 |
| 5 | 10 | 240 | 20 | 66703 |

[The Python calculation](top.py) lists the test jets first and
then the contractions for each square minor. Use zero-based indices.
A word $ijk$ followed by $x$ adds $x$ to the coefficient of
$dz^j\wedge dz^k$ in $F_i$. A two-digit word $ik$ means $iik$.
The [integer evaluator](top.cpp) checks the cyclic closure
condition on every resulting jet. The contraction strings use
the index order above. In the first minor, labels zero through
five each collect five indices, in reading order, for an alternating
volume. Label six gives the free mark and the two sevens contract
the vector output into a lower index. In the second minor, labels
zero through seven give volumes and the two eights contract the
vector. The evaluator internally interchanges codes six and seven
in the first minor so that the vector code always equals the
number of volumes.

For the bracket value, the two input two-forms are summed over
strictly ordered index pairs. The evaluator remembers the
already used indices of each volume as a bit mask. Every new
index receives the sign of its inversions with earlier indices
of that volume. Repetitions give zero. If both skew indices
of one form are on the same volume, the two orders have equal
contributions. A cache at fixed depth uses the masks and the
vector output index since the suffix depends on nothing else.
At most 24 entries with coefficients bounded by 13 enter a
first jet. The bracket coefficients therefore have magnitude at
most $24^2\cdot13^2$. At most 125 bracket entries are summed
after multiplication by a reduced residue, within signed 64-bit
range. The determinants certify characteristic-zero ranks without
requiring any assertion that the chosen jet family spans all jets.

Both highest terms therefore vanish after taking the positive
jet differential on their rows. This is a relative calculation.
The first vanishing removes that row from degree fifteen after the
Laurent shift. The second removes degree twenty.

~~~sh
g++ -std=c++17 -O3 -ftrapv top.cpp -o /tmp/relative-top
python -B top.py /tmp/relative-top | cmp - top.json
~~~

[Receipt](top.json)
