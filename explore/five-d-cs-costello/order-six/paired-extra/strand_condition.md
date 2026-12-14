# Conditional moments of the paired area on a bypass

Both the [crossed-path test](strand_bypass.md) and the
[fourth area moments](strand_four.md) apply to the same product
simplices. Here is a way of combining them while accounting for their
dependence. It gives an additional positive-volume exclusion.

## Conditional test

On each mixed cell with positive mean in the area calculation let
$Z=x^t C y$ be the signed area test. Thus $Z\le0$ on the attainable
part of the product of simplices. Among the individual inequalities
(1) of [the bypass calculation](strand_bypass.md#the-bypass-inequality)
choose the largest rounded exclusion, keeping the first on ties.
Skip the extra test if no positive exclusion is available. Let $A$
be the event of **passing** this test. With the unnormalized moments
$$
       \mu=\mathbb E[Z\mathbf1_A],\qquad
       \nu=\mathbb E[Z^2\mathbf1_A]
$$
we obtain for $\mu>0$ the following excluded fraction:
$$
             \Pr(A^c)+\mu^2/\nu .
$$
Indeed the events $A^c$ and $A\cap\{Z>0\}$ are disjoint.
Cauchy–Schwarz on $A\cap\{Z>0\}$ bounds its probability below by
the second term, since its first moment of $Z$ is at least $\mu$.
Use the larger of this result and the previous combined bound.

## Shifting the gamma shapes

Label each strand by its role in the chosen inequality. Role zero
means that the strand is counted in the numerator of the corresponding
directional ratio, roles $1,\dots,6$ give its multiplicity $m_i$
or $n_j$ in the denominator, and role seven means neither.
These roles are disjoint by the bypass argument.

Multiplication by a mass monomial simply shifts the gamma parameters.
For a uniform seven-part simplex and a list of indices with multiplicities
$u_i$, its monomial has mean
$$
       \frac{6!\prod_i u_i!}{(6+\sum_i u_i)!}.
$$
After weighting by the monomial and dividing by this mean the masses
are normalized independent gamma variables of shapes $1+u_i$.
Both assertions follow by changing variables from the seven independent
gamma variables to their sum and normalized masses. For the ratio test
the normalization still cancels. Each selected index therefore adds
one to the gamma shape of its role, except that role seven has no effect.
Multiplicity is counted twice for a repeated index.

Write $P_{i k;j l}$ for the probability of $A$ after the shifts
from horizontal indices $i,k$ and vertical indices $j,l$.
Use $P_{i;j}$ for the single shifts. Applying the mass means gives
$$
 \begin{aligned}
   49\mu &= \sum_{i,j} C_{ij} P_{i;j},\\
   3136\nu &= \sum_{i,j,k,l}
        C_{ij}C_{kl}(1+\delta_{ik})(1+\delta_{jl})P_{i k;j l}.
 \end{aligned}
$$
Here $\delta$ is one for equal indices and zero otherwise.
The [integer calculation](strand_condition.hpp) groups the first
part of the double moment by the two role labels of each matrix entry.
The two single-delta parts use row and column sums within each role.
The last part uses the individual squared entries. The
[shifted probability table](strand_condition.py) uses the same
signed gamma decomposition and logarithm bounds as the unshifted
calculation, with total shape at most nine per direction.
A missing second shift is entered as role seven.

## Integer error control

The table returns $10^6$ minus the downward-rounded exclusion in
millionths. Thus each entry is within two units of the exact
$10^6P$, allowing also for the probability enclosure width
below $10^{-15}$. Since $|C_{ij}|\le16$, a lower bound $m$ on
$49\cdot10^6\mu$ is found by subtracting $2\cdot49\cdot16=1568$
from the computed sum. An upper bound $v$ on $3136\cdot10^6\nu$
uses the addition $2\cdot56^2\cdot16^2=1605632$ to the second sum.
Every signed group sum and intermediate term in the two evaluations
fits 64 bits by the same absolute estimates times $10^6$.
For $m>0$, $v>0$ and the additional excluded millionths are at least
$$
                  \left\lfloor\frac{64m^2}{49v}\right\rfloor .
$$
The numerator uses signed 128-bit arithmetic, with $m<10^9$.

## Integrated bounds

The [receipt](strand_condition.json) improves 96,421,654 product
cells, removing a further $2872499940022/10^6$ by volume in the units
of the [strand calculation](sweep.md#simplex-decomposition).
The computation checks the preceding full bypass receipt, then
applies its same shifts and leading interval to the reduced widths.
This gives
$$
 -2058261/1000<c_2<2058259/1000,\qquad
 -245999/1000<c_4<245998/1000 .
$$
Consequently the [normalized sixth-order cubic](../paired/README.md)
and all its derivatives of orders one through six are strictly negative
for **real ranks $N\ge1470$**. Indeed at $N=1470$,
$$
 (2058259+245998N^2)10^{17}-11384484505617481N^4
 =-1809360699209669887610000.
$$
This is the upper bound after removing $-1/720$ and multiplying
by $10^{20}/N^2$. The leading negative term dominates thereafter.
Scaling each derivative of order $j$ by $N^j(6-j)!/6!$ retains that
leading term and cannot increase the positive bounds.

~~~sh
g++ -O3 -march=native -std=c++17 -DSTRAND_FOUR -DSTRAND_PATHS -DSTRAND_BYPASS -DSTRAND_CONDITION sweep.cpp -o /tmp/strand-condition
OPENBLAS_NUM_THREADS=1 python3 -B strand_condition.py /tmp/strand-condition | cmp - strand_condition.json
~~~
