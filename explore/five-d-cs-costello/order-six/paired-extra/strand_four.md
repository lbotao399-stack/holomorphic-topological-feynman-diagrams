# Fourth moments of two strand families

For the [paired detector](../paired/README.md) the same simplices as in
[the area proof](sweep.md) admit a stronger exclusion. The calculation
below still uses absolute volumes. It does not determine the signs of
the individual lower rank powers.

## Exact fourth moment

Retain the two independent uniform simplex mass vectors $x,y$ of length
seven and the signed matrix $C$ of the area test. Any attainable point
satisfies $Z=x^{\mathsf T}Cy\le0$, with $|C_{ij}|\le16$. Keep the prior
reciprocity, nonpositive-mean and all-nonnegative cases unchanged.

For the remaining product simplices use integer moments
$m_j=D\,\mathbb E Z^j$, where $D=(7\cdot8\cdot9\cdot10)^2$.
To compute them take fourteen independent exponential variables
of mean one, in two lists $X,Y$ of length seven. Their list sums are
independent of the normalized mass vectors and have gamma shape seven.
Consequently
$$
 m_j=\frac{D}{(7\cdots(6+j))^2}
                  \mathbb E(X^{\mathsf T} C Y)^j .
$$
This follows also by integrating each monomial over the two simplices.
Write $W_i$ for the dot product of row $i$ with $Y$, $S=\sum_i W_i$
and $p_r=\sum_i W_i^r$. Conditional on $Y$, the first four moments are
$$
 S,\quad S^2+p_2,\quad S^3+3Sp_2+2p_3,\quad
 S^4+6S^2p_2+3p_2^2+8Sp_3+6p_4.
$$
Indeed the conditional generating function is $\prod_i(1-tW_i)^{-1}$.
For the remaining average, use the same four polynomials on row
coefficients, including the row of column sums. Mixed moments of two
linear forms follow by polarization. Explicitly for coefficient lists
$u,v$ put $u_r=\sum_i u_i^r$, $v_r=\sum_i v_i^r$,
$d_{rs}=\sum_i u_i^r v_i^s$ and $U=u\cdot Y$, $V=v\cdot Y$. Then
$$
\begin{aligned}
 \mathbb E[U^2V]&=v_1\mathbb E U^2+2u_1d_{11}+2d_{21},\\
 \mathbb E[U^3V]&=v_1\mathbb E U^3+3d_{11}\mathbb E U^2+6u_1d_{21}+6d_{31},\\
 \mathbb E[U^2V^2]&=(\mathbb E U^2)(\mathbb E V^2)
   +4u_1v_1d_{11}+2d_{11}^2+4v_1d_{21}+4u_1d_{12}+6d_{22}.
\end{aligned}
$$

## Two polynomial lower bounds for the excluded fraction

Set
$$
 M=m_2m_4-m_3^2,\quad A=m_1m_4-m_2m_3,\quad B=m_1m_3-m_2^2 .
$$
Always keep the [second moment test](sweep.md), and use an additional
test only when $M>0$.

* If $A,B\ge0$, the polynomial
  $1-(1-AZ/M+BZ^2/M)^2$ is at most zero on the nonpositive half-line
  and at most one everywhere. Its expectation is
  $(A m_1-Bm_2)/(MD)$, by the two normal equations eliminating the
  linear and quadratic terms of the residual. Thus this expectation
  is a lower bound on $\Pr(Z>0)$.
* If $B<0$, put $X=64Z$ in this test only. For any $a,b>0$ use
  $$
   \frac{X(X+a)^2\big((4b+2a)b-(3b+a)X\big)}{b^2(a+b)^3}.
  $$
  It is nonpositive for $X\le0$ and past the positive root of its last
  factor. On the intervening positive interval it is strictly log
  concave and has value one and derivative zero at $b$. Hence its
  expectation is another valid lower bound. The algorithm takes
  $a,b$ to be the upward-rounded magnitudes of the negative and positive
  roots of $4096M-64AX+BX^2$ clipped to $[1,4096]$. Any such choices
  are valid independently of the root accuracy.

The [implementation](strand_moment.hpp) rounds each excluded fraction
down to millionths. The first two moments are checked on every mixed
cell against the original calculation. Entries of the extra row of
column sums are bounded by $112$, and the sum of their absolute values
by $784$. Replacing all coefficients by their absolute upper bounds
in the fourth-moment formulas bounds the sum of the absolute summands
before normalizing by $D\,16^4<2^{41}$, using the same gamma identity.
This fits signed 64 bits. In the tests $|m_j|\le D\,16^j$ for $1\le j\le4$.
Thus $|A|,|B|,|M|<2^{76}$. The root tests fit signed 128 bits, and both
expectation numerators after multiplication by $10^6$ have magnitude
below $2^{126}$ by these same bounds and $a,b\le4096$.


## Integrated bounds

The [receipt](strand_four.json) excludes at least
$123162386049376/10^6$ of the $171080798$ mixed cells by volume.
This improves the corresponding exclusion by $12278804600043/10^6$.
The [driver](strand_four.py) uses the same two shift vectors as the
[second moment calculation](sweep.md), with the
[certified sixth-power interval](../cartan/mesh_bounds.md).
In the order of known constraints $0,3,5,6$, write $p$ for a shift
and $p_6$ for its last entry. For a target row $d=2,4$ take the
original [constant rows and weights](bipolar.md#a-sharp-interval-calculation)
before centring. Adding the four shifted rows yields the identity
$$
 c_d=F_d+p\cdot (F_0,F_3,F_5,F_6)-p_6c_6+
 \sum_i(w_{di}+p\cdot(w_{0i},w_{3i},w_{5i},w_{6i}))u_i .
$$
The absolute value of each normalized geometric integral $u_i$ is at
most its remaining area in cell units divided by $720^2$. Using the
constant enclosures there, the two radii from these geometric rows give
$$
 -4905574/1000<c_2<4905572/1000,\qquad
 -566167/1000<c_4<566166/1000 .
$$
Both last shifts are nonzero, so strictness also follows from the
strict bound on $c_6$.

In particular **the full sixth-order cubic and all its nonzero-order
derivatives through six are negative for real ranks $N\ge2231$** in
the [scalar convention](../cartan/cotree_cap.md). Indeed after
discarding the negative constant $-1/720$ and multiplying the
upper bound by $10^{20}/N^2$, its value at $2231$ is
$$
 (4905572+566166\cdot2231^2)10^{17}
 -11384484505617481\cdot2231^4
 =-238866668601460096545255401 .
$$
The positive terms decrease relative to $N^4$ thereafter.
Multiplication of the derivative of order $j$ by
$N^j(6-j)!/6!$ keeps the leading monomial and can only decrease
each positive bound on the lower terms. This is a sufficient threshold.

Generate the receipt in this directory. Omitting the additional
compiler switch leaves the original second moment calculation unchanged.

~~~sh
g++ -O3 -march=native -std=c++17 -DSTRAND_FOUR sweep.cpp -o /tmp/strand-four
OPENBLAS_NUM_THREADS=1 python3 -B strand_four.py /tmp/strand-four | cmp - strand_four.json
~~~
