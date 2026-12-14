# An entire minimum face on core 41

In the [undeformed paired detector](periods.md#1-combined-answer), the
following 190 monomials have a combined **strictly positive** contribution
at every positive rank. After the four position integrations and all
fourteen projective length integrations we get
$$
\begin{aligned}
 \Delta c_2=4\Delta c_4
 &=-\frac{79426693483}{11102307401465280000}
   +\frac{189906793337712041}{42443381041975001088000}\pi^2
   -\frac{125185273}{276180826521600}\pi^4,\\
 \Delta c_6&=0.
\end{aligned}
$$
As a check, $715917386563899361932954091727<10^{40}\Delta c_2
<715917386563899361932954091728$ by the alternating Machin bounds
of [leading.py](leading.py). This contributes
$(N^2+N^4/4)\Delta c_2$ in the existing normalization. Deduct the
face from the complete numerator if the value is used separately.
The rest of core 41 remains in the initialized period formula.

## A positive factorization before integration

Take the minimum dot product of ordinary exponents with
$$
  (3,0,0,3,0,0,0,0,0,3,3,-4,-4,0,-4).
$$
The [tied determinant calculation](stars.md#1-exponents-and-signs)
gives minimum $-56$ for each of the two words on graphs 302 through
305, and at least $-52$ on all other words. The numbers of minimizing
partitions per word are respectively $480,576,600,240$. After summing
all ties, dividing by the sixth power of the initial cotree polynomial
and removing the section variable, only 303 survives. Combining both
of its words with their [shifted color weights](smaller.jsonl), the
ordinary numerator at this weight is
$$
 \frac{N^2+N^4/4}{36}
 T_1T_2^3T_{11}^4T_{12}^5T_{14}^5
 (T_1T_2+T_1T_5+T_2T_5)^3
 P(T_4,T_6,T_7,T_8),
$$
where the last factor is
$$
 P(x,y,z,w)=xw(x+z+w)^2\bigl(y(x+z+w)+3xw+zw\bigr).
$$
The [replay](integer_wheel.py) checks this identity in fifteen
variables over the integers after clearing the denominator.

Put $q=15/2$. With the [four-length fusion](stars.md#2-a-six-vertex-network)
on $0,1,2,5$, the resulting dual has the following links and powers
in logarithmic measure. Write $(p,r,t,u)$ for the four exponents
of a term of $P$ incremented by one.

| Variable | Fused | 3 | 4 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Link | 02 | 12 | 01 | 34 | 04 | 03 | 13 | 23 | 15 | 45 | 14 | 35 |
| Power | $13/2$ | 1 | $p$ | $r$ | $t$ | $u$ | 1 | 1 | 5 | 6 | 1 | 6 |

Expanding its trees gives all 1,140 original cotrees exactly once.
Each of the nineteen tuples has $p+r+t+u=10$ and $r=1,2$.
For each, sum the ten fusion factors with their weights. After
withdrawing one $\pi$ the coefficient of $N^2$ is exactly the
corresponding coefficient of $P/792$. This polynomial identity is
also checked separately. The detector contributes a remaining
$\pi^{-2}$.

## Six networks for each tuple

[Eliminate vertex 5](stars.md#3-elimination-of-a-triangle-and-the-value-of-i_4).
The incident powers sum to 17, so expand the second power of the
quadratic in the three new links. On edges $14,13,34$ the powers
are $3/2+j,3/2+k,5/2+l$ for $0\le j,k,l\le2$ and $j+k+l=4$.
Write $D$ for the product of
$$
 \frac{2!}{(2-j)!(2-k)!(2-l)!}
 \mathrm B(1,3/2+j)\mathrm B(1,3/2+k)\mathrm B(r,5/2+l).
$$
The three merged powers are $A=5/2+j,\ B=5/2+k,\ C=r+5/2+l$.
Write $b_e$ for the nine remaining powers, including these three.

Apply the [Gaussian position formula and three-leg complement](mixed_wheel.md#a-three-leg-complement).
Fix vertex 0 at the origin, 1 at a unit point. The powers from 2 to
$1,0,3$ are $1,13/2,1$. Their sum is $17/2$ and the complementary
powers are $13/2,1,13/2$, with gamma quotient exactly one. The links
01 and 03 retain their powers. The power on 13 changes to
$B+2-q=k-3$. Consequently, using 0 as hub and rim $(1,4,3,2)$ gives
$$
 \beta=(A,C,13/2,13/2),\qquad
 \gamma=(p,t,u,1),\qquad H=3-k,
$$
where $\beta$ lists rim powers, $\gamma$ lists spokes, and the
diagonal contributes the squared distance raised to $H$.
The multiplier of the harmonic sum including multiplicity is
$$
  \frac{D}{\pi^2}\prod_e\Gamma(b_e)
    \prod_{i=0}^3 \frac{D_i!}{\Gamma(\beta_i)},
 \qquad D_i=13/2-\beta_i .
$$
The product after $D/\pi^2$ is rational since the four
half-integer gamma factors in the numerator cancel the four
square-root factors from the rim.

## Iterating the diagonal difference

For $r=2,\ k=0$ the sum of the $D_i$ is only two. Even a single
gain of two powers in the angular expansion leaves an insufficient
decay bound. We prove that every multiplication by the diagonal
gains two powers after grouping by harmonic degree.

Use $\lambda=13/2$, $s=n+\lambda$, and the
[angular eigenvalues](../aligned/README.md#angular-transfer)
$k_\beta(s,v)$ for a log-radius difference $v$. For any fixed
nonnegative integer $a$ and every sufficiently large real $s$,
$$
 |\partial_s^a k_\beta(s,v)|
 \le C_a s^{-2D-1-a}e^{-s|v|/4},
 \qquad D=\lambda-\beta .
$$
Indeed [the convolution representation](../aligned/README.md#why-the-harmonic-sum-converges)
has $D+1$ factors $e^{-b|v|}/(2b)$ with $b=s+2i-D$.
In each derivative term, absorb the powers of $s|v|$ in the
exponentials, gaining $s^{-1}$ for each derivative. The triangle
inequality reserves $e^{-s|v|/4}$ and integrating the remaining
$D$ convolution variables gains $s^{-D}$.

Let $v_2,v_3$ be the last two oriented log differences, $V=|v_2|+|v_3|$
and $F_0(s)=k_{\beta_2}(s,v_2)k_{\beta_3}(s,v_3)$. By the
Gegenbauer recurrence, one diagonal multiplication after taking
out its radial product sends $F_m$ to
$$
\begin{aligned}
 F_{m+1}(s)={}&(2\cosh(v_2+v_3)-2)F_m(s)\\
 &-[F_m(s+1)-2F_m(s)+F_m(s-1)]\\
 &-\lambda[F_m(s+1)-F_m(s-1)]/s .
\end{aligned}
$$
For each fixed $m,a$ and some $c_m>0$,
$$
 |\partial_s^a F_m(s)|\le
 C_{m,a}s^{-2-2(D_2+D_3)-2m-a}e^{-c_m s V}.
$$
The case $m=0$ follows by the product rule. In the induction step,
$V^2 e^V$ from the first line costs at most $C/s^2$ on spending
half the exponential decay. Integrate the second derivative against
the triangular weight on $[-1,1]$ in the second line. In the third
line, if $b$ derivatives hit $1/s$, the bound gains $s^{-1-b}$
and the difference uses the derivative of order $a-b+1$. Each
term gains the two required powers, with bounded shifts absorbed
by decreasing the common rate $c_{m+1}$.

Multiplying by the first two eigenvalues, the multiplicity of
degree 13 and integrating over three free log radii now gives
the absolute grouped bound
$$
 C s^{13-4-2\sum_iD_i-2H-3}=C s^{6-2(7-r)}.
$$
Here $\sum D_i+H=7-r\ge5$. The fixed radial weights are absorbed
by the exponential decay since the rim is connected. The bound
is summable, so the pointwise expansion at distinct radii
integrates to the grouped series. The fourteen doubled cut
margins checked at both extremes of the diagonal shifts are
at least six, which also controls the finitely many small degrees.

## Integer poles and exact values

Use the [radial residue formula](mixed_wheel.md#radial-sums-with-two-pole-lattices)
with the four diagonal moves there. For these integer spokes the
radial nodes after subtraction of a common origin and division
by two are integers. The maximal left-minus-right gap is five,
strictly less than the first evaluation point $13/2$.
The [receipt](integer_wheel.json) records all 114 wheels.
For each, the rational function including multiplicity is even,
of degree at most $-2$, and has only integer poles of orders
at most seven. Sum the partial fractions over $s=13/2+n$.
The odd orders cancel in opposite pairs with a common cutoff.
The finite lower-end corrections vanish in total, as verified
by rational arithmetic in each row. Equivalently, the
multiplicity vanishes at all six omitted positive half-integers
and the other factors have only integer poles. The remaining
sums are $(2^a-1)\zeta(a)$ for $a=2,4,6$. Thus the multiplier
$\pi^{-2}$ leaves exactly the span of $1,\pi^2,\pi^4$.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B integer_wheel.py | cmp - integer_wheel.json
~~~

[Independent chamber check](../../../../notes/reviews/2026-12-14-integer-wheel.md)
