# Simultaneous bounds on area moments

Here $J(V)$ is the signed integral with insertion $V$, in the
[marked normalization](marked.md). Consider three types of contributions.

* On elementary disk 25 sum its four marks, including the negative one.
* On disk 9 keep mark 3 alone.
* On disk 9 keep mark 4 alone. The same result holds for mark 5.

All results apply after relabelling. In particular disk 9 means the
placement of an octahedron into one face after a single exterior
insertion. The ratios $J(S_2)/J(1)$ use the sum of squares of the
nine face areas. The proof prices **linear combinations** of the
two moments before estimating monomial integrals. This preserves
exact cancellations of opposite signs at a common exponent.

The [integer bounds](angular_affine.json) are as follows. The
first column encloses $10^4 J(S_2)/J(1)$, the next bounds
$10^{12}(J(S_2)-J(1)/12)$ below, and the last bounds
$10^{12}(J(S_2)-207J(1)/200)$ above.

| Marks | Ratio | Lower | Upper |
|---|---:|---:|---:|
| 25, all four | [1756,2327] | 2688578 | −19085150 |
| 9, mark 3 | [1693,3218] | 356122 | −2299803 |
| 9, either 4 or 5 | [1650,3311] | 773539 | −5084974 |

Thus one copy of each placement, including **both** 4 and 5,
gives corrections $4591778$ and $-31554901$ in the indicated
units in the [aggregate comparison](radial_ratio.md).

## Common estimates in eight logarithms

Use the [two polynomial estimate](elementary_four.md#a-product-of-two-tree-polynomials)
also for three polynomials. In logarithms of the first eight positive
variables, the ninth fixed at one, let
$$
 f(X)=\frac{\exp(\alpha^t X)}{\prod_l Z_l(X)^{q_l}},\qquad
 Z_l(X)=\sum_{v\in E_l}\exp(v^t X).
$$
The vectors in $E_l$ are the binary tree exponents without their
last coordinates. The exponent $\alpha$ includes the Jacobian.
Every estimate below includes a positive normalizing constant when
applied in its disk chart.

The direct upper bound is (1) of the cited estimate, retaining
the smallest of twelve choices of edge order for each monomial
separately. For a lower bound choose a mean $b$, a lower triangular
matrix $L$ with positive diagonal, and arbitrary vectors $d_l$.
Write
$$
 T_l=\sum_{v\in E_l}\exp\left(v^tb+
              \tfrac12\|L^t v-d_l\|^2\right),\qquad q=\sum_l q_l.
$$
Use a quadratic Hölder inequality
in the form
$$
 \int f(X)dX\ \ge\
 (2\pi)^4(1+1/q)^{4(q+1)}
 \det(L)\exp(\alpha^tb)\prod_l T_l^{-q_l}.                    \tag{1}
$$
Indeed, with $Y=L^{-1}(X-b)$ use the auxiliary functions
$G_l=Z_l(X)\exp(-d_l^tY-\|Y\|^2/2)$. Their integrals in $X$
are $(2\pi)^4\det(L)T_l$ by completing the square. Apply
Hölder to $f^{1/(q+1)}\prod_lG_l^{q_l/(q+1)}$, in which
all factors $Z_l$ cancel. The Gaussian integral raised to power
$q+1$ and divided by $\prod_l(\int G_l)^{q_l}$ gives the
right side of (1) times
$\exp(\|L^t\alpha-\sum_lq_l d_l\|^2/(2q))\ge1$.

For disk 9 a factor $(1+\delta\gamma)^{-1}$ with $\delta>0$
will sometimes occur. In (1) increase $q$ by one and divide the
result by
$$
         1+\delta\,\mathbb E\,\gamma(b+LN),                 \tag{2}
$$
where $N$ has the standard eight-dimensional normal distribution.
Indeed the additional Hölder factor before taking its integral is
$(1+\delta\gamma(X))\exp(-\|L^{-1}(X-b)\|^2/2)$ with shift zero.
Its polynomial or exponential form is immaterial, as it cancels
in the Hölder numerator. The mean in (2) has the explicit upper
bound in [the harmonic ratio calculation](inside_three.md#estimates-in-eight-logarithms).
The direct upper estimate may omit the additional factor.

## The elementary integrals

Use [the three angular integrations](elementary_four.md#three-angular-integrations).
For each mark take the absolute numerator. With the angular
Jacobians included, write $B$ for its angular integral and $W$ for
that of the same numerator multiplied by $U^2 S_2$. Both use
ordinary homogeneous polynomials. The denominator for the bare
calculation is $2\pi^2 U^{11/2}D_j^2$. For a slope $c$, price
$$
           \frac{W-c\,U^2 B}{2\pi^2 U^{15/2}D_j^2}.
                                                               \tag{3}
$$
The angular denominators are $24^3,60^3$ respectively, so after
each numerator is individually cleared, multipliers $125,8$
bring them to denominator $8\cdot60^3$. The [program](angular_affine.py)
checks coefficientwise that $0\le W\le U^2 B$. This comparison
is only a support and consistency check. Use (1) on positive
coefficients and the direct upper price on negative ones for the
lower bound, reversing these choices for the upper bound.
Reflection reduces the terms as in the earlier calculation.
Apply the bounds separately at marks 3, 4 and 5, with mark 3
counted twice and mark 4 subtracted.

## The three exterior integrations on disk 9

Adopt the notation and the positive projective measure
$$
 \frac{512}{693\cdot40\pi^2 U^5 D^2\sqrt G}\,d\Omega
$$
of [the beta calculation](inside_three.md#a-single-beta-average).
Write $\int$ for integration in this measure. In particular
$S$ denotes the sum of squared areas on just the inner octahedron,
and $\gamma=Y^2/(GD)$. Let $A,B$ be the positive and negative
parts by coefficient of $Y(QD+2PU)$, so $A-B=Y(QD+2PU)$.
Set $C=YQD,\ R=C-A+B$. Each of $C,R,C-A$ has nonnegative
coefficients. At beta parameter $m$ of shapes $1/2,6$, put
$X=1+\gamma m$. The exact signed multiplier is
$$
                    \frac{A-B}{X}+R\frac{X-1}{X^2}.            \tag{4}
$$
For a slope $c$ the mean of $S_2-c$ over the two exterior angles
is
$$
 (1-m)^2 H_c+(1/3-2c)m(1-m)+(r^2+(1-r)^2-c)m^2,\qquad
              H_c=\frac{2+10S}{21}-c.                        \tag{5}
$$
Here $r$ is the share of the first corner in the conductance
sum. We need only $1/2\le r^2+(1-r)^2\le1$.

Let $a,x,y$ be lower bounds for the integrals of
$A/(1+\delta\gamma)$ at $\delta=1/13,3/17,5/17$ respectively.
Let $b,v,w$ be upper bounds for $\int B,\int C,\int R$.
They give $a-b\le J(1)\le v$ by (4), Jensen and the original
form $C/X-R/X^2$. All three beta averages in (5) have integer
masses $56,4,1$ after multiplication by 65. With their respective
normalized weights the mean values of $m$ are $1/17,3/17,5/17$.

The octahedral position numerators are $U$ times the harmonic
coordinates. Thus each face determinant of three such barycentric
rows divided by $U^2$ is $U$ times its area. The script checks
exact division, nonnegative coefficients and total $U$.
Use their squares to form the polynomial $U^2S$. Expand
$$
                      U^2 H_c(A-B)                            \tag{6}
$$
over the common measure with $U^5$ replaced by $U^7$.
Price it with the harmonic factor of (2) at $\delta=1/17$
for lower estimates of positive monomial integrals and with
no harmonic factor for upper estimates. Call the resulting
signed endpoints $l_c,h_c$. These enclose
$$
      \int H_c(A-B)\mathbb E_{1/2,8}(1/X)
$$
by Jensen applied at fixed inner lengths, since
$1/(1+\gamma/17)\le\mathbb E_{1/2,8}(1/X)\le1$.
Here the expectation uses the beta law of shapes indicated by
its subscripts. No sign is assumed on the coefficients of (6).

For $c\le8/49$ every term of (5) is nonnegative by $S\ge1/7$.
Drop the second term of (4). Jensen with the last two beta
weights and the corner bounds give
$$
 65\,J(S_2-c)\ \ge\ 56 l_c
     +4(1/3-2c)(x-b)+(1/2-c)y-(1-c)b .                        \tag{7}
$$
For $c\ge1/6$ estimate instead the negative of (5).
Write $t_+=\max(t,0)$. The lower bound is
$$
 \begin{aligned}
 65\,J(c-S_2)\ \ge\ &-56 h_c+4(2c-1/3)(x-b)\\
 &+(c-1)_+y-(1-c)_+v-(c-1/2)_+ b\\
 &-\frac{56(4/7-c)_++(1-c)_+}{4}\, w .                     \tag{8}
 \end{aligned}
$$
Indeed the last beta term uses $A\le C$ and the corner bounds.
For $R$ use $0\le(X-1)/X^2\le1/4$ and $S\le1$.
This accounts for the last line even at slopes below $4/7$.


## Passing between slopes

Keep direct bounds $l\le J(1)\le h$ with $l>0$. A lower
bound $z$ at slope $t$ gives the lower bound
$z+\min((t-c)l,(t-c)h)$ at slope $c$, and also the ratio bound
$t+\min(z/l,z/h)$. For an upper bound use maxima instead.
Two bounds of the same direction at $t,x$ with opposite
signs $z,y$ also give a homogeneous bound by the convex combination
with respective weights $-y/(z-y),z/(z-y)$. The script takes
the best applicable bounds before rounding.

On disk 25 these rules are applied to each absolute contribution
before restoring the signs. The direct bounds include both
the $U^{11/2}$ and the $U^{15/2}$ evaluations. In addition one
can start at slopes $1/9$ and $1$ with zero lower and upper
bounds respectively by positivity of the areas. On disk 9 we
include the two comparisons at $8/49$ and $4/7$ from the
[radial estimate](radial_ratio.md#sum-over-all-55-marks).
For example the latter costs $(4/7-8/49)b$ in the upper direction,
using the mean under the $1/X$ tilt as there and dropping the
nonpositive $R$ contribution **after averaging**. To see the
last sign directly, the ratio of the second to first moment of
$m$ under the tilt $(X-1)/X^2$ is at most $5/17$ by removing
the decreasing factor $X^{-2}$ in the law with two extra powers
of $m$. This is still less than $17/26$ in the quadratic
$V(m)\le4/7-17m/21+26m^2/21$.

## Directed rounding

Use the [earlier rounding conventions](elementary_four.md#integer-and-interval-checks)
for the upper bounds. A prefix compression stores the nonzero
indices of the two child masks and sums the same integer entries
as the uncompressed matrix product. The twelve fixed orderings
per case are given in full. Their choice affects the strength
of the bounds only.

For (1) use the same [directed tables](../../cartan/holder.py),
with $N=2^{16}$, $B=2^{48}$ in this paragraph. Round $b,L,d_l$
to multiples of $1/s$ with $s=2^{11}$, checking positive diagonal,
lower triangular form and absolute entries at most 32. For the
norm in (1) take $d_l$ **after** multiplication by $L^t$ and round
it directly. The individual $\exp$ arguments in $T_l$ are then
integers over $2s^2$. Each scaled component difference in the norm
is at most $9\cdot2^{16}$, hence its total squared norm plus the
linear term has absolute numerator below $2^{44}$. Multiplication
by either rounding of $N\log_2 e$ therefore fits signed 64 bits.
For the signed products choose the ceiling to price the
denominators and the floor to price the numerator.

For each $T_l$ round the base-two exponents up in units $1/N$,
then subtract their maximum integer part. Use the tabulated upper
powers $P_j\ge B\,2^{j/N}$ for the fractional parts. Divide by
the corresponding integral powers of two with upward rounding.
There are fewer than $4096$ summands and the sum is below
$2^{62}$. Take an upper tabulated logarithm and restore the
common integer part and the factor $1/B$. Round the diagonal
logarithms of $L$ down. Use Arb at 128 bits for the logarithmic
constant and for the correction (2), with the same dyadic $b,L$
used in both estimates. This produces a lower exponent in units
$1/N$. For its fractional part $r/N$, take $B$ if $r=0$ or
$\lfloor2B^2/P_{N-r}\rfloor$ otherwise. The factor two follows
from $2^{r/N}=2/2^{(N-r)/N}$. Finally round each product with
the absolute integer numerator coefficient to units $2^{-130}$
in the appropriate direction using unbounded integers.

In the [receipt](angular_affine.json) each slope list gives the
numerators with denominator 600. The first interval on each
elementary row is the bare interval. The others correspond to
(3). The inside intervals correspond to (6) with the shifted beta
law. The auxiliary intervals for each inside row are ordered
$a,x,y,b,v,w$ as above. For the three shifted entries the upper
endpoint also bounds the unshifted integral. Reproduce with the
optional cache directory of the six [marked grids](marked_four.md).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B angular_affine.py | cmp - angular_affine.json
~~~
