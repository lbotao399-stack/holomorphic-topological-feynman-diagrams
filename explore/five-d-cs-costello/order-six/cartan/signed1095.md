# Full signed integrals of the two changing disks in class 1095

Use [the two-star reduction and path transfers](mass1095.md).
After the transfers we bound every remaining positive term
above, and the magnitude of the negative terms below.
All bounds include the original normalization $1/(8\pi^3)$.
This resolves the individual periods of two disks whose
densities take [both signs](signs.md). The other four members
of their class have [strict signs before integration](terminal.md).

## Upper bounds

We give the changes from the
[three-pair estimates](signed64.md#upper-bound-on-positive-monomials).
Use $J_1$ in place of $R$ in an upper bound since $3sJ_0>0$.
For each of the two pairs use (2) of that proof, with separate
positive exponents $u_{ij},u_{ji},\nu$ summing to $3/2$ for
$J_0$ and $1/2$ for $J_1$. The two stationary points are each
bracketed by strict inequalities. The three rows now have
slots
$$
          (m_0,P_{02}),\qquad(m_1,P_{12}),\qquad
                          (m_2,P_{20},P_{21}).
$$
Their shapes are as in (3) there. The shape of $A_i$ is
the sum in row $i$. The four extra conductances $c$ have
shapes one plus their monomial exponents.

Use both angular estimates from that calculation, omitting
absent slots in every beta function. In the first, one
Cauchy–Schwarz inequality under the independent row laws
separates the two pair factors. For the second, fix both
log differences. The endpoint densities each depend on
one remaining log coordinate and the middle density on
both. Cauchy–Schwarz on those two coordinates bounds the
integral of the product by the three $L^2$ norms multiplied
together, uniformly in the translations. This is the
two-pair form of the second estimate.

For each term the nine resulting exponents $\alpha$ determine
the marginals $2\alpha/15$ of a law on the 75 grounded trees
of the [reduced graph](mass1095.md#the-denominator-and-kernels).
The verifier corrects the proposed probabilities to positive
rational numbers of denominator $15\cdot2^{43}$ with exactly
those marginals. Apply the
[sequential Hölder inequality](holder.md#sequential-hölder-inequality)
on the first eight of the nine coordinates in the proposed order.
As in [the four-vertex case](signed64.md#four-vertex-integral),
at each step take the product over branching prefixes of
$$
  \mathrm B\left(\frac{15u}{2\lambda},\frac{15v}{2\lambda}\right)^\lambda,
  \qquad \lambda=\frac{uv/(u+v)}{\sum uv/(u+v)},
$$
where $u,v$ are the two child probabilities and the sum in
the denominator runs over the branching prefixes of this step.
Multiply the full bound by the remaining positive integer
coefficient divided by $8\pi^3\,2520^3$.

## Lower bounds for both indices

For each $J_0$ use the [one-sided bound](signed64.md#lower-bound-on-negative-monomials)
$$
 J_0\ge\frac{\pi/8}{(s+(18/25)\ell)^{3/2}}.
$$
For index one, pair $12$ carries
$$
        R=\frac{2(P_{12} P_{21}/h_{12})^{3/2}}{(s+\ell)^2}.
$$
Initialize each shape at one plus the corresponding exponent.
For index one add $3/2$ to each of the shapes of $P_{12},P_{21}$
and subtract $3/2$ from that of $h_{12}$. Thus the latter shape
can be negative. This variable enters only in the integral
in logarithmic coordinates below. All within-row shapes are
positive. Denote the three row sums by $\alpha_0,\alpha_1,\alpha_2$,
the shape of $P_{ij}$ by $t_{ij}$, and the full list of row sums
and shapes of $h,c$ by $\alpha$.

Group negative coefficients by their nine $\alpha$ entries.
For index zero refine these groups by the four tests
$5t_{ij}\ge\alpha_i$. Multiply the absolute coefficient of each
monomial by the seven gamma factors of its within-row shapes,
calling the result $w_e$. At fixed $A,h,c$ use the normalized
row laws with mixture weights $w_e/\sum w_e$. The product of the
two negative powers is log convex, hence convex in its two
positive arguments. Jensen's inequality bounds the mean
below by using the following means of the arguments,
$$
 Q_{ij}= A_i\mathbb E_e\frac{t_{ij}}{\alpha_i}
        +A_j\mathbb E_e\frac{t_{ji}}{\alpha_j}
        +\gamma\frac{A_i A_j}{h_{ij}}\mathbb E_e
              \frac{t_{ij}t_{ji}}{\alpha_i\alpha_j}.
$$
Here $\gamma=18/25$ on $J_0$ and $\gamma=1$ on $R$.
The reciprocal powers are $3/2$ on $J_0$ and 2 on $R$.
**Both** means use the increased row sum $\alpha_2$ at index one.
The common coefficient of the group, with all constants, is
$$
 \frac{\sum w_e}{2520^3\,\Gamma(\alpha_0)\Gamma(\alpha_1)
                               \Gamma(\alpha_2)}
 \begin{cases}
       1/(512\pi)&\text{index zero},\\
       1/(32\pi^2)&\text{index one}.
 \end{cases}
$$
For index one the two shifted numerator factors with original
powers $n$ are stored as
$$
      4^{18}\Gamma(n+5/2)/\sqrt\pi
         =4^{16-n}(2n+4)!/(n+2)! .
$$
All such $n$ are below 16. The two factors $\sqrt\pi$
cancel against those from the shifted row sums, leaving only
the divisor $4^{36}$ and rational gamma quotients.

Choose $c_*=1$. In the eight free logarithms use the
[Gaussian lower bound](signed64.md#lower-bound-on-negative-monomials)
with three exponential sums $\Delta,Q_{02},Q_{12}$, with 75,
3 and 3 terms. In detail let $Z_l(X)=\sum_r c_{lr}\exp(r^t X)$
list the sums, and $q_l$ their positive powers in the denominator.
The integral of $\exp(\alpha^t X)/\prod_l Z_l(X)^{q_l}$
against $d^8X$ is bounded below by
$$
 (2\pi e)^4 \det B\,\exp(\alpha^t x)
       \prod_l\left[\sum_r c_{lr}\exp\left(r^t x+
              \tfrac12\|B^t(r-d_l)\|^2\right)\right]^{-q_l}.
$$
Here $\alpha$ omits $c_*$, $B$ is lower triangular with positive
diagonal, and $x,d_l$ are arbitrary vectors. This applies Jensen
first with the Gaussian of mean $x$ and covariance $B B^t$ and
then to each $Z_l(X)\exp(-d_l^t(X-x))$. The numerator contributes
just $\alpha^t x$ to the logarithm, with no sign restriction
on its exponents.

## Checks

The [trial search](trials1095.py) and [order selection](trials1095.cpp)
supply only proposals. The [verifier](signed1095.py) rounds each
$u$ to denominator $2^{16}$ and Gaussian parameters to $2^{14}$.
All positivity and stationary-point tests are repeated after
rounding. The order is checked to be a permutation. Tree mass
sums are at most $15\cdot2^{43}$. Each integer Gaussian matrix
product has eight summands with factors of magnitude below
$2^{21}$, so fits signed 64 bits. Other coefficient arithmetic
and squared norms use arbitrary precision integers. Arb works
at 112 bits, with outward rounding to integer bounds in units
of $10^{-13}$ at the end.

## Full periods

The [interval receipt](signed1095.json) gives these bounds.
Both columns of period bounds use units of $10^{-13}$.

| Disk | Index | Negative groups | Positive upper | Negative magnitude lower |
|---:|---:|---:|---:|---:|
| 1333 | 0 | 161699 | 3958 | 7265 |
| 1333 | 1 | 57487 | 1417 | 1251 |
| 1783 | 0 | 149725 | 10039 | 11814 |
| 1783 | 1 | 58356 | 1412 | 2617 |

Consequently the [original periods](disk_map.md), including
all seventeen projective integrations, satisfy
$$
\begin{aligned}
 -10^{13}T[1333]&>7265+1251-3958-1417=3141,\\
 -10^{13}T[1783]&>11814+2617-10039-1412=2980.
\end{aligned}
$$

Run with NumPy, SciPy, python-flint and the
[transfer dependencies](mass1095.md#integer-replay).
An optional existing checkpoint directory after the script
name enables reuse of the verified coefficient streams.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 signed1095.py | diff -u signed1095.json -
~~~

For reuse the verifier offers a separate upper bound on the second
pair at index one via `exact_R=True`. The results above use the
default throughout. In that option put $z=\ell/s$, $D=u_{12}+u_{21}$
and $A=2-D$. With $0<D<2$ and $\nu=1/2-D$,
$$
       z^\nu s^{1/2}R=\frac{2z^A}{(1+z)^2}
                \le \frac{A^A D^D}{2}
$$
by the stationary point $z=A/D$. Thus the previous pair factor
applies with this last constant even for negative $\nu$, provided
the row shapes and the $h$ shape are positive as checked.
