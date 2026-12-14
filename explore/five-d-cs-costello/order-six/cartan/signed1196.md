# The two pentagon periods by changes of density

Use the [two-pair reduction and transfers](mass1196.md).
For the positive terms use the [nine-edge upper bound](signed1095.md#upper-bounds),
taking its direct $R$ option for index one. This permits a negative
exponent $\nu$ of the lower endpoint for the second pair, and still
gives positive shapes for the resulting tree calculation.

For the negative terms, two changes in the
[preceding lower bound](signed1095.md#lower-bounds-for-both-indices)
improve the estimate. The first changes all three angular probability
laws. The second works on the remaining eight logarithms and applies
also to other integrals of powers of exponential sums.

## Angular density

Use the original shapes $t$ of each row from the preceding lower
bound, including the two shifts by $3/2$ at index one. Thus the
base weight of a row is the beta integral
$\mathrm B(t)=\prod_i\Gamma(t_i)/\Gamma(\sum_i t_i)$,
and the normalized density on fractions $a_i>0$ with $\sum a_i=1$
is $p_t(a)=\prod_i a_i^{t_i-1}/\mathrm B(t)$.
Keep the shape of the direct $m$ slot fixed, changing each $P$ slot to
$$
                  v_i=t_i-\frac{t_i}{t_i+3/2}.
$$
All new shapes are positive. The exponents of the row totals remain
**unchanged**. Only the law at fixed totals is altered.

On a row use the price
$$
 L(t,v)=\exp\!\left(
  \log\frac{\mathrm B(v)}{\mathrm B(t)}
    +\sum_i(t_i-v_i)\left(\psi(v_i)-\psi\left(\sum_i v_i\right)\right)
               \right),\qquad \psi=(\log\Gamma)' .
$$
This is the exponential of the mean of $\log(p_t/p_v)$ under $p_v$,
by differentiating the beta integral. It lies in $(0,1]$ by Jensen.

For a fixed monomial and fixed totals let $Q_l>0$ be the two
denominators $s+\gamma\ell$ from the preceding lower bound and $q_l$
their powers. Thus $\gamma=18/25$, $q_l=3/2$ on each $J_0$, and
$\gamma=1$, $q_l=2$ on $R$ after extracting the shifted powers.
Use products over the three independent rows for both probability
laws. Taking the logarithm inside the expectation and then using
concavity of the logarithm on each denominator gives
$$
 \mathbb E_t\prod_l Q_l^{-q_l}\ \ge     \prod_{\text{rows}} L(t,v)
                \prod_l (\mathbb E_v Q_l)^{-q_l}.              \tag{1}
$$
Indeed the same expectation on the left uses the density ratio
$\prod p_t/p_v$ under the new law. The mean of a slot fraction is
now $v_i/\sum v_i$. The mixed term uses a product of means from
two different rows.

For each monomial multiply the original weight (including its
gamma factors) by the product of row prices. Within each group
use these weights to average the two updated denominators.
This again gives a lower bound by convexity of the product of
negative powers. The group keys are the nine original total
exponents and four binary tests $5t_i\ge\alpha_r$ on the slot
shapes and their row sums **before** the half-integer shifts.
These tests only subdivide otherwise common groups.

## A bound on the logarithmic integral

Suppose $Z_l(X)=\sum_r c_{lr}\exp(r^t X)$ with $c_{lr}>0$ and let
$q=\sum_l q_l$ for $q_l>0$. On $\mathbb R^n$ consider
$$
            F(X)=\frac{\exp(\alpha^t X)}{\prod_l Z_l(X)^{q_l}} .
$$
Choose any location $x$, invertible $B$ and vectors $d_l$.
Write
$$
 S_l=\sum_r c_{lr}\exp\!\left(r^t x+
                           \tfrac12\|B^t(r-d_l)\|^2\right).
$$
Then
$$
 \int F(X)\,dX\ \ge (2\pi)^{n/2}|\det B|\left(1+\frac1q\right)^{n(q+1)/2}
       \exp(\alpha^t x)\prod_l S_l^{-q_l}.                       \tag{2}
$$
To see this set $Y=B^{-1}(X-x)$ and
$G_l=Z_l(X)\exp(-d_l^t(X-x)-\|Y\|^2/2)$.
The integral of $G_l$ is $(2\pi)^{n/2}|\det B|S_l$.
By Hölder,
$$
 \int F\ \ge \frac{\left(\int F^{1/(q+1)}\prod_l G_l^{q_l/(q+1)}\right)^{q+1}}
      {\prod_l(\int G_l)^{q_l}} .
$$
In the numerator the $Z_l$ cancel. Gaussian integration gives (2)
times the further factor
$$
     \exp\!\left(\frac{\|B^t(\alpha-\sum_l q_l d_l)\|^2}
                            {2q}\right)\ge1 .
$$
Even discarding that factor gives a strict improvement over
the constant $(2\pi e)^{n/2}$, since
$(q+1)\log(1+1/q)>1$ by integration of $1/t$ on $[q,q+1]$.
Here $n=8$ and $q=(21+j)/2$ at index $j$, including the tree
power $15/2$. Thus the exponent of $1+1/q$ is $46+2j$.

## Interval checks

The [replay](signed1196.py) rounds each price in (1) down in
units $2^{-36}$ before averaging. It rounds each new mean times
the original row sum **up** in units $2^{-22}$, or $2^{-23}$
for the two shifted slots. Thus every mixed coefficient is
also rounded in the direction increasing its denominator.
All weighted sums use unrestricted integers. As in the
[earlier check](signed1095.md#checks), the parameters for (2)
are proposed in floating point and checked after dyadic rounding.
The final computations use 112-bit Arb, including the digamma
values used to certify the price floors.

## The periods

In the [receipt](signed1196.json) both bounds are in units of
$10^{-13}$. The group counts refer to the negative part.

| Disk | Index | Groups | Upper on positive part | Lower on magnitude of negative part |
|---:|---:|---:|---:|---:|
| 1151 | 0 | 101305 | 20718 | 28718 |
| 1151 | 1 | 114380 | 4640 | 10370 |
| 1213 | 0 | 106081 | 14200 | 19216 |
| 1213 | 1 | 111615 | 5913 | 5499 |

After summing the two indices these give the strict bounds
$$
 \begin{aligned}
 -10^{13}T[1151]&>28718+10370-20718-4640=13730,\\
 -10^{13}T[1213]&>19216+5499-14200-5913=4602 .
 \end{aligned}
$$
For disk 1213 the second index alone does not settle its sign.
Both complete periods are negative despite the change of sign
before integration. The third disk of the same class, 1082, is
already [strictly negative](signs.md).

The optional argument is a directory containing the
[prime grids and integer transfer tables](mass1196.md).
On an empty directory the replay builds these first.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B signed1196.py | cmp - signed1196.json
~~~
