# The full signed period of the symmetric disk is negative

In the [one-corner normalization](disk_map.md) the single disk
of class 2135 satisfies
$$
                 \boxed{-10^{13} T[1153]>1942.}
$$
This includes all seventeen projective integrations. Both signs
occur even after [six of them](lift64.md#six-integrations-and-strict-signs).
Here we use a different order of integration, exploit inequalities
between moments, and estimate the remaining terms on a network
with just four vertices. This result concerns one contribution
to $T_6(1)$.

## Three angular averages

Use the [three-centre formula](lift64.md#three-centres), including
its vertex labels and orientations. The unordered pairs are
$01,12,02$. On each ordered pair $(i,j)$ from that calculation
put
$$
 y=r_1+r_2,\quad t=y^2,\quad \theta_{ij}=r_1/y,\quad
 \theta_{ji}=1-\theta_{ij},\quad P_{ij}=y r_4,\quad P_{ji}=y r_3.
$$
Use $t_{ij}=t_{ji}=t$ locally. These variables give
$$
 B_{ij}=P_{ij}\theta_{ji},\quad w_{ij}=P_{ij}\theta_{ij},\quad
 z_{ij}=t\theta_{ij}\theta_{ji},\qquad
 B_{ii}=m_i+\sum_{j\ne i}P_{ij}\theta_{ij},
$$
where $m_i$ is the original direct length from $u_i$ to corner $i$.
All $m,P,h$ are positive and otherwise unrestricted. For each pair
put $s=P_{ij}+P_{ji}$, $\ell=P_{ij}P_{ji}/h_{ij}$. Then
$$
      0<\theta_{ij}<1,\qquad t>\ell,\qquad
      S=\frac{t+s}{\sqrt t}.
$$
The absolute Jacobian taking
$dB_{ij}\,dB_{ji}\,d\log z_{ij}\,d\log w_{ij}$
to $dP_{ij}\,dP_{ji}\,dt/t\,d\theta_{ij}$ is one.
Indeed at fixed $B_{ij}$ the derivative of $\log w_{ij}$
in $\theta_{ij}$ is $1/(\theta_{ij}\theta_{ji})$, cancelling
the factor from the two off-diagonal entries of $B$.
The diagonal translations then cost nothing.

The effective matrix is the grounded Laplacian on the complete
graph with vertices $0,1,2,*$, with lengths used as conductances
$$
              A_i=m_i+\sum_{j\ne i}P_{ij}
                \ \text{to }*,\qquad h_{ij}\ \text{between }i,j.
$$
Thus $\delta$ is the sum of sixteen tree monomials of degree three.
Use radial volume on $m,P,h$ and include $dt/t$ on the three
pairs. This is valid, for instance, by fixing $h_{02}=1$.

The numerator from (2) of the [reconstruction](lift64.md) is now
$$
 C+D P_{10}\theta_{10}+t_{12}
     \left(E\theta_{12}^2+F\theta_{12}\theta_{21}\right)
       +G P_{12}\theta_{12}.
$$
Use the displayed substitutions also inside the five polynomials.
Integrate each $\theta$ monomial by
$\mathrm B(l+1,r+1)=l!r!/(l+r+1)!$ for the two powers $l,r$.
Write the result as $(V_0+t_{12}V_1)/2520^3$. The two integer
polynomials have degrees 15 and 14 and contain 819069 and 606721
terms respectively. The [angular calculation](mass64.py) checks
the divisibilities and uses the exact lifted coefficients.

## Two kernels

For $j=0,1$ write
$$
 J_j=\int_\ell^\infty \frac{t^{1/2+j}\,dt}{(t+s)^3}
   =s^{j-3/2} F_j(\ell/s),\qquad
 F_j(x)=\int_x^\infty\frac{v^{1/2+j}\,dv}{(1+v)^3}.
$$
Integration of the derivative of $t^{3/2}/(t+s)^2$ gives
$$
 J_1=3sJ_0+R,\qquad R=\frac{2\ell^{3/2}}{(\ell+s)^2}.
$$
Consequently we have two integrals with common factor
$1/(8\pi^3\,2520^3\,\delta^{15/2})$.

| Index | Polynomial | Pair kernels in order $01,12,02$ | Symmetry allowed |
|---:|---|---|---|
| 0 | $V_0+3(P_{12}+P_{21})V_1$ | $J_0,J_0,J_0$ | all three labels |
| 1 | $V_1$ | $J_0,R,J_0$ | exchange 1 with 2 |

Each individual monomial integral is finite. Before the three
$t$ integrations the common positive weight is
$\delta^{-15/2}\prod (t+s)^{-3}t^{3/2}$ against the indicated
measures. The signed polynomial is absolutely integrable against
it by [absolute convergence](../planar/triangle/disk_marginal.md#full-length-convention-and-convergence)
and the angular integrations. Dilate $m,h,t$ independently by
factors in $(1,2)$ and $P$ by factors in $(1/2,1)$. These maps
carry the cone into itself. Leave one $h$ fixed for the section.
The weight and measure change by bounded ratios. Polynomial
interpolation in the dilations therefore gives absolute
integrability of every monomial separately, since homogeneity
restores the exponent of the fixed variable. The split into
$3sJ_0$ and $R$ preserves this property by positivity.

## Exact exchanges of monomials

Collect terms in each symmetry orbit by summing coefficients.
With $e$ the twelve exponents in order
$$
       m_0,m_1,m_2,P_{01},P_{02},P_{10},P_{12},P_{20},P_{21},
           h_{01},h_{12},h_{02},
$$
write $I(e)$ for the integral of that monomial including the
kernels and $\delta^{-15/2}$ divided by $\prod e_i!$. Thus each
integer coefficient is first multiplied by this factorial product.
We bound the signed sum **above** by two sets of exchanges.
In subscripts of $e$, variables denote slots. In a change of
$e$, $+h$ means adding one to the slot for $h$.

For any slot $x=P_{ij}$ the logarithmic derivative of its
pair kernel in $x$ lies between $-3/2$ and 0 for $J_0$, and
between $-1/2$ and $3/2$ for $R$. Indeed
$0\le-z F_0'(z)/F_0(z)\le 3/2$ follows by putting $v=zu$
in the integral. Thus the negative logarithmic derivative
of $J_0$ is a convex combination of $3/2$ and this quantity
with weights $P_{ij}/s,P_{ji}/s$. The derivative for $R$
is $3/2-2(\ell+P_{ij})/(\ell+s)$. Put
$$
   d_x=0\quad\text{for }m_i\text{ or }J_0,\qquad
   d_x=3/2\quad\text{for a slot of }R .
$$

First take an edge $h=h_{ij}$ carrying $J_0$ and choose
one slot $x$ of positive exponent in row $i$, among
$m_i,P_{ij},P_{ik}$. Choose $y$ similarly in row $j$. Then
$$
 I(e)\le(1+d_x/e_x) I(e+h-x)
            +(1+d_y/e_y) I(e+h-y).                              \tag{1}
$$
To prove it let $\mathcal R_{ab}$ denote effective resistance
on the four vertices. This equals the derivative of $\log\delta$
in the conductance by the determinant lemma. In particular
$\mathcal R_{ij}\le \mathcal R_{i*}+\mathcal R_{j*}$ by
nonnegativity of the grounded inverse. Integrating by parts
in $h$ gives, in the original monomial measure,
$$
          e_h+1\ \le\ (15/2) h\,\mathcal R_{ij}
$$
after integration, because $J_0$ is increasing in $h$.
Integrating by parts in $x$ with multiplier $h$ bounds the
integrated $(15/2)h\mathcal R_{i*}$ above by the integrated
$(e_x+d_x) h/x$. Likewise in $y$. Restoring the factorials
gives (1).

Second, moving a unit of exponent from $x=P_{ij}$ to $m_i$
costs the factor $1+d_x/e_x$ in an upper estimate for $I(e)$.
Moving from $m_i$ into $x$ with **new** exponent $k$ costs
$2k/(2k-3)$ for $J_0$ with $k\ge2$, and $2k/(2k-1)$ for $R$
with $k\ge1$. Indeed fix $m_i+x$ and integrate the derivative
in $x$ of $x^k m_i^{l+1}$ times the pair kernel. After division
by the factorials this gives the stated rules by the two
bounds on the logarithmic derivative. Perform all decreases
of $P$ before all increases within each row. This realizes
any allowed change at fixed row totals and fixed $h$ exponents.

In (1) the replay uses only finite source and destination
integrals. One may fix a different $h$ for section and insert
a smooth cutoff in the relevant logarithmic variable, equal
to one for $|\log t|\le N$ and zero for $|\log t|\ge2N$ with
derivative in log coordinate bounded by $2/N$. The error
is bounded by these same integrals times $2/N$. For the
second rule the one-dimensional boundary terms vanish at
fixed other variables by $k\ge1,l+1\ge1$ and boundedness of
the kernel at the two endpoints with the partner fixed.
Apply the resulting nonnegative comparisons starting from
the finite right end of the chain.

The [integer replay](mass64.py) uses (1) to cancel positive
coefficients against available negative ones. Next it matches
remaining terms with common row totals and common three $h$
exponents. The amounts consumed from the negative coefficients
are rounded **up**, by exact rational arithmetic. The resulting
upper bound has the following counts in the [receipt](mass64.json).

| Index | Orbit terms | Positive before | Edge exchanges | Row exchanges | Positive after | Negative after |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 251334 | 14493 | 11432 | 12526 | 2849 | 224374 |
| 1 | 303661 | 11319 | 6369 | 33860 | 2361 | 271565 |

The rest of this proof estimates all 5210 positive terms
from above, and all 224374 negative terms of index zero in
magnitude from below. The negative terms of index one can
be dropped.

## Upper bound on positive monomials

Replace $R$ by $J_1$. On a pair carrying $J_j$ put
$\sigma=3/2-j$ and choose $u_{ij},u_{ji},\nu>0$ with sum
$\sigma$. Write $x=P_{ij},y=P_{ji}$ temporarily. Then
$$
 J_j\le C_j(\nu) h_{ij}^{\nu}
     x^{u_{ij}-\sigma}y^{u_{ji}-\sigma}\,
       \frac{x^{u_{ji}}y^{u_{ij}}}{(x+y)^{u_{ji}+u_{ij}}},
 \qquad C_j(\nu)=\sup_{z>0} z^\nu F_j(z).                     \tag{2}
$$
The reversal of the $u$ indices on the last factor makes
this immediate by substitution. We use
$$
 F_0(z)=\tfrac14\arctan(1/\sqrt z)
        +\frac{\sqrt z(1-z)}{4(1+z)^2},\quad
 F_1(z)=3F_0(z)+\frac{2 z^{3/2}}{(1+z)^2}.
$$
The function $-zF_j'(z)/F_j(z)$ increases strictly from zero
to $\sigma$. Its reciprocal is
$\int_1^\infty v^{1/2+j}[(1+z)/(1+zv)]^3\,dv$ by direct scaling.
Bracket the point where the logarithmic derivative equals
$\nu$, using strict comparisons at rational $z_-<z_+$. Then
$C_j(\nu)\le z_+^\nu F_j(z_-)$.

### Two bounds on the angular factor

At fixed $A_i$ put
$(m_i,P_{ij},P_{ik})=A_i(1-a-b,a,b)$ in each row. Include
the ordinary Jacobian $A_i^2$ and use $d\log A_i$ for the
remaining variable. Write
$$
 r_i=e_{m_i}+1,\qquad
 t_{ij}=e_{P_{ij}}+1+u_{ij}-\sigma_{ij},\qquad
 \alpha_i=r_i+t_{ij}+t_{ik},\qquad
 \alpha_{ij}=e_{h_{ij}}+1+\nu_{ij}.                            \tag{3}
$$
All are checked positive. The angular integral is over the
three simplexes with row weights
$(1-a-b)^{r_i-1}a^{t_{ij}-1}b^{t_{ik}-1}\,da\,db$, multiplied
by the three final factors of (2). Denote the beta integral
of any number of positive arguments by
$\mathrm B(v)=\prod\Gamma(v_l)/\Gamma(\sum v_l)$.

First use the row probability laws, retaining their normalization
$\prod_i\mathrm B(r_i,t_{ij},t_{ik})$. Write the last factor
of (2) as $D(\log x-\log y)$ where
$$
 D(w)=\frac{\exp(cw)}{(1+\exp w)^{c+d}},\qquad
 c=u_{ji},\qquad d=u_{ij}.
$$
By Cauchy–Schwarz the expectation of the product of the three
pair factors is bounded by the product of their $L^2$ norms.
Indeed condition on rows one and two, apply Cauchy–Schwarz on
the third and then once more on the remaining product measure.
The marginal density of $\log a$ has $L^2$ norm
$$
 N_{ij}=\frac{\mathrm B(2t_{ij},2(\alpha_i-t_{ij})-1)^{1/2}}
                 {\mathrm B(t_{ij},\alpha_i-t_{ij})}.
$$
The density of $\log x-\log y$ is therefore bounded by
$N_{ij}N_{ji}$ by convolution and Cauchy–Schwarz, uniformly
under translation by $\log A_i-\log A_j$. For this pair use
the smaller of the following two bounds on its norm,
$$
      \frac{c^c d^d}{(c+d)^{c+d}},\qquad
          \left(\mathrm B(2c,2d) N_{ij} N_{ji}\right)^{1/2},
$$
from the maximum of $D$ and the integral of $D^2$ respectively.

For a second bound work directly in $\log a,\log b$ without
normalizing. The row density, extended by zero, now has
$L^2$ norm $\mathrm B(2r_i-1,2t_{ij},2t_{ik})^{1/2}$.
Each $D$ has integral $\mathrm B(c,d)$ over its log difference.
Change the six log coordinates to the three differences and
one endpoint per pair, with unit Jacobian. At fixed differences
the three row kernels form a triangle on the remaining three
variables. Their product has integral bounded by the product
of their $L^2$ norms by the same two Cauchy–Schwarz inequalities.
Integration of the differences proves the alternative bound
$$
      \prod_i \mathrm B(2r_i-1,2t_{ij},2t_{ik})^{1/2}
        \prod_{\{i,j\}}\mathrm B(u_{ji},u_{ij}).
$$
Use the smaller of the two full angular bounds. This sharpens
the estimate particularly when several $P$ exponents vanish.

### Four-vertex integral

It remains to integrate
$\prod_i A_i^{\alpha_i}\prod h_{ij}^{\alpha_{ij}}/\delta^{15/2}$
in projective logarithmic volume. Use the
[sequential Hölder proof](holder.md#sequential-hölder-inequality)
on the sixteen trees with $q=15/2$. Its hypotheses are checked
for each positive term. In detail the probability of each
tree has denominator $15\cdot2^{34}$ and the marginal probabilities
of the six bits are exactly $\alpha/q$. All masses are positive.
At each of the first five steps, for each branching prefix with
child masses $u,v$, put $\lambda$ proportional to $uv/(u+v)$
and normalize over the branching prefixes to sum to one.
The bound is the product of the **exact** factors
$\mathrm B(qu/\lambda,qv/\lambda)^\lambda$. This follows
already before the Stirling estimate in the cited calculation.

Multiply the resulting bound by the angular factor, the three
$C_j$ bounds from (2) and the remaining positive coefficient
divided by $\prod e_i!$. Restore $1/(8\pi^3\,2520^3)$.

## Lower bound on negative monomials

All three pairs now carry $J_0$. With $\gamma=18/25$,
$$
                J_0\ \ge\ \frac{\pi/8}{(s+\gamma\ell)^{3/2}}.
                                                                    \tag{4}
$$
Indeed $F_0(z)-(\pi/8)(1+\gamma z)^{-3/2}$ vanishes at zero
and tends to zero at infinity. Its derivative has the sign
of $3\pi\gamma/16-\sqrt z(1+\gamma z)^{5/2}/(1+z)^3$.
The subtracted term increases then decreases, by the sign
of $1+(6\gamma-5)z$ in its logarithmic derivative, and tends
to $\gamma^{5/2}>3\pi\gamma/16$. Thus the difference is positive
in the interior.

In (3) now set $t_{ij}=e_{P_{ij}}+1$ and
$\alpha_{ij}=e_{h_{ij}}+1$, leaving $r_i=e_{m_i}+1$.
Group by the six $\alpha$'s and the six truth values
$5t_{ij}\ge\alpha_i$. These tests only choose smaller groups
for Jensen's inequality. Within one group let $w_e$ be the
remaining positive integer magnitude in the factorial convention,
and $w=\sum_e w_e$. At fixed $A,h$ take the mixture with weights
$w_e/w$ of the independent normalized row Dirichlet laws with
parameters $(r_i,t_{ij},t_{ik})$. The row beta factors cancel
the nine row factorials. The common coefficient from the group
is $w/\prod_l(\alpha_l-1)!$ with all six indices included.
For each pair form
$$
 Q_{ij}=
 A_i\,\mathbb E_e(t_{ij}/\alpha_i)
 +A_j\,\mathbb E_e(t_{ji}/\alpha_j)
 +\gamma\frac{A_i A_j}{h_{ij}}\,
          \mathbb E_e\left(\frac{t_{ij}t_{ji}}{\alpha_i\alpha_j}\right).
$$
These are the means of $s+\gamma\ell$ by independence of the
rows at fixed $e$. The product of the three negative powers
in (4) is a convex function of its three positive arguments
since its logarithm is convex. Jensen gives the lower integrand
$$
      \frac{\prod_i A_i^{\alpha_i}\prod h_{ij}^{\alpha_{ij}}}
           {\delta^{15/2}\prod Q_{ij}^{3/2}}
$$
in projective logarithmic volume. The factor $(\pi/8)^3$
combines with the original $1/(8\pi^3)$ to give $1/4096$.

Use $h_{02}=1$ and write $X$ for the five other logarithms.
Thus the denominator is a product of four powers
$Z_l(X)^{q_l}$, where each $Z_l(X)=\sum_r c_{lr}\exp(r^t X)$
has positive coefficients, and $q_l$ are $15/2,3/2,3/2,3/2$.
For a trial Gaussian with mean $x$ and covariance $B B^t$
with lower triangular $B$ of positive diagonal, choose four
arbitrary vectors $d_l$. A lower bound for this integral is
$$
 (2\pi e)^{5/2}\det B\,\exp(\alpha^t x)
   \prod_l\left[
      \sum_r c_{lr}\exp\left(r^t x+
               \frac12\|B^t(r-d_l)\|^2\right)\right]^{-q_l}.
$$
Here $e$ in $2\pi e$ is the exponential constant and $\alpha$
omits the fixed slot. Apply concavity to the logarithm of
the integral written using the trial density, as in the
[Gaussian calculation](gaussian.md#trial-measures). Then apply
it separately to each $Z_l(X)\exp(-d_l^t(X-x))$. This centering
does not change the expected logarithm. Evaluating its mean
by the Gaussian exponential moment gives exactly the bracket.

## Certified comparison

The [trial search](trials64.py) uses Newton iteration to propose
exponents, tree weights and Gaussian parameters. A recurrence
over subsets proposes orders for Hölder. No accuracy assumption
on those computations is used. The [verifier](signed64.py)
takes exponents $u$ of denominator $2^{16}$ and Gaussian
parameters of denominator $2^{14}$. It checks positivity,
the strict brackets for (2), the tree law and the Gaussian
diagonal. In the Gaussian matrix products each integer entry
of the factors has magnitude less than $2^{21}$ by the
parameter checks, so five products fit signed 64 bits. The
squared norms use arbitrary precision. The tree mass sums
are at most $15\cdot2^{34}$. In the angular calculation the
twelve exponents are packed with four bits each, each absolute
coefficient sum is below $2^{59}$ before combining with
multiplicities $1,3,3$, and all factorial products are at
most $15!$. The exchanges use arbitrary precision integers
and fractions. Transcendental comparisons and sums use
112-bit Arb intervals with outward rounding at the end.

| Calculation | Bound in units of $10^{-13}$ |
|---|---:|
| Positive terms of index zero | $<6078$ |
| Positive terms of index one | $<933$ |
| Negative magnitude of index zero in 3775 groups | $>8953$ |

The [verified difference](signed64.json) is $8953-6078-933=1942$.
A full replay uses NumPy, SciPy, python-flint and the dependencies
of the [lift](lift64.md). The first command reconstructs both
polynomials, checks the [mass receipt](mass64.json), and computes
all bounds. The second prints the separate mass receipt. Both take
an optional existing directory as argument for reusable checkpoints.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 signed64.py | diff -u signed64.json -
OPENBLAS_NUM_THREADS=1 python3 mass64.py | diff -u mass64.json -
~~~
