# The spectral threshold of all 25 remaining sixth-order cores

Here we give a second evaluation of the three coefficients in
[the initialized answer](periods.md#1-combined-answer). It uses
rational coefficients at all orders with a vanishing explicit error
at the **undeformed** denominator. Its variable enters a six-by-six
determinant before taking the power, as opposed to the
[scalar expansion](../../../circuit-general/sourced-forests/DERIVATION.md#the-available-gegenbauer-acceleration)
of the cotree polynomial. The change gives a common geometric rate
$11/16$ on the 25 cores. We also determine the true first singularity
on every active core and the sign of its contribution to the assembled
answer, including cancellations among positions and colors.

The [exact thresholds](spectral.json) and truncation indices were
calculated. The high-order truncations themselves are large finite sums.
We have not numerically summed them. The proof below separates the
results about functions from what is known about their values at one.

## 1. Matrix deformation

Use the homogeneous $P_{g,j}$, cotree polynomial $U$, normalization
$F_j$ and rank powers $j=2,4,6$ of [periods.md](periods.md).
Put $q=15/2$. Write $T^B=\prod_{i\in B}T_i$, $x_i=\log T_i$,
with $x_{14}=0$. Divide into closed cones $\mathcal D_B$ on which
$T^B$ is the largest cotree monomial. The overlaps have measure zero.
For the complementary tree $N$ use the cycle matrix $C$ and put
$$
     A=C_B^{-1} C_N,\qquad L_{ij}=A_{ij}\exp((x_j-x_i)/2),
                     \qquad i\in B,\quad j\in N .
$$
The cone is defined by $x_i\ge x_j$ for each $A_{ij}\ne0$.
Indeed one-column exchanges force these inequalities. Every competing
cotree replaces some $I\subset B$ by $J\subset N$ with
$\det A_{I,J}\ne0$, and a nonzero permutation product supplies
the required inequalities in pairs. By the same minors, since the
fundamental cycle matrices are totally unimodular,
$$
     \det(I+sLL^{\mathsf T})
        =\sum_{K\ {\rm cotree}} s^{|K\setminus B|}\,T^K/T^B.       \tag{1}
$$
In fact the square minor in question is a ratio of full cycle minors,
which have magnitude one for cotrees and vanish otherwise by tree
elimination. Define
$$
   I_{g,j}(s)=\sum_B\int_{\mathcal D_B}
       P_{g,j}(T)(T^B)^{-q}\det(I+sLL^{\mathsf T})^{-q}
                                       \prod_{e<14}dT_e .
$$
The branch is positive for positive determinant at real $s\ge0$.
The physical value is
$$
                        c_j=F_j+\pi^{-3}\sum_g I_{g,j}(1).          \tag{2}
$$
At $s=0$ absolute convergence follows from convergence at one since
$1\le U/T^B\le\tau_g=U(\mathbf1)$. This also applies separately to
every collected monomial by [the convergence proof](periods.md#2-rational-construction-of-the-output).

Let $\Lambda_B$ be the largest eigenvalue of $AA^{\mathsf T}$,
and let $\Lambda_g=\max_B\Lambda_B$. On the whole cone the largest
eigenvalue of $LL^{\mathsf T}$ is at most $\Lambda_B$.
To see this, the mask on nonzero entries has the Gram realization
$$
 e^{-|x-y|/2}=\langle\phi_x,\phi_y\rangle,\qquad
 \phi_x(t)=\mathbf1_{t\le x}e^{(t-x)/2}\in L^2(\mathbb R).
$$
Each $\phi_x$ is a unit vector. Send coordinates $z_j$ on $N$ to
$z_j\phi_{x_j}$, and similarly for $B$. If these isometries are
$V,W$, then $L=W^*(A\otimes I)V$. The bound follows and is attained
at the origin. In particular $I_{g,j}$ extends analytically to the
plane slit from $-1/\Lambda_g$ to negative infinity, by factoring
the determinant over its real nonnegative eigenvalues and using the
absolute majorant at zero on compact subsets.

## 2. Rational expansion and error at the physical point

For all 36,480 cotrees the [integer test](spectral.py) gives
$\Lambda_B<28$. Take
$$
        R=704/25,\qquad s=\frac{4r}{R(1-r)^2},
        \qquad r_*=\frac{11}{16},\qquad s(r_*)=1.
$$
The physical partial sums through index $M$ are
$$
 F_j+\pi^{-3}(1-r_*)^{90}
     \sum_g\sum_{k=0}^M a_{g,j,k}\, r_*^k,\qquad
 a_{g,j,k}=[r^k]\,(1-r)^{-90}I_{g,j}(s(r)).                          \tag{3}
$$
For the integrand of $a_{g,j,k}$ replace the determinant to power
$-q$ by the coefficient of $r^k$ in
$$
  \left(\sum_K (4r/R)^{|K\setminus B|}
            (1-r)^{12-2|K\setminus B|}T^K/T^B\right)^{-q}.
$$
The constant term is one. All operations through $k$ are rational.
For a monomial $T^{a-\mathbf1}$ of $P_{g,j}$ and a product of
cotree ratios indexed by a multiset $\mathcal L$, the logarithmic
density has exponent
$$
       \beta=a-q\mathbf1_B+
                \sum_{K\in\mathcal L}(\mathbf1_K-\mathbf1_B).
$$
Its sum is zero. For any decreasing edge order allowed in the cone
with proper nonempty prefixes $S_i$, all $\beta(S_i)<0$ by
convergence and $T^K/T^B\le1$. Indeed the consecutive gaps range
independently over nonnegative numbers and have unit Jacobian
on the section. The integral on that chamber is
$\prod_i(-\beta(S_i))^{-1}$. To sum the chambers start with
value one on the empty prefix. At each allowable prefix sum over
removals of its last edge preserving admissibility. Divide by
$-\beta(S)$ except at the full set. This uses at most $2^{15}$
prefixes per cone per exponent. The number of distinct exponents
per cone is bounded by $(6+2k+1)^{14}$ since all shifts are integral,
each shift has magnitude at most $k$ and the last coordinate follows
from the fixed sum. The number of terms remains a serious expense.

For an eigenvalue $\lambda$ of $LL^{\mathsf T}$ the corresponding
factor in the new denominator is
$1-2(1-2\lambda/R)r+r^2$. Its two roots lie on the unit circle.
Applying the binomial theorem to twelve unit phases gives an absolute
coefficient bound $\binom{k+89}{89}$. Each paired momentum direction
has mass one, so the [Gaussian section estimate](../logarithmic/count.md)
bounds the absolute integral of the original density by $\pi^3$.
Integrating the positions, applying the triangle inequality and using
$U/T^B\le\tau_g$ therefore bounds the error of (3) by
$$
  W_j\left[1-(1-r_*)^{90}
           \sum_{k=0}^M\binom{k+89}{89}r_*^k\right],\qquad
  W_j=\sum_{i,w}|q_j(i,w)|\tau_{g(i)}^7\lceil\sqrt{\tau_{g(i)}}\rceil .
                                                                        \tag{4}
$$
This tends to zero. All quantities in (4) are rational. The finite
constants in (3) can also be enclosed to arbitrary precision, for
example by the alternating odd sums, the integral test on $\zeta(3)$,
the series for $2\operatorname{arctanh}(1/3)$ and the alternating
arctangent bounds for $\pi$ in [leading.py](leading.py).

The first indices giving error strictly below $10^{-d}$ are shown
for this bound and for the scalar bound with the **same** $W_j$.
For the latter take $45^2\ge\max_g\tau_g=2000$, ratio $22/23$
and binomial exponent $15$ in place of $90$. This compares certified
truncation orders at the specified common parameters. It makes no
assumption about relative running times.

| $j$ | $d=12$ matrix | $50$ | $100$ | $d=12$ scalar | $50$ | $100$ |
|---:|---:|---:|---:|---:|---:|---:|
|2|725|1040|1418|3173|5302|8021|
|4|715|1031|1409|3108|5240|7961|
|6|688|1007|1387|2936|5075|7800|

For a ratio $r$ and exponent $p$, the bracket in (4) equals
$\sum_{i=0}^{p-1}\binom{M+p}i(1-r)^ir^{M+p-i}$, by counting at
most $p-1$ successes in $M+p$ trials with success probability $1-r$,
or by subtracting consecutive values of $M$. The script compares
these powers by integer arithmetic.

## 3. Sharp branch and signed constants

On each of the 298 maximizing cotrees the top singular value is
simple with left and right unit singular vectors $u,v$ of full
support. Choose $Av=\sqrt{\Lambda_g}\,u$. The exact tests are
given in §4. Two strictness statements matter here.

* The top eigenvalue of $LL^{\mathsf T}$ has a uniform gap below
  $\Lambda_g$ outside any open ball about zero on the section.
  For nonmaximizing cotrees this is immediate. Otherwise, equality
  in the norm estimate forces the input of $A\otimes I$ to be
  $v\otimes\phi$ for a single unit vector $\phi$. Its output must
  also be in the image of $W$. Hence all fifteen unit vectors
  in the Gram representation are collinear by full support. Their
  pairwise scalar products are nonnegative, so all equal one.
  The same reasoning holds for any limit of the finite Gram
  matrices, which form a bounded family. Along a sequence with
  top eigenvalue tending to $\Lambda_g$, every limiting Gram
  matrix therefore has all entries one. The distances
  $|x_i-x_j|$ tend to zero. Since $x_{14}=0$ this proves the gap.
* Near zero on a maximizing cone write $\Lambda=\Lambda_g$ and
  $\lambda_1(x)$ for the largest eigenvalue. Then
  $$
        1-\lambda_1(x)/\Lambda
        =g_B(x)+O(|x|^2),\qquad
        g_B(x)=\sum_{i\in B}u_i^2x_i-\sum_{j\in N}v_j^2x_j.
  $$
  Simplicity gives an analytic eigenvalue near zero. Differentiate
  $L=\operatorname{diag}(e^{-x_i/2})A\operatorname{diag}(e^{x_j/2})$
  between $u,v$ to obtain the formula. For any allowed proper
  nonempty prefix $S$, put $H=S\cap B$, $J=S\cap N$. Then
  $A_{B\setminus H,J}=0$ and $H$ is nonempty since no column
  vanishes. Also $N\setminus J$ is nonempty since no row vanishes.
  Deleting even one row strictly lowers the norm by simplicity
  and full left support. It follows that
  $$
      \sqrt{\Lambda}\,\lVert u_{B\setminus H}\rVert
       =\lVert A_{B\setminus H,N\setminus J}v_{N\setminus J}\rVert
       <\sqrt{\Lambda}\,\lVert v_{N\setminus J}\rVert.
  $$
  Thus $g_B(\mathbf1_S)>0$. Summing over consecutive gaps
  gives $g_B(x)\ge c|x|$ on the cone for some $c>0$.

With $p_B(X)=\det(XI-AA^{\mathsf T})$ define the algebraic number
$$
   D_{g,j}=P_{g,j}(\mathbf1)
       \sum_{B:\Lambda_B=\Lambda}
        \left(\frac{p'_B(\Lambda)}{\Lambda^5}\right)^{-q}
        \sum_{\text{allowed orders on }B\cup N}
                 \prod_{i=1}^{14}g_B(\mathbf1_{S_i})^{-1}.            \tag{5}
$$
Both sums following $P_{g,j}(\mathbf1)$ have strictly positive
summands. The [signed position table](periods.json) gives nonzero
$P_{g,j}(\mathbf1)$ on **every** active core, so that (5) also
does not vanish there.

With $\epsilon=1+s\Lambda$ we obtain
$$
    \boxed{\displaystyle
      \lim_{\epsilon\downarrow0}\sqrt\epsilon\,
       I_{g,j}^{(7)}((\epsilon-1)/\Lambda)
           =(-\Lambda)^7\frac{128}{135135}\,D_{g,j}.}                 \tag{6}
$$
The derivatives through order six have finite limits. Indeed only
the top factor can be singular in a small ball. Its denominator
$1+s\lambda_1(x)$ is bounded below by a positive constant times
$\epsilon+|x|$. Through order six the resulting powers have
exponent at most $q+6<14$. On the complement the uniform gap gives
an integrable majorant for all these derivatives and for order
seven. In the seventh derivative keep only the term differentiating
the top factor seven times. Set $x=\epsilon y$. The resulting
density after multiplication by $\sqrt\epsilon$ is bounded by
a constant times $(1+|y|)^{-29/2}$, which is integrable. The smooth
factors give $P_{g,j}(\mathbf1)$ and the product of the five
remaining eigenvalue factors, equal to
$(p'_B(\Lambda)/\Lambda^5)^{-q}$. The logarithmic volume change is
one at zero. The remaining integral on an ordered cone is
$$
    (-\Lambda)^7(q)_7\int (1+g_B(y))^{-29/2}\,dy
       =(-\Lambda)^7\frac{\Gamma(1/2)}{\Gamma(15/2)}
                       \prod_{i=1}^{14}g_B(\mathbf1_{S_i})^{-1}.
$$
Here $(q)_7=q(q+1)\cdots(q+6)$. The evaluation uses the fourteen
independent gaps. This proves (6).

There is a direct large-order consequence for the original
deformation before changing the variable,
$$
 \boxed{\displaystyle
    \lim_{k\to\infty}(-1)^k\Lambda^{-k} k^{15/2}[s^k]I_{g,j}(s)
                    =D_{g,j}/\Gamma(15/2).}                         \tag{7}
$$
Outside the ball, and everywhere on the nonmaximizing cones,
the coefficient is bounded in the integral by
$(\Lambda-\eta)^k(6q)_k/k!$ times the absolute zero density, for
some $\eta>0$. Inside take out
$\lambda_1(x)^k(q)_k/k!$ from the coefficient with sign removed.
For residual degree $m\le k$ the ratio
$((q)_{k-m}/(k-m)!)/((q)_k/k!)$ is at most one and tends to one
for fixed $m$. All other eigenvalue ratios are uniformly below
one. Summing the dominated convolution at $x=y/k$ thus gives the
same five-factor product as in (5). The factor
$(\lambda_1(y/k)/\Lambda)^k$ tends to $e^{-g_B(y)}$ and is bounded
by $e^{-c'|y|}$ for some $c'>0$. Using
$\lim k^{1-q}(q)_k/k!=1/\Gamma(q)$, the volume $k^{-14}$ and
the integral of this exponential on the ordered cone proves (7).

The 25 thresholds are pairwise distinct. In each rank column,
the active functions $I_{g,j}(s)$ together with one are linearly
independent over the field of rational functions of $s$ with
complex coefficients. In a relation choose the largest active
$\Lambda_g$ with nonzero multiplier. At its first singularity
the relation would make that function meromorphic, hence analytic
by its finite boundary limit, contradicting (6). This conclusion
concerns functions only.

For the assembled functions in (2), with $1$ replaced by $s$ in
each $I_{g,j}$, the first threshold is core 41 at ranks two and
four and core 44 at rank six. In these three cases the signs
of the large coefficients after removing $(-1)^k$ are respectively
$+,-,-$. The relevant polynomials are
$$
 \begin{aligned}
  p_{41}(X)&=X^6-34X^5+183X^4-386X^3+366X^2-150X+20,\\
  p_{44}(X)&=X^6-34X^5+186X^4-388X^3+354X^2-142X+20.
 \end{aligned}
$$
The roots in question lie strictly between consecutive multiples
of $10^{-8}$ with lower numerators $2792520715$ and $2779389767$.
Since $R>\Lambda_g$ the first singularity in each column has two
distinct preimages on $|r|=1$. At either one the map is locally
invertible and the factor $(1-r)^{-90}$ is regular and nonzero.
The branch extends across the two open arcs from $-1$ to these
preimages since their images lie in $(-1/\Lambda_g,-1/R)$.
Analyticity across either endpoint would give a bounded seventh
derivative in $s$ on approach along that arc, contrary to (6).
Therefore the power
series of the combined rational coefficients in (3) has radius
**exactly one**. The limsup of the $M$-th root of the absolute
physical error of (3) equals $11/16$. The upper bound follows
from (4). A smaller limsup would bound the consecutive differences
at the smaller rate, contradicting the radius just proved.

## 4. Exact checks

The [script](spectral.py) tests all six-subsets with nonzero
cycle minor. The maximal trace of $AA^{\mathsf T}$ is 34. On
$X\ge24$ the sign of the characteristic polynomial thus tests
the largest eigenvalue alone, since the matrix is positive
semidefinite. For every core the program isolates the maximum
to consecutive multiples of $10^{-8}$ and checks the common
polynomial of all maximizers, then refines by dyadic bisection.
Deleting each row or each column on every maximizing cotree
strictly lowers the largest eigenvalue below the original lower
endpoint. This proves the full support tests above.

For $H=AA^{\mathsf T}$ recover $u_i^2$ by dividing the
characteristic polynomial of the corresponding principal minor
at $\Lambda$ by $p'_B(\Lambda)$. Indeed the adjugate is
$p'_B(\Lambda)uu^{\mathsf T}$. For $v_j^2$ evaluate the
characteristic polynomial of $H-A_jA_j^{\mathsf T}$, where $A_j$
is the column being removed, and divide by $\Lambda p'_B(\Lambda)$.
This follows by the rank-one determinant formula. The prefix
recursion of §2 now sums (5), replacing $-\beta(S)$ by
$g_B(\mathbf1_S)$. The [table](spectral.json) records maximizing
cotree indices in zero-based lexicographic order along with the
number of compatible full orders, and the floors of $10^{30}D_{g,j}$
using 320-bit ball arithmetic. Inactive entries are zero. The
[grounded tests](../../../../notes/reviews/2026-12-14-spectral.md)
use the complementary incidence matrix.

~~~sh
python3 -B spectral.py | cmp - spectral.json
~~~
