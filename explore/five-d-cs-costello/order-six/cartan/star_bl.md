# A uniform star estimate from one determinant

At each [Riesz step](riesz_mesh.md) take positive residual shapes
$r_i$ on the $m$ neighbours. Write $\beta_e$ for the positive
pair weights on $E$, with $T=\sum_{e\in E}\beta_e$. Omit zero
pairs. We give a second estimate of the multiplicative factor
$\mathbb E L_E$ of [the simplex argument](affinity.md).
This bound allows all edges and uses only an $(m+1)$-row
symmetric matrix and scalar evaluations.

Label the first $m$ coordinates by the neighbours and the last
coordinate by $*$. Form weighted columns $(b_k,a_k)$ by taking

* the unit vector at $i$ with weight $r_i$ for each neighbour,
* the sum of the three unit vectors at $i,j,*$ with weight
  $\beta_e$ for each pair $e=ij$.

Define
$$
 G=\sum_k a_k b_k b_k^t,\qquad p_k=a_k b_k^tG^{-1}b_k .
$$
The columns span, so $G$ is positive definite. Its conjugation
by $G^{-1/2}$ gives a sum of rank-one terms equal to the
identity. Their traces are $0<p_k\le1$ and sum to $m+1$.
Use the Stirling remainder
$$
 \delta(x)=\log\Gamma(x)-(x-\tfrac12)\log x+x-\tfrac12\log(2\pi).
$$
For arbitrary distinct positions the following estimate holds.
$$
 \boxed{\displaystyle
 \mathbb E L_E\le
 \sqrt{\frac{T\prod_i r_i}{\det G}}\,
 \exp\!\left(\sum_k p_k\delta(a_k/p_k)-\delta(T)
                           -\sum_i\delta(r_i)\right).}                 \tag{1}
$$
We may always take the smaller bound with one and with the previous
simplex estimates.

## Logarithmic integral

For $x>0$ put
$$
 f_x(v)=\exp(x(1+v-e^v)),\qquad
 K(x)=\int_{\mathbb R}f_x(v)\,dv=\Gamma(x)e^x x^{-x}.
$$
Before common normalization use independent gamma variables
$y_i=r_i e^{v_i}$, so the law in $v_i$ is $f_{r_i}/K(r_i)$.
Use squared distances $D_{ij}$ and write $x_e=y_i y_j D_{ij}$.
The common normalization cancels in $L_E$. With one more
integration variable $z$,
$$
 \int_{\mathbb R}\prod_{e=ij\in E} f_{\beta_e}
           \big(z+\log(T x_e/\beta_e)\big)\,dz
   =K(T)\frac{\prod_e(Tx_e/\beta_e)^{\beta_e}}{(\sum_e x_e)^T}.
$$
Indeed the coefficient of $-e^z$ in the exponent is $T\sum_e x_e$.
Consequently $K(T)\prod_i K(r_i)$ times the desired expectation is
an integral on $\mathbb R^{m+1}$ of the product of
$f_{a_k}(b_k^t v+c_k)$, with constant translations $c_k$.
Changing variables by $G^{-1/2}$ expresses $b_k^t v$ as
$\sqrt{p_k/a_k}$ times a unit linear functional with vector $u_k$.
The vectors obey $\sum p_k u_k u_k^t=I$.

For completeness the geometric Brascamp–Lieb inequality here is
$$
 \int\prod_k g_k(u_k^t v)^{p_k}\,dv
                 \le \prod_k\left(\int_{\mathbb R}g_k\right)^{p_k}.
$$
Normalize each nonnegative one-variable input to mass one and
first use continuous inputs of compact support. Run the one-dimensional
heat equation on each with the same positive time. Differentiating
the left side and integrating by parts gives its integrand multiplied
by
$\sum p_k d_k^2-|\sum p_k u_k d_k|^2$, where $d_k$ is the logarithmic
spatial derivative at the indicated argument. This is nonnegative
by the identity for the unit vectors. The heat kernels with bounded
source points justify all derivatives and vanishing boundary terms
on compact positive time intervals, by Gaussian decay and at most
linear growth of the logarithmic derivatives. At large time rescale
space by the square root of time. Gaussian domination and
$\sum p_k=m+1$ give the integral of the normalized ordinary heat
kernel in $m+1$ dimensions, equal to one. Fatou at zero and monotone
truncation give the assertion for our factors.

Apply this to
$g_k(t)=f_{a_k}(\sqrt{p_k/a_k}\,t+c_k)^{1/p_k}$.
Its mass is $\sqrt{a_k/p_k}\,K(a_k/p_k)$.
The determinant of the variable change contributes
$(\det G)^{-1/2}$. Since $\sqrt x\,K(x)=\sqrt{2\pi}\,e^{\delta(x)}$,
the powers of $2\pi$ cancel and give (1). There are no translations
or distances in the answer. Degenerate distance sets can be left
out of the positive position integrals as null sets.

## Directed implementation

The [integer code](star_bl.hpp) uses $H=1024G$ and $D=\det H$.
With $t_k=1024a_k$ and $d_k=b_k^t\operatorname{adj}(H)b_k$,
$$
       p_k=t_k d_k/D,\qquad 1024a_k/p_k=D/d_k .
$$
We have $t_k\le D/d_k\le7680$. The first inequality is $p_k\le1$.
For the second use Cauchy in the $H$ metric with any coordinate
where $b_k$ is one. The reciprocal of $b_k^tH^{-1}b_k$ is then
at most the corresponding diagonal entry, an incident power scaled
by 1024 or $1024T$.

The determinant is computed by assigning columns in row order,
counting inversions on insertion. A reverse pass gives each partial
derivative with respect to a matrix entry by multiplying the two
complementary partial sums with the insertion sign. Thus it gives
the adjugate, of which only the upper half is needed. All entries
are bounded by $7680<2^{13}$. The determinant expansion and
intermediate products, allowing the full $7!$ terms, are below
$2^{104}$ in magnitude. Hadamard on the positive Gram matrix gives
$0<D<2^{91}$.

Take $N=65536$. By the gamma recurrence and Stirling's limit,
$\delta$ is positive and decreasing. Indeed
$$
 \delta(x)-\delta(x+1)
 = (x+\tfrac12)\log(1+1/x)-1
 =\sum_{j\ge1}\frac{(2x+1)^{-2j}}{2j+1}.
$$
The [tables](star_bl.py) bound $N\delta(j/1024)/\log 2$ from
above, and subtracting two gives a lower bound. For a numerator
factor use $j=\lfloor D/d_k\rfloor$. Multiply the integer by
$t_kd_k$, add, and divide by $D$ rounding up. Their weight sum
is checked to equal $(m+1)D$, so a table ceiling of $8N$ gives
a numerator below $2^{114}$. Subtract lower bounds at the unaltered
$t_k$ for the neighbour terms and at $1024T$.

For the square root in (1) all factors of 1024 cancel. Integer
logarithms of the numerator factors use upward bounds in base two
scaled by $N$. For $\log_2 D$ keep the leading one and twelve
following bits, padding with zeros if necessary, and use a downward
table. Adding one to the integer difference before division by two
toward zero suffices for an upper bound regardless of sign. All
mantissas and scalar bounds are checked with 128-bit Arb. The
resulting log multiplier is clipped upward at $-64N$, then used
only if smaller than the previous bound. This option requires
both `MESH_AFFINITY` and `MESH_GEOMETRIC`.
