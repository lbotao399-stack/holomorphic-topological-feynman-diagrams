# The signed elementary contribution at four interior vertices

Consider the three elementary disks at size four in the
[marked recursion](marked.md). For each disk separately sum its
four marks. Both resulting periods, for insertion $1$ and for the
sum $S_2$ of the nine squared normalized face areas, are **strictly
positive**. This includes the negative mark in each of these sums.

## Three angular integrations

Use [the integer lifts](marked_four.md) on disk 25. Write $P_j$ for
the numerator at mark $j$, $U$ for the determinant and $D_j$ for
its principal minor deleting $j$. The four signed densities against
radial volume are
$$
 \frac{P_j}{2\pi^2 U^{11/2}D_j^2},\qquad j=3,4,5,6.
$$
The sole negative one has $j=4$. Relabelling gives the other two
elementary disks. Denote the five interior lengths in order
$34,35,45,46,56$ by $x,y,z,p,q$. At each of $3,4,5,6$ take the
sum of its exterior lengths, denoted by $g,h,j',s$, respectively.
Then $U$ and the four $D_j$ are the indicated determinants of
$$
 \begin{pmatrix}
  g+x+y&-x&-y&0\\
  -x&h+x+z+p&-z&-p\\
  -y&-z&j'+y+z+q&-q\\
  0&-p&-q&s+p+q
 \end{pmatrix}.
$$
Every monomial in each determinant is square-free and has
coefficient one by direct expansion.

For each of the three pairs of exterior lengths of total $u$, write
the pair as $u\theta,u(1-\theta)$. An original monomial with powers
$a,b$ on this pair contributes
$$
                   \frac{a!b!}{(a+b+1)!}\,u^{a+b+1}
$$
after integration, including the Jacobian. The substitution commutes
with radial scaling, so we use the same rule on a projective section.
Write $B_j$ for the angular integral of $P_j$, with these Jacobians.
The number of monomials is respectively 19782, 8423, 19881, 19782.
Even now the sum of the four marks has both signs. Indeed
$\sum B_j/D_j^2$ is positive on the all-ones vector and negative at
$$
       (x,y,z,p,q,g,h,j',s)=(4096,16384,1,8,16384,256,4,128,2048).
$$
The cleared integers with multiplier $24^3\prod D_j^2$ are in
the [receipt](elementary_four.json).

To handle $S_2$ on the negative mark, append the three coordinate
rows of each oriented face to the four interior Laplacian rows in
the full seven columns, in vertex order starting at zero.
The determinant is $U$ times the normalized area, by eliminating
the four interior columns. Thus the sum of their squares is exactly
$U^2 S_2$. Apply the same three beta integrations to $-P_4 U^2 S_2$,
giving a polynomial with 249297 positive terms. Reflection
$3\leftrightarrow6$ combined with $0\leftrightarrow2$ identifies
equal integrals, so 125298 monomials suffice. For comparisons on
any mark we also use $1/9\le S_2\le1$ by positivity and unit sum.

## A product of two tree polynomials

We give the analytic details because the second determinant is
essential here. For each positive numerator monomial let $\alpha$
be its powers increased by one, accounting for the logarithmic
measure. Take $(Z_1,Z_2)=(U,D_j)$ and $(q_1,q_2)=(11/2,2)$
or $(15/2,2)$ for the squared-area numerator. Thus the entry of
interest is
$$
 \int_{t_9=1}\frac{\prod t_i^{\alpha_i}}{Z_1^{q_1}Z_2^{q_2}}
                             \prod_{i=1}^8 d\log t_i ,
$$
with $t$ the ordered nine lengths above. Both choices are
homogeneous of degree zero. Any single coordinate may be fixed
to one by a linear substitution of absolute determinant one in
the logarithms. Each $Z_l$ is a sum of monomials with exponent
vectors $C$.

Choose positive **masses** $w_{l,C}$ with totals $q_l$ in each
polynomial and combined marginals $\sum_{l,C}w_{l,C} C=\alpha$.
At each step of a common ordering of the nine lengths, form the
prefix classes of the binary vectors separately for the two
polynomials. For every prefix with both children let $u,v$ be
their masses. Use
$$
 h_i=\sum_{\text{both polynomials, branching prefixes}}
            \frac{uv}{u+v},\qquad i=1,\ldots,8.
$$
With every $h_i>0$, an upper bound for the integral is
$$
 \exp\left(\sum_{l,C} w_{l,C}\log(w_{l,C}/q_l)\right)
 \prod_{i=1}^8\sqrt{\frac{2\pi}{h_i}}\,e^{1/(12h_i)}.              \tag{1}
$$
Indeed one starts with two prefix classes. For each length split
its numerator among the classes by the masses carrying that bit.
For forced bits this cancels the corresponding power exactly.
For branching prefixes apply Hölder **together** with reciprocal
exponents $uv/((u+v)h_i)$, summing to one. Each integral is a beta
factor and leaves the two child denominators raised to their
respective masses after the Hölder power. The
[beta estimate](../../cartan/holder.md#sequential-hölder-inequality)
gives the square root and exponential in (1), and the child to
parent mass ratios telescope to the first factor separately in
each polynomial. At the final bit homogeneity in each polynomial
forces its value. This proves absolute convergence as well.

For the unit insertion use also a lower bound. In eight logarithms
omit the last coordinate of $C$ and $\alpha$. For any mean $b$,
lower triangular matrix $L$ with positive diagonal and shifts
$d_1,d_2$, the [Gaussian inequality](../../cartan/gaussian.md)
gives
$$
 (2\pi e)^4\det L\,e^{\alpha^t b}
 \prod_{l=1}^2\left(
   \sum_C \exp\left(C^t b+\tfrac12\|L^t(C-d_l)\|^2\right)
 \right)^{-q_l}.                                                \tag{2}
$$
This follows by Jensen under the Gaussian of mean $b$ and
covariance $LL^t$, dividing by its density. For each logarithm
of $Z_l$ apply concavity after multiplying the polynomial by
$\exp(-d_l^t(X-b))$, which has zero mean logarithm.

## Integer and interval checks

The [script](elementary_four.py) obtains the lifts directly from
the six earlier modular grids and verifies their hashes. It works
over integer polynomials with angular denominators $24^3$ and
$60^3$ for the unit and $S_2$ numerators respectively. Floating
point Newton iterations supply proposals only.

* Masses are rounded in units of $2^{-28}$. Correct the two totals,
  then correct each of the first eight marginals by exchanging a pair
  of trees of $U$ differing in that coordinate and the last one.
  The calculation verifies positivity, both totals and all nine
  marginals exactly.
* Use (1) in eight orders. For scaled child masses replace
  $uv/(u+v)$ by its floor before summing, giving a positive lower
  bound for each scaled $h_i$. The same
  [directed table](../../cartan/holder.py) gives logarithms to
  base two in units $2^{-16}$ and upward powers of two in units
  $2^{-48}$. Round the final monomial bound up in units $2^{-100}$.
  Scaled child masses are below $2^{31}$, so pair products fit
  signed 64 bits. The logarithm table uses at most $32\cdot 2^{16}$
  in absolute value for every scaled mass, and their sum of masses is
  below $2^{32}$. The final integer products use arbitrary precision.
* Round the parameters in (2) in units of $2^{-14}$. Verify the
  diagonal signs and the bound 64 on the absolute parameters. Matrix
  products have eight terms with scaled entries below $2^{21}$,
  then use arbitrary precision for squared norms. Evaluate (2)
  and the overall factors with Arb at 128 bits.


## Integrated bounds

Here are the bounds on absolute integrals in units of $10^{-12}$,
including $1/(2\pi^2)$. The rows for marks 3 and 6 each use
the displayed single-mark value. The last row needs only an upper
bound.

| Mark | Insertion | Lower integer | Upper integer |
|---|---|---:|---:|
| 3 or 6 | 1 | 6318663 | 22308939 |
| 4 | 1 | 1398627 | 4233749 |
| 5 | 1 | 6997018 | 24654274 |
| 4 | $S_2$ | 0 | 779915 |

Writing $J(V)$ for the signed sum on one disk gives
$$
\begin{aligned}
 15400595&<10^{12}J(1)<67873525,\\
 1401678&<10^{12}J(S_2)<69116749 .
\end{aligned}
$$
For example the lower bounds subtract $4233749$ and $779915$
respectively from $2\cdot6318663+6997018$ and one ninth of that
integer, rounding down. Multiplication by three gives bounds for
the entire elementary part of each marked sum.

Run from this directory. The optional argument is the cache
directory of the four-vertex interpolation.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B elementary_four.py | cmp - elementary_four.json
~~~
