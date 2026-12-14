# Finite differences lower the rank needed for sharp ordered length

Use the [ordered character problem](ordered-character.md), with
independent tangent positions, odd points and directions in
each exponential. The local data problem with a common point
is treated [separately](jet-threshold.md). The general upper
bound is $n+3$ slots per trace for the order-$n$ fan on
ordinary products of single gravitons.

**Theorem.** This length is necessary whenever
$$
                     N\ge\left\lceil\frac{n+4}{2}\right\rceil .
$$
The bound concerns superfields over arbitrary finite exterior
algebras. As in the [independent rank tests](../../../../notes/reviews/2026-12-13-contact-rank.md)
even full knowledge of all shorter ordered traces and their
products is insufficient. In particular at order two the least
length is five for every $N\ge3$, while the two-color value
is three by the same independent calculation. No assertion
that the displayed rank is itself minimal is needed.

The one-loop case follows from the
[three-color example](../../../../notes/reviews/2026-12-13-contact-rank.md#three-colors-at-one-loop).
Take $n\ge2$ below. Put $m=n+1$ and
$$
                 p=\lceil(m+1)/2\rceil,\qquad q=m+1-p.
$$
We work on $p+1$ colors and pad by zero for higher rank.

## Two matrix moments

Let $A$ be diagonal with entries $a_i=i-p/2$ for $0\le i\le p$.
For $k=p,q$ use the normalized finite difference weights
$$
                    w_i^{(k)}=\frac{(-1)^{k-i}}{k!}\binom{k}{i}
                 \quad(0\le i\le k),
$$
extended by zero. Let $V$ have off-diagonal entries one and
diagonal zero, and put
$$
              U_{ji}=(a_i-a_j)w_i^{(p)} w_j^{(q)}.
$$
All three matrices are traceless. For $r,s\ge0$,
$$
       \operatorname{Tr}(UA^rVA^s)
         =\sum_{i,j}w_i^{(p)}w_j^{(q)}
                       (a_i-a_j)a_i^r a_j^s.                  \tag{1}
$$
A normalized difference of order $k$ kills powers of
degree less than $k$ and takes the value one on the $k$th
power. For instance its exponential series is
$e^{-pt/2}(e^t-1)^k/k!$. Thus (1) vanishes for $r+s<m$.
At $r+s=m$ only $(p-1,q)$ and $(p,q-1)$ survive, with
values $1,-1$ respectively. In particular **both intervening
powers must be positive**. On the other hand
$$
       \operatorname{Tr}(U\operatorname{ad}_A^m V)
          =\sum_{i,j} w_i^{(p)}w_j^{(q)}(a_i-a_j)^{m+1}
          =(-1)^q\binom{m+1}{p}.                             \tag{2}
$$
Here $\operatorname{ad}_A V=[A,V]$. The extra factor
$a_i-a_j$ in $U$ makes the two finite differences possible
without any diagonal contribution.

## A superfield pair with equal shorter data

Use $x,y$ dual to the two physical derivatives. For each
$j=1,\ldots,m$ choose independent odd affine polynomials
$r_j(x),s_j(y)$, meaning that every constant and slope
coefficient is a separate exterior generator. Use two more
polynomials $R(x),S(x)$ of degree $m-1$, again with independent
odd coefficients. Let $\ell_j(x)$ interpolate the positions
$1,\ldots,m$ with value $\delta_{ij}$ at $x=i$. Write
$$
 \begin{aligned}
  h(x,y)&=R(x)S(x)\sum_{j=1}^m\ell_j(x)r_j(x)s_j(y),\\
  f(x)&=u\prod_{j=1}^m r_j(x),\qquad
  g_0(y)=v\prod_{j=1}^m s_j(y).
 \end{aligned}
$$
When $m$ is odd, $u,v$ are two extra odd constants. Otherwise
both are one. All three profiles are even. Use further
independent odd constants $\xi,\eta$ and set
$$
 \begin{aligned}
   \gamma^1&=h(x,y)A,\\
   c&=\xi U\int_0^x f(z)\,dz+\eta V\int_0^y g_0(z)\,dz,\\
   C&=\mathrm i g c+\theta_1\gamma^1 .
 \end{aligned}                                                  \tag{3}
$$
Compare (3) with the same profile with $U$ replaced by zero.
This is an equality test on explicit configurations, without
any linearity assumption on postprocessing of the data.

Every $M=(a\cdot\partial_\theta+k\cdot\partial_{x,y})C$ has
only the three matrix labels $A,U,V$. In the same exponential
two $A$ entries multiply to zero. Indeed $R S$ has zero
square and its product with its own derivative vanishes.
Two differentiated scalar terms contain $\theta_1^2=0$.
An $A$ entry and a $U$ entry in the same slot multiply to
zero in either order, since $h f=0$ and
$(\partial_y h)f=0$, while an $x$ derivative repeats $k_x$.
The analogous assertion holds for $V$ using $k_y$. These are
identities before taking Taylor coefficients of the whole slot.

In the entire ordered trace the label $U$ can occur at most
once because of $\xi$, and likewise for $V$. A word with $U$
and no $V$ has zero trace. A word with both labels and fewer
than $m$ scalar entries has zero trace by (1). A word with
more than $m$ scalar entries vanishes since every scalar
entry, including any first derivative, contains one of the
$m$ independent coefficients of $R$. With exactly $m$ scalar
entries and at most $m+1$ slots the only possibility is to
put $U,V$ together in one exponential. They are then adjacent
in the trace, which again gives zero by (1) since $p,q\ge2$.
This proves equality of the two complete data sets through
$m+1$ slots at all independent arguments.

## The unequal contacts

Take the [same length-two graviton product](ordered-character.md#exact-response-on-ordinary-products)
of $J_1,J_2,J_3$ followed by $n-2$ copies of $K$. Place
factor $j$ at $(j,j)$, and write $O$ for this displaced
product, understood as a Taylor generating function. Define
$H(z)=\prod_{j=1}^m(z-j)$. There is a fixed nonzero exterior
element $\Omega$ such that
$$
        \left(\prod_{j=1}^m h(j,j)\right)f(X)g_0(Y)
                            =\Omega H(X)H(Y).                 \tag{4}
$$
Indeed $r_j(j)r_j(X)$ is $X-j$ times the ordered product
of the constant and slope generators of $r_j$. The same holds
for $s_j$. The evaluations of $R,S$ give two Vandermonde
determinants on the distinct nodes. Thus $\Omega$ is nonzero,
with its ordering fixed by (4).

Every assignment of the $m$ spokes leaves the same matrix $A$
at each input with the scalar weights in (4). The two endpoint
ghost derivatives in the orientation starting on $U$ give
$H^{(n-1)}(X)H^{(n-1)}(Y)$ by differentiating (4) before
substitution. There are no mixed derivatives. The common
odd-coordinate and reversed-orientation factors are exactly
those of the [ordered color normalization](ordered-character.md#common-odd-coordinates-and-color-order).
Here the complete permutation sum can be taken with equal
weights by (2).

By the [fan chamber calculation](../../../../notes/reviews/2026-12-13-fan-chambers.md),
summing all permutations gives independent uniform simplex
averages of the endpoint polynomials, divided by $(n!)^2$.
For a simplex average on $1,\ldots,m$, the mean of
$H^{(n-1)}$ is
$$
   -\frac{(n-1)!}{m+1}\sum_{j=1}^m\left(j-\frac{m+1}{2}\right)^2
                =-\frac{m!}{12}.
$$
Thus the product contributes $m^2/144$. The final value is
$$
    \boxed{\displaystyle
       Q_n O=\frac{g^2\tau^n\xi\eta\Omega}{(32\pi^2)^n}
                (-1)^{m+q}\binom{m+1}{p}\frac{m^2}{144}.}     \tag{5}
$$
This vanishes on deleting $U$ because the remaining ghost
has only one odd coefficient $\eta$. On (3) it is nonzero.
The displaced value is polynomial in all displacements on
these configurations, so a finite Taylor coefficient already
detects the difference. For instance the numerical factors
in (5) at $n=2,3,4$ are $-3/8,10/9,125/36$.

## Reproduction

The [program](ordered-rank.py) checks 5,974 mixed matrix
traces through order thirty, uses direct nested commutators
in both directions, verifies the two Vandermonde factors by
row differences, and integrates the differentiated product
polynomial by individual simplex moments. The
[independent endpoint replay](../../../../notes/reviews/2026-12-13-fan-chambers.py)
integrates the cross terms in the original parameters at all
path orders through four loops.

Reproduce the [record](ordered-rank.json) with

~~~sh
python3 -B ordered-rank.py | cmp - ordered-rank.json
~~~
