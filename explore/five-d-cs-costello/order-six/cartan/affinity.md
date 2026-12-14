# A sharper star bound from log ratios of gamma variables

At each [Riesz step](riesz_mesh.md#the-bounds) we can decrease
the star factor $K$ by a finite family of explicit gamma ratios.
This works before any optimization over elimination orders.
It uses the same conductor powers, shortcut weights and strict
tests as the [first bound](riesz.md#positive-integrals).
Only the interior integration over the simplex changes.

## The factor left by the arithmetic-geometric mean

Keep $T,\beta_{ij},r_i$ as in that step. Write $D_{ij}$ for the
squared distance between neighbours $i,j$ in position space and
$u$ for the simplex coordinates of the star. All the distances
we use are positive outside a null set. Put
$x_{ij}=D_{ij}u_i u_j$ and let $E$ be the pairs with
$\beta_{ij}>0$. With $b_S=\sum_{e\in S}\beta_e$, define
$$
 L_S=\frac{\prod_{e\in S}(x_e b_S/\beta_e)^{\beta_e}}
             {(\sum_{e\in S}x_e)^{b_S}}
 \qquad(\varnothing\ne S\subseteq E).
$$
By weighted arithmetic-geometric mean $0<L_E\le L_S\le1$.
Indeed first separate the chosen group from its complement,
then apply the inequality within the complement.
Dropping the omitted zero-weight pairs in the original denominator
increases the integrand. In the remaining expression the factor
recovered by reversing the pointwise arithmetic-geometric mean
step is exactly $L_E$. The density after that step has simplex
exponents $r_i-1$. Thus **any uniform upper bound on**
$\mathbb E_{\operatorname{Dirichlet}(r)} L_S$
**may multiply $K$**. It is important to retain every component
of $r$ at its original value even when ignoring some of the
pairs.

## The two kinds of subgraphs

Use either of these choices for $S$.

* A star with at least two edges. For this choice let $J$ be the leaves.
* A triangle with any number of leaves attached successively, each
  new edge joining a fresh vertex to an existing one. Let $J$ be
  all vertices of this graph. The argument works with any odd
  cycle in place of the triangle.

In both cases $|J|=|S|$. Represent the Dirichlet variables by
independent positive gamma variables $y_i$ of shapes $r_i$ and
unit rate divided by their sum. In $L_S$ all common factors cancel.
Fix a member $o\in J$ and use coordinates
$\log(y_i/y_o)$ for $i\in J\setminus\{o\}$. Fix $e_0\in S$.
The $|S|-1$ log ratios $\log(x_e/x_{e_0})$ are an affine map
of these coordinates with Jacobian of absolute value one.

For a star the central gamma variable cancels, leaving a permutation
and translation if $e_0$ ends at $o$. In the second case the full
map before taking ratios has linear part the unsigned edge-vertex
incidence matrix. Its determinant has absolute value two by removing
leaves and using the two equal-sign cyclic products on the odd cycle.
The matrix sends the constant vector to twice the constant vector.
Use one reference coordinate and differences from it in both spaces,
each of determinant magnitude one. Removing the common direction
therefore leaves determinant magnitude one.

## The uniform bound

For a vector $a$ of positive shapes write
$B(a)=\prod_i\Gamma(a_i)/\Gamma(\sum_i a_i)$.
Take $p,p'>1$ with $1/p+1/p'=1$. The additional multiplier is
$$
 \boxed{\displaystyle
   C(S,p)=
    \frac{B(p r_J)^{1/p}}{B(r_J)}
    B(p'\beta_S)^{1/p'}
    \prod_{e\in S}(b_S/\beta_e)^{\beta_e}.}
                                                               \tag{1}
$$
Use the minimum with one, and with the multipliers from any other
such choices. The density in the log ratios of $y$ is
$\prod_{i\in J} (y_i/\sum_{j\in J}y_j)^{r_i}/B(r_J)$.
Indeed the ordinary simplex Jacobian of the log-ratio substitution
is the product of all the normalized coordinates, by the determinant
lemma. Its density has $L^p$ norm equal to the first ratio in (1).
In the log ratios of $x$ the $L^{p'}$ norm of $L_S$ is the rest of
(1), by the very same Jacobian. Since the affine transformation
preserves Lebesgue measure, Hölder proves (1) independently of the
positions. The bound can be used at each consecutive elimination
since no further position factors were introduced.

## Integer verification

The [code](affinity.hpp) tries every positive star and starts
from a positive triangle of largest weight sum, if one exists.
It adds leaves by largest available edge weight, testing each
intermediate graph. For $u=2^{-3},2^{-2},\ldots,2^4$ take
$p=1+1/u$ and $p'=1+u$. With $N=65536$ store the following
two functions rounded up on the original grid $x=j/1024$ from
$j=1$ through $7680$.
$$
 \begin{aligned}
 f(x)&=N\big(\log_2\Gamma(px)/p-\log_2\Gamma(x)\big),\\
 g(x)&=N\big(\log_2\Gamma(p'x)/p'-x\log_2 x\big).
 \end{aligned}
$$
All arguments of the tables are allowed because the respective
totals are at most $q-T$ and $T$, with $q=15/2$. For each stored
integer the [generator](affinity.py) verifies by 128-bit Arb that
subtracting two gives a lower bound. Thus the sum of the $f$
entries on $r_J$ and $g$ entries on $\beta_S$, minus the entries
on the two totals plus four, bounds $N\log_2 C$ from above.
The code verifies each table entry has magnitude below $80N$.
It uses at most six entries of each kind plus the totals in a test.
The minimum with zero is increased to $-64N$ if smaller. All sums
and the addition to the [ordinary star price](riesz.cpp) fit in
signed 32 bits. The remaining logarithm and mantissa rounding
is unchanged. Only runs compiled with `MESH_AFFINITY` use (1).
