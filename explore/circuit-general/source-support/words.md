# Removing direct dipole currents from arbitrary words

Fix a connected admissible purely holomorphic graph of loop number
$n>0$, with $H$ source components and $E=nH+1$ original edges.
Write $Y_{fa}$ for its current on edge $f$ in component $a$, and
$K[F]$ for the oriented integral of a polynomial in the currents.
Suppose $k$ distinct source components are unit dipoles on distinct
edges. To simplify the indexing, give each dipole component the
same index $i$ as its edge. Thus $x_i=Y_{ii}$ is a direct current.
Put $q=n+H$.

There is a unique reduction by the linear identities from these
$k$ conductance rescalings. It removes every $x_i$, allows arbitrary
other rows and source directions, never increases total degree and
gives the same polynomial in every elimination order. Before imposing
conservation or other graph-specific relations, the dimension through
degree $D$ modulo these identities is exactly
$$
 \binom{EH-k+D}{D}.
$$
This counts formal monomials. It gives no lower bound on independent
periods. In particular the [support obstruction](README.md) applies
for $k\ge3$ and $n\ge2$.

The earlier [polynomial density](../bulk3-angular/current_195.md)
determines a sequence in one direct power by interpolation from the
first several moments, and the
[two-edge inversion](../../../notes/reviews/2026-12-13-dipole-determinant.md)
uses cross powers and determinant weights. Here all required
inputs are integrals of words containing no direct factor, including
for insertions that use other source directions and exterior rows.

## One elimination

Introduce a derivation $X_i$ of the polynomial ring by
$$
 X_iY_{fa}=\mathbf1_{f=i}Y_{fa}-Y_{fi}Y_{ia},
 \qquad G_i F=X_iF+(H-q x_i)F .
$$
Indeed this is the infinitesimal
[conductance action](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
at edge $i$. The current transformation gives the derivative
$X_i$, and the signed volume multiplier
$(1+s)^H/(1+s x_i)^q$ gives $H-qx_i$ at $s=0$. Hence
$$
 K[G_i F]=0
$$
for every polynomial $F$. Absolute convergence and the uniform
spanning-tree bounds justify differentiation near zero.

For a monomial $F$ count its occurrences in row $i$, column $i$
and their intersection, with multiplicities $r_i,c_i,m_i$.
Write $F[j\to i]$ for the monomial obtained by replacing an
occurrence $j$ of $Y_{fa}$, with $f,a\ne i$, by
$Y_{fi}Y_{ia}$. Put
$$
 p_i(F)=q+r_i+c_i-m_i,\qquad
 B_iF=(H+r_i)F-\sum_j F[j\to i].
$$
An occurrence on the row or column gives exactly one factor
$x_i$ in the quadratic part of the derivation. Thus
$$
 G_i F=B_iF-p_i(F)x_i F.
$$
The replacement of $x_i F$ by $B_i F/p_i(F)$ is always defined
and reduces the number of direct factors by at least one. This
also holds if $F$ contains direct factors of another dipole.
The two entries created at a crossing are both off the diagonal.

For example with distinct dipoles $i,j$, $f\notin\{i,j\}$ and
$a\notin\{i,j\}$, reducing once in each variable gives
$$
\begin{aligned}
 q^2 K[x_i x_j Y_{fa}]={}&H^2 K[Y_{fa}]
 -H K[Y_{fi}Y_{ia}+Y_{fj}Y_{ja}]\\
 &-q K[Y_{ij}Y_{ji}Y_{fa}]
 +K[Y_{ia}Y_{ji}Y_{fj}+Y_{ij}Y_{ja}Y_{fi}] .
\end{aligned}
$$

## Why the result is independent of the order

The operators $G_i,G_j$ commute **on the free polynomial ring**.
Indeed for $i\ne j$ the action of $X_i X_j$ on a generator is
$$
 -\mathbf1_{f=j}Y_{fi}Y_{ia}
 -\mathbf1_{f=i}Y_{fj}Y_{ja}
 +Y_{fi}Y_{ij}Y_{ja}+Y_{fj}Y_{ji}Y_{ia},
$$
symmetric in $i,j$. The commutator of derivations is itself a
derivation, and $X_i x_j=X_j x_i=-Y_{ji}Y_{ij}$. This gives
commutation also with the displayed volume corrections.

Induct on the total number of direct factors. The only ambiguity
is whether to reduce $x_i x_j F$ first at $i$ or at $j$.
Since $p_i(x_j F)=p_i(F)$ and conversely, commutation yields
$$
 p_j(F)G_i(x_j F)-p_i(F)G_j(x_i F)
 =G_i(B_jF)-G_j(B_iF).
$$
Every term on the right has fewer direct factors than $x_i x_j F$.
By induction each $G_i$ or $G_j$ applied there reduces to zero,
since choosing its indicated edge first cancels the defining
relation. Dividing by $p_i(F)p_j(F)$ shows that the two first
choices have identical fully reduced forms. This proves uniqueness
for every sequence of choices.

The resulting linear map fixes every monomial without direct
factors. Its kernel is exactly the sum of images of the $G_i$,
as each reduction step subtracts an element of that sum and
every $G_i F$ reduces to zero. This is a quotient of vector
spaces. Multiplication of an integrated identity by an arbitrary
insertion need not preserve it. On polynomials through degree $D$
the proof uses only $G_i$ applied to degrees through $D-1$,
so counting unrestricted powers of the $EH-k$ remaining entries
gives the stated dimension.

## All copies of one direct entry at once

Suppose $F$ contains no $x_i$ and put $p=q+r_i+c_i$, $u=H+r_i$.
Let $F_j$ be the sum over subsets of $j$ occurrences outside row
and column $i$, making the indicated replacement on every
selected occurrence. Set $F_0=F$. Use $(a)_b=\prod_{r=0}^{b-1}(a+r)$.
Then modulo the linear identities
$$
 x_i^m F\equiv
 \sum_{j=0}^{m}
 \frac{(-1)^j m!}{(m-j)!(p+j-1)_j}
 \frac{(u+j)_{m-j}}{(p+2j)_{m-j}} F_j.                 \tag{1}
$$
An empty family of subsets gives zero. To prove (1) denote the
coefficient by $b_{m,j}(u,p)$, zero outside $0\le j\le m$.
The first single replacement gives the recurrence
$$
 (p+m-1)b_{m,j}(u,p)
 =(u+m-1)b_{m-1,j}(u,p)
 -j b_{m-1,j-1}(u+1,p+2).
$$
Indeed a first crossing adds one row and one column factor,
and a subset of size $j$ can arise in $j$ ways. The displayed
coefficient has $b_{0,0}=1$. Dividing the right hand side by
$b_{m,j}$ gives
$((m-j)(p+m+j-1)+j(p+j-1))/m=p+m-1$, proving the formula.

For the monic degree-$h$ Jacobi polynomial $P_h$ for beta
parameters $(u,p-u)$ this yields
$$
 K[P_h(x_i)F]=\frac{(-1)^h h!}{(p+h-1)_h}K[F_h].
$$
In fact the coefficient of $P_h$ in $x^m$ is
$\binom mh(u+h)_{m-h}/(p+2h)_{m-h}$ by
[the Rodrigues calculation](../../../notes/reviews/2026-12-13-weighted-jacobi.md).
This triangular expansion is invertible and gives precisely (1).
Thus the polynomial density modes themselves have an explicit
realization by current products.

## Replay

The [reducer](words.py) accepts zero-based pairs of original edge
and component indices. For instance the following input computes the
example above with two chosen dipoles on a four-loop graph in three
directions.

~~~python
from words import Reducer

reduce_word = Reducer(4, 3, [(1, 2), (2, 1)])
print(reduce_word([(1, 2), (2, 1), (5, 0)]))
~~~

The [verification](check_words.py) compares single replacements
with (1) in every order on all 6,188 monomials of degree through
five for three dipoles on a four-edge cycle, and 12,650 through
degree four for two dipoles on a seven-edge graph in dimension
three. The numbers of surviving basis words are 2,002 and 8,855.
On [the squared paths](README.md#dimension-two-and-all-endpoint-moments)
through five loops it also integrates every word of degree through
four containing at least one direct factor, by expanding the
individual original currents in the series and parallel coordinates.
This gives 8,680 independent integral comparisons, 8,405 with
at least one edge outside the two marked edges. See the
[receipt](check_words.json). Run

~~~sh
python3 -B check_words.py | cmp - check_words.json
~~~
