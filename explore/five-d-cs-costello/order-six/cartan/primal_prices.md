# Integration of both nonplanar marked cores

Take the 74 placements in [the two remaining merged cores](nonplanar_merge.md).
As in [the planar bounds](rank_prices.md), each exponent vector $k$
with distinguished index $d$ uses $q=15/2$,
$\alpha_i=k_i+1+\mathbf1_{i=d}/2$ and the integral
$$
 F=\int U(T)^{-q}\prod_i T_i^{\alpha_i}\,d\log T ,
$$
fixing the last length to one. Thus $\sum_i\alpha_i=5q$.
The [driver](primal_prices.py) enumerates 363 or 392 cotrees
using the edge orders in the merged calculation. The lower
estimate is precisely the same Gaussian inequality and directed
arithmetic as in the planar calculation. All tree lists still
have fewer than 512 terms. The three rank columns are read
together, checking explicitly that the last one vanishes.

## An upper estimate on the primal graph

Set $t_i=1/T_i$ and $a_i=q-\alpha_i$. The absolute Jacobian on
the logarithms is one. Each term of $U(T)$ becomes
$\prod_i t_i^{-1}$ times the monomial of the corresponding spanning
tree, so
$$
 F=\int \left(\sum_{\text{spanning trees }C}\prod_{i\in C}t_i\right)^{-q}
                 \prod_i t_i^{a_i}\,d\log t ,
 \qquad \sum_i a_i=7q .
$$
This gives an eight-vertex problem in [the mesh bound](riesz_mesh.md).
Keep the initial factor $\prod_i\Gamma(a_i)/\Gamma(q)$ and
eliminate one trivalent vertex. The code checks every incident
power sum $S>q$, and their average $7q/4$ guarantees an eligible
vertex with $S<2q$. It first tries any vertex with $S=2q$.

In this equality case, denote the three neighbours by $x_1,x_2,x_3$
and write $h_i$ for their incident powers from the eliminated
vertex. In the normalized position integral,
$$
 \int_{\mathbb R^{2q}}\prod_{i=1}^3 |x-x_i|^{-2h_i}\frac{dx}{\pi^q}
 =
 \prod_{i=1}^3\frac{\Gamma(q-h_i)}{\Gamma(h_i)}
 \prod_{\{i,j,k\}=\{1,2,3\},\,j<k}
                 |x_j-x_k|^{-2(q-h_i)} .
$$
Indeed translate $x_3$ to zero and invert in the unit sphere.
The power at the origin cancels since $\sum h_i=2q$. The remaining
integral over two centres has power $h_1+h_2-q=q-h_3$ on their
separation. Introducing positive Gaussian parameters, integrating
their sum first, gives the factor
$\Gamma(q-h_3)B(q-h_1,q-h_2)/(\Gamma(h_1)\Gamma(h_2))$,
where $B$ is Euler's beta integral. Undoing inversion gives the
displayed identity. All three powers lie strictly between zero and
$q$. The [initial elimination](primal_prices.hpp) adds the
opposite powers to the triangle and checks every resulting power
strictly below $q$.

For $q<S<2q$ it applies the ordinary three-arm inequality of
the mesh calculation, with the [shape](affinity.md) and
[geometric](star_bl.md) improvements. It uses a split with just
three active indices and leaves all remaining edges on the seven
surviving vertices in place. The trial network starts with the
integer part of $2^{22}$ divided by each Gaussian trial length.
The three pair additions are the rounded electrical star products
divided by the total, clipped below at one. Each original weight
is between one and $2^{22}$. The three new weights sum to at most
the sum removed plus three, by the product bound. Their only use
is in choosing the mesh parameters. The checked split uses the
same $1/1024$ power grid and strict tests as subsequent reductions.
The log gamma factors in the equality case use the same directed
tables, adding three upper logs and subtracting three lower logs.
Even with the extra initial star the signed 32-bit logarithm
bounds hold. With $N=65536$ a star has at most fourteen
gamma entries below $20N$ in magnitude, sixteen entropy entries
at most $24N$ in magnitude, a correction of two units and an
improvement of magnitude at most $64N$. Thus it costs at most
$729N$ in absolute value. There are at most five such stars,
six gamma entries for the final triangle and thirteen initial
entries. The total fits below
$(5\cdot729+120+260)N < 2^{28}$, the failure sentinel.

After this elimination the usual seven-vertex estimate applies.
It tries the electrical proposal first, then a fallback if needed.
Every row must admit a checked chain of eliminations. Both changes
of variables and the local estimates use nonnegative integrals.
Thus a completed upper bound proves convergence without assuming
it at an intermediate star. Lower and upper bounds are accumulated
against the signed integer rows as in [the paired pricing
calculation](rank_prices.md#assembly).


## All 74 placements

Write the result of each distinguished-edge orbit, before the
outer factor $1/(6\pi^3)$, as
$\pi n^2 Q(n^2)/10^{12}$ at rank $n$. Here
$Q(s)=q_2+s q_4$. The [integer sums](primal_prices.json)
use 40,687,618 merged terms with no failed lower trial. The
following intervals round outward after the signed sums.

| Core | Edge | Terms | Lower $q_2$ | Upper $q_2$ | Lower $q_4$ | Upper $q_4$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 7,905,175 | −117590755 | 46606234 | −23928760 | 6015847 |
| 0 | 6 | 5,087,884 | −58500633 | 91209770 | −20709293 | 13425166 |
| 0 | 8 | 2,427,986 | 47015590 | 398375672 | −8315376 | 24628189 |
| 2 | 0 | 16,941,505 | −336246809 | 189620664 | −47418980 | 35626861 |
| 2 | 2 | 8,325,068 | −65021029 | 123925395 | −26636717 | 9539785 |

The direct test in direction $(1,9,0)$ for edge 8 of core 0
gives $Q(9)\ge84675$. Consequently that five-placement
orbit is **strictly positive** at all $0<n\le3$, since
$$
  9Q(s)=(9-s)Q(0)+sQ(9)\ge(9-s)47015590+84675s
   \qquad(0\le s\le9).
$$
The two nonplanar cores together satisfy
$$
 -530343635\le q_2\le849737734,\qquad
 -127009125\le q_4\le89235846.
$$
These intervals leave the signs of their two coefficients open.
For the entire sum use the [simultaneous constraints](marked_prices.md).

Generate the five streams in the directory of the
[nonplanar merge](nonplanar_merge.md), here denoted by
`/tmp/marked`. Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B primal_prices.py /tmp/marked | cmp - primal_prices.json
~~~
