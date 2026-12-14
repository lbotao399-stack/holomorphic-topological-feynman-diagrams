# Two fixed edges suffice for every admissible direction list

On the [diamond family](../../explore/circuit-general/source-support/diamonds.md)
with $m\ge1$ blocks, fix **one** block $i$. The same two edges
$U\to Z_i$ and $Z_i\to V_i$ suffice for every list of nonzero
rational directions which has a nonzero placement anywhere on the
graph. No singleton works for all such lists.

We give the mixed moments and an explicit lower bound. Use the
coordinates and signed measure of the diamond calculation. On the
two edges the current pairs are $(P,c+1)$ and $(P,c-1)$, with
$$
 P=p_i u_i,\qquad
 c=P\sum_{j\ne i}s_j t_j-
        \big(1-p_i+p_i(1-u_i)s_i\big)t_i .
$$
A direction $(a,b)$ on the edge labelled $\epsilon=\pm1$
therefore reads $aP+b(c+\epsilon)$.

## A sharp criterion and a witness

At least $m$ directions with $b\ne0$ are necessary by parity:
the density contains $\prod_j t_j$ and every second reading is
affine in the $t_j$. Suppose the list has $k$ pure first directions
and $m+\ell$ others. Place the $k$ and any $m$ of the others on
arbitrary members of the fixed pair. For each remaining direction
take the difference of readings on the two edges. This gives $2b$.
Upon integrating the first $m$ mixed factors, only their product
of $c$ terms can survive. Thus the alternating sum over the $2^\ell$
placements is exactly
$$
  2^\ell\left(\prod_{b=0}a\right)
        \left(\prod_{b\ne0}b\right)\int P^k c^m .
$$
With $n=m+k-1$ the final integral is
$$
 \boxed{\displaystyle
 (-1)^{m+1}\frac{2m!}{3\cdot6^{m-1}}
 \frac{(n+1)!}{(2m+n+1)!}\frac{n!}{(n+3)!}
 \left(2+\frac{m(n+1)}{2m+n+2}\right).}                     \tag{1}
$$
In particular some placement has absolute integral at least
the absolute value of (1) times the absolute product of direction
entries in parentheses.

To see (1), take the coefficient of $t_1\cdots t_m$ in $P^k c^m$.
This gives $-m!P^n(1-p_i+p_i(1-u_i)s_i)\prod_{j\ne i}s_j$.
Each remote block contributes $1/6$ after including its local
density and integrating $p_j,s_j,t_j$. Locally $t_i$ contributes
$2/3$. Integrating in $p_i,s_i$ with factor $1-p_i$ leaves
$$
 u_i^n\frac{n!}{(n+3)!}
       \left(2+\frac{(n+1)(1-u_i)}2\right).
$$
The simplex integral of $u_i^n$ against $u_0\prod_j u_j$ is
$(n+1)!/(2m+n+1)!$. The additional factor $1-u_i$ multiplies
that integral by $2m/(2m+n+2)$. This proves the formula.

For minimality suppose only one edge is allowed, with currents
$(A,B)$. Start with $m$ pure second directions. The pair
$(\int A B^m,\int B^{m+1})$ is rational by polynomial integration
in the product coordinates. Choose a nonzero rational direction
annihilating this pair and append it as the last slot. The list
has a nonzero placement on the fixed pair, while it integrates
to zero on this singleton.

## All mixed moments on the pair

Write $R_h(b)$ for the integral of $(\sum s_jt_j)^b$ over $h$
remote blocks with local measures $(1-p_j)t_j\,dp_j\,ds_j\,dt_j$.
Use $R_0(b)=\mathbf1_{b=0}$. The binomial theorem gives
$$
 R_h(b)=\sum_{j\le b,\ j\ \mathrm{odd}}
     \binom bj\frac{R_{h-1}(b-j)}{(j+1)(j+2)} .
$$
Write $L_m(q)=(q+1)!/(q+2m+1)!$ and
$B(a,b)=a!(b+1)!/(a+b+2)!$, the simplex and interval integrals
of $u_i^q$ and $p_i^a(1-p_i)^b$ with their density factors.
For a local exponent $j$ let $l=k+n-j$. Averaging the $j$th
power of $1-p_i+p_i(1-u_i)s_i$ over $s_i$ gives the mean of
$(1-p_i)^b(1-p_i u_i)^{j-b}$ over $b=0,\ldots,j$.
Consequently
$$
 \int P^k c^n =
 (-1)^{m+1}\!\sum_{j\le n,\ j\ \mathrm{odd}}
 \binom nj\frac{2R_{m-1}(n-j)}{(j+1)(j+2)}
 \sum_{b=0}^j\sum_{h=0}^{j-b}(-1)^h\binom{j-b}h
        B(l+h,b)L_m(l+h).
$$
Expanding the product of the prescribed $aP+b(c+\epsilon)$
now computes every mixed placement on this pair.

The [replay](2026-12-13-diamond-pairs.py) compares 990 single-edge
moments across five edge types with the original calculation,
using endpoint means of the affine factors in $s_i$.
For the short edge those endpoints are $1,u_i$ after factoring
out $1-p_i$. For the end edge they are $0,1-u_i$ in magnitude.
For the direct edge the moment with $k$ first and $n$ second
readings is $(-1)^m L_m(k+n)R_m(n)$.
The [receipt](2026-12-13-diamond-pairs.json) also records 60 singleton
counterexamples and 48 alternating sums with three extra mixed
directions each, for $m=1,\ldots,12$.

~~~sh
python3 -B 2026-12-13-diamond-pairs.py | cmp - 2026-12-13-diamond-pairs.json
~~~
