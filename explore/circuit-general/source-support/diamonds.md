# Arbitrarily late first nonzero words in the plane

In fixed holomorphic dimension two there are simple strictly
admissible graphs at $2m$ loops whose first nonzero integrated
current word has length **exactly $m$**, for every $m\ge1$.
The first edge entering a subdivision vertex detects every possible nonzero order in the second
direction. More generally a list of nonzero directions works on
some choice of edges precisely when at least $m$ of its entries
see the second source.

## The oriented graph

Order the vertices $U,V_1,Z_1,\ldots,V_m,Z_m,W$, grounding $W$.
Start with $U\to W$ and append these four edges per block, in order:
$$
 U\to V_i,\quad U\to Z_i,\quad Z_i\to V_i,\quad V_i\to W .
$$
The first source is a unit dipole from $U$ to $W$. The second puts
one unit at $U$ and $V_i$ and minus two at $Z_i$ **per block**.
Both are integral. Equivalently route the first along the initial
edge, and the second by $(0,1,-1,0)$ in each block.
There are $4m+1$ edges and $2m$ loops.

For strictness first include both endpoints in a vertex set.
Each pair of internal vertices contributes at most twice the number
selected, beyond the one direct edge. This gives at most $2s-3$
induced edges on $s$ vertices. With only $U$ present a full pair
contributes three edges and a single internal vertex at most one.
With only $W$ present the same bounds apply. With neither present
there is a matching. Thus the same inequality holds whenever
$s\ge2$, proving strictness by summing over connected components.

## Signed product measure

Fix the first resistance at one. Let $R_i$ be the resistance of
block $i$ alone between $U,W$. Write $s_i$ for its fraction from
$U$ to $V_i$, $p_i$ for the fraction of the unit through current
using $Z_i$, and $(1+t_i)/2$ for the resistance fraction of the
first edge along the two-edge route. With $r_i=R_i s_i$, the
resistances are
$$
 \frac{r_i}{1-p_i},\quad
 \frac{r_i(1+t_i)}{2p_i},\quad
 \frac{r_i(1-t_i)}{2p_i},\quad R_i-r_i .
$$
Normalize $1,1/R_1,\ldots,1/R_m$ to $(u_0,u_1,\ldots,u_m)$.
The domain is the ordinary open simplex in $u_1,\ldots,u_m$
times independent intervals $0<p_i,s_i<1,\ -1<t_i<1$.

The direct current is $(u_0,y)$ with
$y=u_0\sum_i s_i t_i$. Put
$b_i=u_i\sum_j s_j t_j-s_i t_i$ and
$c_i=p_i b_i-(1-p_i)t_i$. In one block suppress the subscript $i$.
The four current pairs are
$$
 ((1-p)u,b-c),\quad (pu,1+c),\quad (pu,c-1),\quad (u,b).
$$
Indeed the first two parallel routes have equal drops
$(ru,r(b+t))$. The final edge adds $(R-r)(u,b)$ to reach
$(u_0,y)$, and $y+\sum b_i=0$ gives the required injection at $U$.

Use the [signed volume convention](README.md#why-a-small-support-forces-a-zero).
For each block take the short path minus the direct edge and
the two-edge route minus its parallel edge as cycle rows. The
orientation of the cycle basis drops out in dimension two.
Omit the initial edge. Grouping rows by block costs an even
permutation since both row packets have two entries. The resulting
block determinant is
$$
 \det\begin{pmatrix}
 (1-p)u&0&0&u\\
 -(1-p)u&pu&pu&0\\
 b-c&0&0&b\\
 c-b&1+c&c-1&0
 \end{pmatrix}
 =-2pu^2(1-p)t .
$$
The cycle determinant is
$u_0^{-1}\prod_i R_i r_i/(p_i(1-p_i))$.
Indeed eliminating the second cycle in each block gives that
cycle's resistance $r_i/(p_i(1-p_i))$ and leaves the diagonal
of the $R_i$ plus the all-ones matrix. The absolute Jacobian
per block in $(R,s,p,t)$ is $Rr^2/(2p^3(1-p)^2)$.
Changing from totals to simplex coordinates costs another
$u_0^{-1}\prod_i R_i/u_i$. Multiplying the minor and the two
Jacobians and dividing by the squared cycle determinant gives
the signed density in the product coordinates
$$
             \boxed{\displaystyle (-1)^m u_0
                   \prod_{i=1}^m u_i(1-p_i)t_i .}
$$

## Exact moments on the first edge

Let $r,s$ be the numbers of first and second components read on
that edge. Write $[z^s]$ for coefficient extraction in a formal
variable. With the signed measure just computed the moment is
$$
 \boxed{\displaystyle
 \int u_0^r y^s=
 (-1)^m\frac{s!(r+s+1)!}{(r+s+2m+1)!}
 [z^s]\left(\frac{\sinh z-z}{z^2}\right)^m .}
$$
For the exponent $j$ of $s_i t_i$ the local integral is zero
when $j$ is even. For odd $j$ it gives
$\tfrac12\cdot\tfrac1{j+1}\cdot\tfrac2{j+2}$.
Dividing by $j!$ leaves $1/(j+2)!$, proving the series formula
after the remaining simplex integral. Thus the direct moment is
nonzero exactly at $s=m,m+2,\ldots$, irrespective of $r$.
In particular
$$
                 \int y^m=(-1)^m\frac{m!(m+1)!}{6^m(3m+1)!}.
$$

Any first-component current is independent of all $t_i$. Every
second-component current is affine in these variables. Since the
density is odd in each separately, a nonzero word requires at
least $m$ slots with nonzero second entry. Conversely place any
$m$ such slots on the direct edge. Their product integrates to
the last displayed number times their second entries, since all
other terms vanish. In every unused slot use conservation at a
vertex with nonzero prescribed injection in its direction. Such
a vertex exists since the two source columns are independent.
Expanding the resulting constant as an incident sum gives at
least one nonzero placement. This proves the criterion for all
lengths with arbitrary nonzero directions.

The [exact calculation](diamonds.py) checks both currents and
the signed measure in the original electrical coordinates. It also
compares the series answer with a finite binomial expansion and
evaluates all ordered minimal second-direction words up to four
blocks. See the [receipt](diamonds.json).

~~~sh
python3 -B diamonds.py | cmp - diamonds.json
~~~

## Which orders survive on each edge?

For pure second readings on any one edge the following is the
complete sign table. The column gives the sign **after removing**
$(-1)^m$. Other orders vanish.

| Edge | Allowed orders $n$ | Sign |
|---|---|---|
| $U\to W$ | $m,m+2,\ldots$ | $+$ |
| $U\to V_i$ | $m,m+2,\ldots$ | $+$ |
| $U\to Z_i$ | all $n\ge m$ | $-$ |
| $Z_i\to V_i$ | all $n\ge m$ | $(-1)^{n-m+1}$ |
| $V_i\to W$ | $m,m+2,\ldots$ | $-$ |

Indeed in the second component every remote $t_j$ has positive
coefficient on all five edges. On the four edges of block $i$
the coefficients of the local $t_i$ in order are
$$
 (1-p_i)(1-s_i+u_i s_i),\qquad
 -(1-p_i+p_i(1-u_i)s_i),\qquad
 -(1-p_i+p_i(1-u_i)s_i),\qquad -(1-u_i)s_i .
$$
Only odd powers of each variable survive. Every such contribution
has the displayed sign, including the power of the constant $-1$
on $Z_i\to V_i$. For each allowed order we can take degree one in
each $t_j$ and put the excess into a nonzero constant, or add an
even excess to the local degree on edges with no constant.
Any number of additional first readings, on arbitrary edges,
preserves every sign and vanishing, by strict positivity.

The computation uses the same series as above for the $m-1$
remote blocks and ordinary binomial expansion of the four local
coefficients. For example the remaining simplex moment of
$u_i^k(1-u_i)^j$ against the simplex part of the measure is
$$
 \frac{(k+1)!\,(2m+j-1)!}{(2m-1)!\,(2m+1+k+j)!}.
$$
This follows by scaling the other $m$ simplex coordinates to
sum one. The [two-edge calculation](../../../notes/reviews/2026-12-13-diamond-pairs.md)
independently checks 990 entries and proves the optimal fixed
edge count for all rational direction lists.
